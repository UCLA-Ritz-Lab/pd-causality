#!/usr/bin/env Rscript
# =============================================================================
# Phase 1, step 21: methylation-PD colocalization at the rescued locus, in every cohort
# =============================================================================
#
# Why this step exists
# --------------------
# Step 17 found that a tier A hit (FDFT1 TSS CpG) is a probe artefact, and that a
# probe-clean neighbouring CpG carries the same signal. That neighbour was picked out in
# PEG1 controls, and its coloc with PD (step 17) used PEG1 controls only. Two questions:
#   1. Winner's curse / chance: does the methylation-PD colocalization hold in people who
#      played no part in selecting the CpG (PEG1 cases, PPMI)?
#   2. Is it the only CpG at the locus whose mQTL shares PD's causal variant? Step 17 only
#      searched +-5 kb of the target and only CpGs on both arrays. The instrument also
#      associates with CpGs further away, some EPIC-only (measured only in PPMI).
#
# What it does, for each target (read from step 17's outputs, as in step 19: targets whose
# clean neighbour colocalised with expression and PD, all three H4 >= 0.8):
#   Locus CpGs   the target, its clean neighbour(s), and every CpG within +-LOCUS_WINDOW_BP
#                of the target associated with the target's instrument at p < LOCUS_CPG_P
#                in any cohort's PD-QTLs cis file (either array).
#   Per cohort   untruncated regional mQTL statistics (+-1 Mb; fit_regional_mqtl(), the
#                step 5 model, validated against the cis file) for the locus CpGs on that
#                array; then coloc.abf methylation vs Nalls 2019 (p12 = 5e-6, and 1e-5 as
#                sensitivity), the lead mQTL SNP, the GWAS lead SNP in the shared SNP set,
#                and the first stage and Wald ratio at the GWAS lead (OR per SD of
#                methylation, step 4a SD of that cohort; and per 0.1 beta-value).
#   used_in_selection  TRUE where this cohort's data picked the CpG (the clean neighbour
#                in step 17's cohort; the target in the control cohorts of the primary
#                analysis). Rows with FALSE are independent replication.
#
# Cases' methylation is post-diagnosis. Step 19 found no case-control difference in the
# first stage of any hit, which supports using cases here; coloc compares association
# patterns, not effect sizes. Probe QC (masks, SNPs at the CpG) is not assessed here for
# the extra locus CpGs; see steps 17, 18 and 20 for the target and its clean neighbour.
#
# Inputs:  step 17 outputs (clean_neighbours.tsv, intensity.tsv), step 4a SDs,
#          step 9 primary_hits.tsv, PD-QTLs mQTL datasets and cis files, Nalls 2019.
# Output:  results/phase1/locus_coloc/coloc_by_cohort.tsv   one row per (target, CpG, cohort)
#          results/phase1/locus_coloc/validation.tsv        refit vs cis file, per cohort
# Summary statistics only.
# Usage:   Rscript scripts/R/21_locus_coloc_by_cohort.R   (after steps 4a, 9 and 17)
# =============================================================================

source("scripts/R/phase1_lib.R")
suppressPackageStartupMessages(library(coloc))
config <- load_config()

LOCUS_WINDOW_BP <- 10000   # CpGs this close to the target are candidates
LOCUS_CPG_P <- 1e-5        # ... if associated with the target's instrument at this p in any cohort
REGIONAL_WINDOW_BP <- 1e6  # regional mQTL window for coloc, as step 5
PRIOR_P1 <- 1e-4           # coloc priors, as steps 6 and 17
PRIOR_P2 <- 1e-4
PRIOR_P12 <- 5e-6
PRIOR_P12_SENSITIVITY <- 1e-5
METHYLATION_STEP_FOR_OR <- 0.1
CONTROL_COHORTS <- c("peg1_controls", "ppmi_controls")   # the primary analysis's first stage
COHORTS <- names(config$cohorts)
outcome <- config$outcomes$nalls2019


# -----------------------------------------------------------------------------
# Targets (from step 17's outputs, so no result-specific IDs are written here)
# -----------------------------------------------------------------------------
clean_neighbours <- fread(out_path(config, "probe_artefact", "clean_neighbours.tsv"), colClasses = list(character = "lead_snp"))
target_instruments <- unique(fread(out_path(config, "probe_artefact", "intensity.tsv"), colClasses = list(character = "snp_id"))[
  snp_role == "iv_snp", .(target_cpg = cpg_id, iv_snp = snp_id)])
chained <- unique(clean_neighbours[H4_methylation_expression >= 0.8 & H4_expression_pd >= 0.8 & H4_methylation_pd >= 0.8,
                                   .(gene, target_cpg, neighbour_cpg, selection_cohort = cohort)])
chained <- merge(chained, target_instruments, by = "target_cpg")
primary_hits <- fread(out_path(config, "tables", "primary_hits.tsv"), select = c("cpg_id", "cpg_chr", "cpg_pos"),
                      colClasses = list(character = "cpg_chr"))
targets <- merge(unique(chained[, .(gene, target_cpg, iv_snp)]), primary_hits, by.x = "target_cpg", by.y = "cpg_id")
logmsg("targets: %d", nrow(targets))
if (!nrow(targets)) stop("No step 17 clean neighbour with all three H4 >= 0.8: nothing to do.")


# -----------------------------------------------------------------------------
# Locus CpGs per target
# -----------------------------------------------------------------------------
# Positions of every CpG measured in any cohort (450K for PEG, EPIC for PPMI).
cpg_positions <- unique(rbindlist(lapply(unique(sapply(config$cohorts, `[[`, "probes")), function(probe_file)
  fread(pdqtl_path(config, probe_file), colClasses = list(character = c("cpg_id", "chr"))))))
cpg_positions <- unique(cpg_positions, by = "cpg_id")

# cis-file rows for one SNP (chr:pos, possibly with alleles appended in the file).
cis_rows_for_snp <- function(cohort_name, snp_id) {
  cis_file <- pdqtl_path(config, config$cohorts[[cohort_name]]$pipeline, "mqtl", cohort_name, "cis_mqtls.txt.gz")
  rows <- fread(cmd = sprintf("zcat %s | awk -F'\\t' -v s=%s '$1==s || index($1, s\":\")==1'", shQuote(cis_file), snp_id),
                header = FALSE, colClasses = list(character = 1:2))
  if (!nrow(rows)) return(NULL)
  rows[, .(cohort = cohort_name, cpg_id = V2, p = V5)]
}

locus_cpgs <- rbindlist(lapply(seq_len(nrow(targets)), function(i) {
  target <- targets[i]
  nearby <- cpg_positions[chr == target$cpg_chr & abs(pos - target$cpg_pos) <= LOCUS_WINDOW_BP, cpg_id]
  associated <- rbindlist(lapply(COHORTS, cis_rows_for_snp, snp_id = target$iv_snp))
  associated <- unique(associated[cpg_id %in% nearby & p < LOCUS_CPG_P, cpg_id])
  neighbours <- chained[target_cpg == target$target_cpg, unique(neighbour_cpg)]
  cpgs <- unique(c(target$target_cpg, neighbours, associated))
  data.table(gene = target$gene, target_cpg = target$target_cpg, iv_snp = target$iv_snp, cpg_id = cpgs,
             role = fcase(cpgs == target$target_cpg, "target", cpgs %in% neighbours, "clean_neighbour", default = "locus"))
}))
locus_cpgs <- merge(locus_cpgs, cpg_positions[, .(cpg_id, cpg_pos = pos)], by = "cpg_id")
locus_cpgs <- merge(locus_cpgs, targets[, .(target_cpg, target_pos = cpg_pos)], by = "target_cpg")
locus_cpgs[, distance_from_target_bp := cpg_pos - target_pos]
logmsg("locus CpGs: %d (targets %d, clean neighbours %d, other %d)", nrow(locus_cpgs),
       sum(locus_cpgs$role == "target"), sum(locus_cpgs$role == "clean_neighbour"), sum(locus_cpgs$role == "locus"))


# -----------------------------------------------------------------------------
# Per cohort: regional mQTL refit, then coloc with PD per CpG
# -----------------------------------------------------------------------------
gwas <- read_gwas(outcome$file)
gwas <- gwas[chr %in% unique(targets$cpg_chr)]
invisible(gc())

# REF/ALT of the regional SNPs, from the cohort's exported-allele list (dosage = ALT count).
cohort_alleles <- function(cohort_name, snp_ids) {
  exported <- fread(pdqtl_path(config, config$cohorts[[cohort_name]]$pipeline, "positions/export_allele.txt"),
                    header = FALSE, col.names = c("id", "counted"))
  exported[, snp_id := sub(":[ACGT]+:[ACGT]+$", "", id)]
  exported <- exported[snp_id %in% snp_ids]
  exported[, c("chr", "pos", "ref", "alt") := tstrsplit(id, ":", fixed = TRUE)]
  exported[, pos := as.integer(pos)]
  unique(exported[, .(snp_id, chr, pos, ref, alt)], by = "snp_id")
}

run_coloc <- function(methylation, pd, p12) {
  capture.output(result <- suppressWarnings(suppressMessages(
    coloc.abf(methylation, pd, p1 = PRIOR_P1, p2 = PRIOR_P2, p12 = p12))))
  result$summary
}

result_rows <- list()
validation_rows <- list()
for (cohort_name in COHORTS) {
  logmsg("=== %s", cohort_name)
  cohort_sd <- fread(out_path(config, "methylation_sd", paste0(cohort_name, ".tsv.gz")), select = c("cpg_id", "sd"))
  on_array <- intersect(unique(locus_cpgs$cpg_id), cohort_sd$cpg_id)
  if (!length(on_array)) next
  fitted <- fit_regional_mqtl(config, cohort_name, on_array, window_bp = REGIONAL_WINDOW_BP)
  validation_rows[[cohort_name]] <- fitted$validation
  regional <- merge(fitted$statistics, cohort_alleles(cohort_name, unique(fitted$statistics$snp_id)), by = "snp_id")

  for (this_cpg in unique(regional$cpg_id)) {
    cpg_regional <- regional[cpg_id == this_cpg]
    harmonised <- harmonise_gwas(unique(cpg_regional[, .(snp_id, chr, pos, ref, alt, eaf)]),
                                 gwas[pos %in% cpg_regional$pos], config$instruments)[is.na(drop)]
    shared <- merge(cpg_regional, harmonised[, .(snp_id, beta_y, se_y)], by = "snp_id")
    minor_frequency <- pmin(shared$eaf, 1 - shared$eaf)
    methylation <- list(beta = shared$beta, varbeta = shared$se^2, snp = shared$snp_id, type = "quant",
                        N = shared$n[1], MAF = minor_frequency)
    pd <- list(beta = shared$beta_y, varbeta = shared$se_y^2, snp = shared$snp_id, type = "cc",
               s = outcome$n_cases / (outcome$n_cases + outcome$n_controls),
               N = outcome$n_cases + outcome$n_controls, MAF = minor_frequency)
    primary <- run_coloc(methylation, pd, PRIOR_P12)
    sensitivity <- run_coloc(methylation, pd, PRIOR_P12_SENSITIVITY)

    mqtl_lead <- shared[which.max(abs(t))]
    gwas_lead <- shared[which.max(abs(beta_y / se_y))]
    methylation_sd <- cohort_sd[cpg_id == this_cpg, sd]
    wald <- gwas_lead$beta_y / gwas_lead$beta       # log-OR per 1.0 beta-value
    wald_se <- gwas_lead$se_y / abs(gwas_lead$beta) # first-order SE
    for (target_row in which(locus_cpgs$cpg_id == this_cpg)) {
      locus_row <- locus_cpgs[target_row]
      selected_here <- (locus_row$role == "clean_neighbour" &&
                          cohort_name %in% chained[neighbour_cpg == this_cpg, selection_cohort]) ||
                       (locus_row$role == "target" && cohort_name %in% CONTROL_COHORTS)
      result_rows[[length(result_rows) + 1]] <- data.table(
        gene = locus_row$gene, target_cpg = locus_row$target_cpg, cpg_id = this_cpg, role = locus_row$role,
        distance_from_target_bp = locus_row$distance_from_target_bp,
        cohort = cohort_name, used_in_selection = selected_here, n = shared$n[1], n_snps = nrow(shared),
        PP.H3 = primary[["PP.H3.abf"]], PP.H4 = primary[["PP.H4.abf"]], PP.H4_p12_1e5 = sensitivity[["PP.H4.abf"]],
        mqtl_lead_snp = mqtl_lead$snp_id, mqtl_lead_p = mqtl_lead$p,
        gwas_lead_snp = gwas_lead$snp_id, gwas_lead_p = 2 * pnorm(-abs(gwas_lead$beta_y / gwas_lead$se_y)),
        bx_at_gwas_lead = gwas_lead$beta, p_x_at_gwas_lead = gwas_lead$p,
        bx_at_iv_snp = if (locus_row$iv_snp %in% shared$snp_id) shared[snp_id == locus_row$iv_snp, beta] else NA_real_,
        methylation_sd = methylation_sd,
        or_per_sd_at_gwas_lead = exp(methylation_sd * wald),
        or_per_sd_lo = exp(methylation_sd * (wald - 1.96 * wald_se)),
        or_per_sd_hi = exp(methylation_sd * (wald + 1.96 * wald_se)),
        or_per_0.1_at_gwas_lead = exp(METHYLATION_STEP_FOR_OR * wald))
    }
  }
}
rm(gwas)

results <- rbindlist(result_rows)
setorder(results, target_cpg, distance_from_target_bp, cohort)
output_dir <- out_path(config, "locus_coloc")
dir.create(output_dir, showWarnings = FALSE)
fwrite(results, file.path(output_dir, "coloc_by_cohort.tsv"), sep = "\t")
fwrite(rbindlist(validation_rows), file.path(output_dir, "validation.tsv"), sep = "\t")

options(width = 220)
print(results[, .(gene, cpg_id, role, distance_from_target_bp, cohort, used_in_selection, n,
                  H3 = round(PP.H3, 2), H4 = round(PP.H4, 2), H4_1e5 = round(PP.H4_p12_1e5, 2),
                  mqtl_lead_snp, gwas_lead_snp, bx_at_gwas_lead = signif(bx_at_gwas_lead, 2),
                  p_x = signif(p_x_at_gwas_lead, 2), or_per_sd = round(or_per_sd_at_gwas_lead, 2),
                  or_per_0.1 = round(or_per_0.1_at_gwas_lead, 2))])
