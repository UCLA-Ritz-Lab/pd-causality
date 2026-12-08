#!/usr/bin/env Rscript
# =============================================================================
# Phase 1, step 19: does the first stage hold up in cases, and does pooling it change MR?
# =============================================================================
#
# Why this step exists
# --------------------
# The primary first stage (instrument -> methylation) comes from controls only: PEG1
# (n = 231) and PPMI (n = 69). Two concerns follow from that small sample:
#   - Winner's curse. Instruments and hits were selected on these same control estimates,
#     so beta_x is biased away from zero, and the Wald ratio beta_y / beta_x towards zero.
#   - Precision. A noisy beta_x gives a noisy Wald ratio.
# The cases (PEG1 n = 312, PPMI n = 213) are independent people who played no part in
# selection, so their first stage is an unbiased replication. The catch (CLAUDE.md IV
# assumption 6): case methylation is measured after diagnosis and, often, treatment, so
# Z -> X could differ by case status. A germline cis-mQTL usually doesn't, and that can be
# tested: if cases and controls agree, the pooled first stage is usable.
#
# Model, in each cohort, for each (hit CpG, instrument) pair from the primary analysis:
#   methylation ~ ALT dosage + mQTL covariates (as the PD-QTLs mQTL run: PEG sex, age,
#   6 cell types, 5 PCs; PPMI age, 5 cell types, 5 PCs)
# Then fixed-effect (inverse-variance) meta-analysis:
#   controls             peg1_controls + ppmi_controls   (as the primary analysis)
#   cases                peg1_cases + ppmi_cases         (independent replication)
#   controls_and_cases   all four
# and per pair:
#   case_vs_control_p    z-test of cases vs controls (assumption 6)
#   replication_ratio    beta_x(cases) / beta_x(controls). Its median over hits estimates
#                        how much the control estimates are inflated by selection.
#   Wald ratios          beta_y / beta_x with the cases-only and the pooled first stage
#                        (first-order SE, se_y / |beta_x|), next to the primary
#                        controls-only result. beta_y is Nalls 2019 from step 3.
# PEG2 cases are not used: that dataset hasn't been verified yet (CLAUDE.md).
#
# One extra target is added: the FDFT1 gene-body CpG found by step 17 (read from its output), with
# its two candidate instruments. It is not in PPMI's processed methylation (SeSAMe mask),
# so only PEG cohorts contribute; step 18 has its PPMI estimate from raw intensities.
# It has no beta_y here (not in the primary instrument table), so first stage only.
#
# Output (results/phase1/pooled_first_stage/):
#   per_cohort.tsv   one row per (pair, cohort): beta_x, se, n
#   pairs.tsv        one row per pair: the three meta-analyses, case-vs-control test,
#                    replication ratio, Wald ratios
# Summary statistics only.
# Usage:   Rscript scripts/R/19_pooled_first_stage.R
# =============================================================================

source("scripts/R/phase1_lib.R")
config <- load_config()

CONTROL_COHORTS <- c("peg1_controls", "ppmi_controls")
CASE_COHORTS <- c("peg1_cases", "ppmi_cases")
ALL_COHORTS <- c(CONTROL_COHORTS, CASE_COHORTS)
# Extra targets: step 17's clean neighbours that colocalised with expression and PD
# (all three H4 >= 0.8), each with the target's instrument and its own lead SNP. Read from
# step 17's output so that no result-specific IDs are written into this script.
clean_neighbours <- fread(out_path(config, "probe_artefact", "clean_neighbours.tsv"), colClasses = list(character = "lead_snp"))
target_instruments <- unique(fread(out_path(config, "probe_artefact", "intensity.tsv"), colClasses = list(character = "snp_id"))[
  snp_role == "iv_snp", .(target_cpg = cpg_id, iv_snp = snp_id)])
chained <- unique(merge(clean_neighbours[H4_methylation_expression >= 0.8 & H4_expression_pd >= 0.8 & H4_methylation_pd >= 0.8,
                                         .(gene, target_cpg, neighbour_cpg, lead_snp)], target_instruments, by = "target_cpg"))
EXTRA_TARGETS <- unique(rbind(chained[, .(cpg_id = neighbour_cpg, snp_id = iv_snp, gene)],
                              chained[, .(cpg_id = neighbour_cpg, snp_id = lead_snp, gene)]))[
  , `:=`(gene = paste0(gene, " (gene-body CpG, step 17)"), tier = "extra", iv_group = NA_character_)]

output_dir <- out_path(config, "pooled_first_stage")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)


# -----------------------------------------------------------------------------
# Targets: (hit CpG, instrument) pairs with the outcome effect, plus the extra CpG
# -----------------------------------------------------------------------------
primary_hits <- fread(out_path(config, "tables", "primary_hits.tsv"),
                      select = c("cpg_id", "gene", "tier", "iv_group", "or_per_0.1", "p"))
setnames(primary_hits, c("or_per_0.1", "p"), c("primary_or_per_0.1", "primary_p"))
instruments <- fread(out_path(config, "instruments", "meta_controls__nalls2019.tsv.gz"),
                     select = c("cpg_id", "snp_id", "ref", "alt", "beta", "se", "beta_y", "se_y"),
                     colClasses = list(character = c("cpg_id", "snp_id")))
target_pairs <- merge(primary_hits, instruments, by = "cpg_id")
setnames(target_pairs, c("ref", "alt", "beta", "se"), c("iv_ref", "iv_alt", "primary_beta_x", "primary_se_x"))
logmsg("targets: %d hit CpGs, %d (CpG, instrument) pairs, plus %d extra pairs",
       uniqueN(target_pairs$cpg_id), nrow(target_pairs), nrow(EXTRA_TARGETS))


# -----------------------------------------------------------------------------
# Reading helpers (as steps 5 and 15: only the needed rows are read)
# -----------------------------------------------------------------------------
read_header <- function(table_file, separator) {
  connection <- gzcon(file(table_file, "rb"))
  on.exit(close(connection))
  trimws(strsplit(readLines(connection, n = 1), separator)[[1]])
}

read_rows <- function(table_file, keys, separator) {
  key_file <- tempfile()
  writeLines(keys, key_file)
  on.exit(unlink(key_file))
  shell_command <- sprintf("zcat %s | awk -F'%s' 'NR==FNR{k[$1]=1; next} FNR==1 || ($1 in k)' %s -",
                           shQuote(table_file), separator, key_file)
  rows <- fread(cmd = shell_command, header = TRUE, sep = separator, colClasses = list(character = 1))
  setnames(rows, read_header(table_file, separator))
  rows
}

# REF/ALT of each SNP as counted in this cohort's genotype matrix (dosages count ALT).
cohort_alleles <- function(pipeline, snp_ids) {
  exported <- fread(pdqtl_path(config, pipeline, "positions/export_allele.txt"),
                    header = FALSE, col.names = c("id", "counted"))
  exported[, snp_id := sub(":[ACGT]+:[ACGT]+$", "", id)]
  exported <- exported[snp_id %in% snp_ids]
  exported[, c("chr", "pos", "ref", "alt") := tstrsplit(id, ":", fixed = TRUE)]
  unique(exported[, .(snp_id, cohort_ref = ref, cohort_alt = alt)], by = "snp_id")
}

# The extra CpG's instruments have no primary-analysis alleles: take PEG's REF/ALT
extra_alleles <- cohort_alleles("PEG_MQTL", EXTRA_TARGETS$snp_id)
EXTRA_TARGETS <- merge(EXTRA_TARGETS, extra_alleles[, .(snp_id, iv_ref = cohort_ref, iv_alt = cohort_alt)], by = "snp_id")
all_pairs <- rbind(target_pairs, EXTRA_TARGETS, fill = TRUE)


# -----------------------------------------------------------------------------
# Per-cohort first stage
# -----------------------------------------------------------------------------
fit_cohort <- function(cohort_name) {
  cohort <- config$cohorts[[cohort_name]]
  pipeline <- cohort$pipeline
  dataset_dir <- pdqtl_path(config, pipeline, "datasets", cohort_name)
  logmsg("=== %s", cohort_name)

  # Samples with methylation, covariates and genotypes (as in step 5)
  methylation_file <- file.path(dataset_dir, "methylation.csv.gz")
  genotype_file <- pdqtl_path(config, pipeline, "genotypes", paste0(cohort_name, ".geno.tsv.gz"))
  covariates <- read.csv(file.path(dataset_dir, "covariates.csv"), row.names = 1, check.names = FALSE)
  colnames(covariates) <- sub("^X", "", trimws(colnames(covariates)))
  id_map <- read.csv(file.path(dataset_dir, "id_map.csv"), colClasses = "character")
  methylation_id_column <- names(id_map)[1]
  genotype_id_column <- names(id_map)[2]
  aligned <- id_map[id_map[[methylation_id_column]] %in% read_header(methylation_file, ",")[-1] &
                    id_map[[methylation_id_column]] %in% colnames(covariates) &
                    id_map[[genotype_id_column]] %in% read_header(genotype_file, "\t")[-1], ]
  stopifnot(nrow(covariates) == cohort$n_cov)
  methylation_ids <- aligned[[methylation_id_column]]
  genotype_ids <- aligned[[genotype_id_column]]
  covariate_matrix <- t(as.matrix(covariates[, methylation_ids, drop = FALSE]))
  storage.mode(covariate_matrix) <- "double"
  logmsg("  samples %d", length(methylation_ids))

  # Methylation (samples x CpGs) and dosages (samples x SNPs) for the targets only
  methylation_rows <- read_rows(methylation_file, unique(all_pairs$cpg_id), ",")
  methylation <- t(as.matrix(methylation_rows[, methylation_ids, with = FALSE]))
  colnames(methylation) <- methylation_rows[[1]]
  genotype_rows <- read_rows(genotype_file, unique(all_pairs$snp_id), "\t")
  dosage <- t(as.matrix(genotype_rows[, genotype_ids, with = FALSE]))
  colnames(dosage) <- genotype_rows[[1]]

  # Orient to the instrument's ALT allele (as in the primary analysis)
  pairs <- merge(all_pairs[, .(cpg_id, snp_id, iv_ref, iv_alt)], cohort_alleles(pipeline, colnames(dosage)), by = "snp_id")
  pairs <- pairs[cpg_id %in% colnames(methylation)]
  pairs[, orientation := fcase(cohort_ref == iv_ref & cohort_alt == iv_alt, 1,
                               cohort_ref == iv_alt & cohort_alt == iv_ref, -1,
                               default = NA_real_)]
  if (any(is.na(pairs$orientation)))
    logmsg("  dropped %d pairs with different alleles in this cohort", sum(is.na(pairs$orientation)))
  pairs <- pairs[!is.na(orientation)]

  results <- pairs[, {
    y <- methylation[, cpg_id]
    g <- dosage[, snp_id]
    g[is.na(g)] <- mean(g, na.rm = TRUE)     # mean-impute missing dosages, as MatrixEQTL does
    coefficients <- summary(lm(y ~ g + covariate_matrix))$coefficients
    .(beta_x = orientation * coefficients["g", "Estimate"], se_x = coefficients["g", "Std. Error"],
      n = sum(!is.na(y)))
  }, by = .(cpg_id, snp_id)]
  results[, cohort := cohort_name]
  results
}

per_cohort <- rbindlist(lapply(ALL_COHORTS, fit_cohort))
fwrite(per_cohort, file.path(output_dir, "per_cohort.tsv"), sep = "\t")


# -----------------------------------------------------------------------------
# Meta-analyses, case-vs-control test, replication ratio, Wald ratios
# -----------------------------------------------------------------------------
meta_over <- function(cohorts, label) {
  per_cohort[cohort %in% cohorts, {
    weight <- 1 / se_x^2
    beta <- sum(weight * beta_x) / sum(weight)
    .(beta = beta, se = sqrt(1 / sum(weight)), n = sum(n), k = .N,
      q_p = if (.N > 1) pchisq(sum(weight * (beta_x - beta)^2), .N - 1, lower.tail = FALSE) else NA_real_)
  }, by = .(cpg_id, snp_id)][, analysis := label]
}
meta <- rbind(meta_over(CONTROL_COHORTS, "controls"), meta_over(CASE_COHORTS, "cases"),
              meta_over(ALL_COHORTS, "controls_and_cases"))
wide <- dcast(meta, cpg_id + snp_id ~ analysis, value.var = c("beta", "se", "n", "q_p"))

pairs <- merge(all_pairs[, .(cpg_id, snp_id, gene, tier, iv_group, primary_beta_x, beta_y, se_y,
                              primary_or_per_0.1, primary_p)], wide, by = c("cpg_id", "snp_id"))
pairs[, `:=`(
  case_vs_control_p = 2 * pnorm(-abs((beta_cases - beta_controls) / sqrt(se_cases^2 + se_controls^2))),
  replication_ratio = beta_cases / beta_controls,
  cases_p           = 2 * pnorm(-abs(beta_cases / se_cases)),
  F_controls_and_cases = (beta_controls_and_cases / se_controls_and_cases)^2)]
# Wald ratio, log-OR per unit beta-value; reported per 0.1 beta-value as in the primary MR
for (label in c("controls", "cases", "controls_and_cases")) {
  bx <- pairs[[paste0("beta_", label)]]
  wald <- pairs$beta_y / bx
  wald_se <- pairs$se_y / abs(bx)
  pairs[, paste0("or_per_0.1_", label) := exp(0.1 * wald)]
  pairs[, paste0("wald_p_", label) := 2 * pnorm(-abs(wald / wald_se))]
}
setorder(pairs, tier, gene, cpg_id)
fwrite(pairs, file.path(output_dir, "pairs.tsv"), sep = "\t")


# -----------------------------------------------------------------------------
# Console summary
# -----------------------------------------------------------------------------
hits <- pairs[tier != "extra"]
logmsg("--- %d hit pairs", nrow(hits))
logmsg("  first stage in cases: same direction %d, p < 0.05 %d, p < 5e-8 %d",
       sum(sign(hits$beta_cases) == sign(hits$beta_controls)), sum(hits$cases_p < 0.05), sum(hits$cases_p < 5e-8))
logmsg("  replication ratio (cases / controls): median %.2f (IQR %.2f-%.2f)",
       median(hits$replication_ratio), quantile(hits$replication_ratio, 0.25), quantile(hits$replication_ratio, 0.75))
logmsg("  cases differ from controls: p < 0.05 %d (expected by chance %.1f), Bonferroni %d",
       sum(hits$case_vs_control_p < 0.05), 0.05 * nrow(hits), sum(hits$case_vs_control_p < 0.05 / nrow(hits)))
logmsg("  pooled Wald p < 0.05 / %d (Bonferroni over hits): %d of %d", nrow(hits),
       sum(hits$wald_p_controls_and_cases < 0.05 / nrow(hits)), nrow(hits))
print(pairs[, .(gene, tier, cpg_id, snp_id, bx_ctrl = signif(beta_controls, 2), bx_case = signif(beta_cases, 2),
                ratio = round(replication_ratio, 2), p_diff = signif(case_vs_control_p, 2),
                or_primary = round(primary_or_per_0.1, 2), or_pooled = round(or_per_0.1_controls_and_cases, 2),
                p_pooled = signif(wald_p_controls_and_cases, 2))], nrows = 100)
logmsg("done")
