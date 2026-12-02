#!/usr/bin/env Rscript
# =============================================================================
# Phase 1, step 6: colocalisation of the methylation and PD signals at each MR hit
# =============================================================================
#
# Why this step exists
# --------------------
# A single-SNP Wald ratio can't tell apart two situations:
#   H4: one causal variant drives both methylation and PD (what MR assumes), and
#   H3: two different causal variants, one for each trait, that happen to be in LD.
# H3 is the main LD-confounding threat to these MR estimates. Colocalisation compares the
# shapes of the two association signals across the whole region to weigh H3 against H4.
#
# Method: coloc.abf (assumes at most one causal variant per trait in the region), run on
# the untruncated regional statistics from step 5 (all SNPs within +-1 Mb of the CpG).
#   Exposure: the same mQTL dataset as the MR analysis. A meta dataset is re-meta-analysed
#             per SNP (common-effect inverse-variance weighting) over SNPs present, with
#             identical alleles, in every contributing cohort; ALT frequency is the
#             sample-size-weighted mean.
#   Outcome:  the PD GWAS harmonised to the ALT allele (same rules as step 2).
#
# Priors: p1 = p2 = 1e-4 (a SNP is causal for one trait); p12 (causal for both) = 5e-6 as
# the primary choice (Wallace 2020), and the coloc default 1e-5 as a sensitivity analysis.
# Loci with substantial H3, or with several independent signals, go on to coloc-SuSiE
# (step 7).
#
# Output:  results/phase1/coloc/{exposure}__{outcome}.tsv.gz   one row per MR hit CpG
#          results/phase1/coloc/summary.tsv
# Usage:   Rscript scripts/R/06_coloc.R
# =============================================================================

source("scripts/R/phase1_lib.R")
suppressPackageStartupMessages(library(coloc))
config <- load_config()
instrument_settings <- config$instruments

PRIOR_P1 <- 1e-4                  # prior that a SNP is causal for methylation
PRIOR_P2 <- 1e-4                  # prior that a SNP is causal for PD
PRIOR_P12_PRIMARY <- 5e-6         # prior that a SNP is causal for both (Wallace 2020)
PRIOR_P12_SENSITIVITY <- 1e-5     # coloc's default


# -----------------------------------------------------------------------------
# Regional mQTL statistics (step 5) for every cohort that has them.
# -----------------------------------------------------------------------------
regional_by_cohort <- list()
for (cohort_name in names(config$cohorts)) {
  regional_file <- out_path(config, "regional_mqtl", paste0(cohort_name, ".tsv.gz"))
  if (file.exists(regional_file)) {
    regional_by_cohort[[cohort_name]] <- fread(regional_file, colClasses = list(character = c("cpg_id", "snp_id")))
  }
}
logmsg("regional mQTL cohorts available: %s", paste(names(regional_by_cohort), collapse = ", "))
regional_snp_ids <- unique(unlist(lapply(regional_by_cohort, `[[`, "snp_id")))

# REF/ALT per pipeline, from export_allele.txt (IDs are "chr:pos:REF:ALT"; ALT is counted).
alleles_by_pipeline <- list()
for (pipeline in unique(vapply(config$cohorts, `[[`, "", "pipeline"))) {
  exported <- fread(pdqtl_path(config, pipeline, "positions/export_allele.txt"),
                    header = FALSE, col.names = c("id", "counted"))
  exported[, snp_id := sub(":[ACGT]+:[ACGT]+$", "", id)]
  exported <- exported[snp_id %in% regional_snp_ids]
  exported[, c("chr", "pos", "ref", "alt") := tstrsplit(id, ":", fixed = TRUE)]
  stopifnot(all(exported$alt == exported$counted))
  alleles_by_pipeline[[pipeline]] <- exported[, .(snp_id, chr, pos = as.integer(pos), ref, alt)]
}


# -----------------------------------------------------------------------------
# Regional exposure statistics for one exposure dataset (single cohort or meta).
# Returns NULL if some contributing cohort has no regional statistics.
# -----------------------------------------------------------------------------
exposure_regional <- function(exposure_name) {
  exposure <- config$exposures[[exposure_name]]
  contributing_cohorts <- unlist(exposure$cohorts)
  if (!all(contributing_cohorts %in% names(regional_by_cohort))) return(NULL)

  per_cohort <- lapply(contributing_cohorts, function(cohort_name) {
    cohort_alleles <- alleles_by_pipeline[[config$cohorts[[cohort_name]]$pipeline]]
    statistics <- regional_by_cohort[[cohort_name]][, .(cpg_id, snp_id, beta, se, eaf, n)]
    merge(statistics, cohort_alleles, by = "snp_id")[, cohort := cohort_name]
  })

  if (length(per_cohort) == 1) {
    return(per_cohort[[1]][, .(cpg_id, snp_id, chr, pos, ref, alt, beta, se, eaf, n)])
  }

  # Meta dataset: keep SNPs present in every cohort with identical alleles, then combine
  # with inverse-variance weights.
  combined <- rbindlist(per_cohort)
  combined[, ok := .N == length(contributing_cohorts) & uniqueN(paste(ref, alt)) == 1, by = .(cpg_id, snp_id)]
  combined <- combined[ok == TRUE]
  combined[, w := 1 / se^2]
  combined[, .(chr  = chr[1],
               pos  = pos[1],
               ref  = ref[1],
               alt  = alt[1],
               beta = sum(w * beta) / sum(w),
               se   = sqrt(1 / sum(w)),
               eaf  = sum(n * eaf) / sum(n),
               n    = sum(n)),
           by = .(cpg_id, snp_id)]
}


# -----------------------------------------------------------------------------
# coloc.abf for one CpG region.
#   region : one row per SNP with exposure (beta, se, eaf, n) and outcome (beta_y, se_y)
#   outcome: the outcome's config entry (case and control counts)
#   p12    : prior for a shared causal variant
# Returns the posterior probabilities of H0-H4 and the SNP most likely to be shared.
# -----------------------------------------------------------------------------
run_coloc <- function(region, outcome, p12) {
  case_fraction <- outcome$n_cases / (outcome$n_cases + outcome$n_controls)
  minor_allele_frequency <- pmin(region$eaf, 1 - region$eaf)
  # coloc prints progress; capture.output keeps the log clean
  capture.output(coloc_result <- suppressWarnings(suppressMessages(coloc.abf(
    dataset1 = list(beta = region$beta, varbeta = region$se^2, snp = region$snp_id, type = "quant",
                    N = region$n[1], MAF = minor_allele_frequency),
    dataset2 = list(beta = region$beta_y, varbeta = region$se_y^2, snp = region$snp_id, type = "cc",
                    s = case_fraction, N = outcome$n_cases + outcome$n_controls, MAF = minor_allele_frequency),
    p1 = PRIOR_P1, p2 = PRIOR_P2, p12 = p12))))
  list(posterior     = coloc_result$summary,
       top_snp       = coloc_result$results$snp[which.max(coloc_result$results$SNP.PP.H4)],
       top_snp_pp_h4 = max(coloc_result$results$SNP.PP.H4))
}


# -----------------------------------------------------------------------------
# Main: each outcome GWAS x each exposure dataset with MR hits
# -----------------------------------------------------------------------------
summary_rows <- list()

for (outcome_name in names(config$outcomes)) {
  outcome <- config$outcomes[[outcome_name]]
  logmsg("=== outcome %s", outcome_name)
  gwas <- read_gwas(outcome$file)

  for (exposure_name in names(config$exposures)) {
    mr_file <- out_path(config, "mr", sprintf("%s__%s.tsv.gz", exposure_name, outcome_name))
    if (!file.exists(mr_file)) next
    mr_hits <- fread(mr_file, colClasses = list(character = "cpg_chr"))[fdr < config$fdr]
    regional <- exposure_regional(exposure_name)
    if (is.null(regional) || !nrow(mr_hits)) next

    # Harmonise the GWAS to the exposure alleles for the hit regions' SNPs.
    regional <- regional[cpg_id %in% mr_hits$cpg_id]
    regional_snps <- unique(regional[, .(snp_id, chr, pos, ref, alt, eaf)])
    gwas_at_positions <- gwas[unique(regional_snps[, .(chr, pos)]), on = c("chr", "pos"), nomatch = NULL]
    harmonised <- harmonise_gwas(regional_snps, gwas_at_positions, instrument_settings)[is.na(drop)]
    regional <- merge(regional, harmonised[, .(snp_id, beta_y, se_y, p_y)], by = "snp_id")

    coloc_per_cpg <- regional[, {
      primary <- run_coloc(.SD, outcome, PRIOR_P12_PRIMARY)
      sensitivity <- run_coloc(.SD, outcome, PRIOR_P12_SENSITIVITY)
      lead_mqtl_row <- which.max(abs(beta / se))
      lead_gwas_row <- which.min(p_y)
      c(as.list(primary$posterior),
        list(PP.H4_p12_1e5       = sensitivity$posterior[["PP.H4.abf"]],
             top_snp_H4          = primary$top_snp,
             top_snp_PP          = primary$top_snp_pp_h4,
             lead_mqtl_snp       = snp_id[lead_mqtl_row],
             lead_mqtl_z         = beta[lead_mqtl_row] / se[lead_mqtl_row],
             lead_gwas_snp       = snp_id[lead_gwas_row],
             lead_gwas_p         = p_y[lead_gwas_row],
             gwas_p_at_lead_mqtl = p_y[lead_mqtl_row]))
    }, by = cpg_id]
    setnames(coloc_per_cpg, c("nsnps", paste0("PP.H", 0:4, ".abf")), c("nsnps", paste0("PP.H", 0:4)))

    # One row per MR hit; hits without regional statistics are kept as "not_tested".
    coloc_results <- merge(mr_hits[, .(cpg_id, cpg_chr, cpg_pos, n_iv, b, se, p, fdr, or_per_0.1, flag_region)],
                           coloc_per_cpg, by = "cpg_id", all.x = TRUE)
    coloc_results[, coloc := fcase(is.na(PP.H4), "not_tested",
                                   PP.H4 >= 0.8, "strong_H4",
                                   PP.H4 >= 0.5, "moderate_H4",
                                   PP.H3 >= 0.5, "distinct_H3",
                                   default = "inconclusive")]
    setorder(coloc_results, p)
    coloc_results[, `:=`(exposure = exposure_name, outcome = outcome_name)]
    fwrite(coloc_results, out_path(config, "coloc", sprintf("%s__%s.tsv.gz", exposure_name, outcome_name)), sep = "\t")

    summary_row <- data.table(
      exposure     = exposure_name,
      outcome      = outcome_name,
      mr_hits      = nrow(mr_hits),
      tested       = coloc_results[!is.na(PP.H4), .N],
      strong_H4    = coloc_results[coloc == "strong_H4", .N],
      moderate_H4  = coloc_results[coloc == "moderate_H4", .N],
      distinct_H3  = coloc_results[coloc == "distinct_H3", .N],
      inconclusive = coloc_results[coloc == "inconclusive", .N],
      median_nsnps = median(coloc_results$nsnps, na.rm = TRUE))
    summary_rows[[paste(exposure_name, outcome_name)]] <- summary_row
    logmsg("  %s: %d hits, %d tested; H4>=0.8: %d, H3>=0.5: %d", exposure_name, nrow(mr_hits),
           summary_row$tested, summary_row$strong_H4, summary_row$distinct_H3)
  }

  # free the GWAS before reading the next one
  rm(gwas)
  gc(verbose = FALSE)
}

coloc_summary <- rbindlist(summary_rows)
fwrite(coloc_summary, out_path(config, "coloc", "summary.tsv"), sep = "\t")
print(coloc_summary)
