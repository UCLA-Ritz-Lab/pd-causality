#!/usr/bin/env Rscript
# =============================================================================
# Phase 1, step 13: cis-MR with correlated regional instruments (sensitivity)
# =============================================================================
#
# Why this step exists
# --------------------
# After clumping (step 3), 99.6% of CpGs have a single independent instrument, so the
# primary MR estimates are Wald ratios: one SNP's PD effect divided by its mQTL effect.
# A single ratio can't test the exclusion restriction. Colocalization (steps 6-7) is our
# main defence, but a reviewer will ask whether the estimate holds up when ALL the
# regional mQTL SNPs are used, not just the clumped lead.
#
# Here, for each primary MR hit, we use every SNP in the CpG's +/-1 Mb window that is
# associated with methylation, keep them correlated (no r2 < 0.001 clumping), and model the
# LD explicitly. Two things come out:
#   1. A second causal estimate from many SNPs, which should agree with the Wald ratio.
#   2. A heterogeneity statistic. If different SNPs in the region imply different causal
#      effects, the region likely holds a second signal or a pleiotropic path, which a
#      Wald ratio cannot show.
#
# Methods
# -------
#   PCA-IVW (Burgess et al. 2017, Genet Epidemiol 41:714): the correlated SNPs are replaced
#     by principal components of a weighted LD matrix, keeping the components that explain
#     99% of the variance. IVW is then done on the components, with the LD-implied
#     covariance of the GWAS effects. The heterogeneity Q statistic on the components tests
#     whether one causal effect fits all of them (Q-test p < 0.05 = heterogeneity).
#   PC-GMM (MendelianRandomization::mr_pcgmm): the same principal components, fitted by
#     generalised method of moments, which allows for weak instruments and over-dispersion
#     (heterogeneous SNP-specific effects). Used as a robustness check on PCA-IVW.
#
# Inputs
# ------
#   Exposure: the untruncated regional mQTL statistics from step 5 for PEG1 controls and
#     PPMI controls, combined per SNP by fixed-effect inverse-variance meta-analysis, so it
#     matches the primary exposure (the controls meta). Only SNPs with the same REF/ALT
#     alleles in both cohorts are used, as in step 1.
#   Outcome: the PD GWAS (default nalls2019), harmonised to the ALT allele.
#   LD: 1000 Genomes phase 3 EUR (n = 503), the same panel as clumping and the GWAS side of
#     coloc-SuSiE. One LD matrix is needed for both exposure and outcome; the GWAS
#     statistics dominate the covariance, and both samples are European.
#
# SNP selection per CpG: meta mQTL p < SNP_P_THRESHOLD, polymorphic in 1000G EUR, then a
# light LD prune (r2 < PRUNE_R2) so that near-duplicate SNPs don't make the LD matrix
# singular. CpGs left with fewer than MIN_SNPS SNPs are reported as not tested.
#
# Output:  results/phase1/cis_mr/meta_controls__{outcome}.tsv.gz
#            one row per primary MR hit: the step 4 estimate (Wald/IVW), PCA-IVW and PC-GMM
#            estimates, number of SNPs and components, and the heterogeneity test.
# Usage:   Rscript scripts/R/13_cis_mr_regional.R [outcome]   (default nalls2019)
# =============================================================================

source("scripts/R/phase1_lib.R")
suppressPackageStartupMessages(library(MendelianRandomization))
config <- load_config()

command_line_arguments <- commandArgs(trailingOnly = TRUE)
outcome_name <- if (length(command_line_arguments)) command_line_arguments[1] else "nalls2019"
outcome <- config$outcomes[[outcome_name]]
gwas_sample_size <- outcome$n_cases + outcome$n_controls

EXPOSURE_COHORTS <- c("peg1_controls", "ppmi_controls")   # the primary exposure: controls meta
SNP_P_THRESHOLD <- 1e-4       # regional SNPs used as instruments (meta mQTL p-value)
PRUNE_R2 <- 0.90              # drop near-duplicate SNPs (r2 >= this) to keep LD invertible
PCA_VARIANCE_KEPT <- 0.99     # principal components kept: this share of the variance
MIN_SNPS <- 3                 # fewer SNPs than this: no regional analysis

output_dir <- out_path(config, "cis_mr")
dir.create(output_dir, showWarnings = FALSE)


# -----------------------------------------------------------------------------
# Primary MR hits (step 4), with their tier and instrument group (step 9)
# -----------------------------------------------------------------------------
mr_hits <- fread(out_path(config, "mr", sprintf("meta_controls__%s.tsv.gz", outcome_name)),
                 colClasses = list(character = "cpg_chr"))[fdr < config$fdr]
primary_hits_table <- fread(out_path(config, "tables", "primary_hits.tsv"),
                            select = c("cpg_id", "gene", "tier", "iv_group"))
logmsg("%s: %d primary MR hits", outcome_name, nrow(mr_hits))


# -----------------------------------------------------------------------------
# Regional mQTL statistics per cohort, with REF/ALT alleles attached.
# export_allele.txt IDs are "chr:pos:REF:ALT"; the mQTL beta is per ALT allele.
# -----------------------------------------------------------------------------
read_regional_with_alleles <- function(cohort_name) {
  pipeline <- config$cohorts[[cohort_name]]$pipeline
  regional <- fread(out_path(config, "regional_mqtl", paste0(cohort_name, ".tsv.gz")),
                    colClasses = list(character = c("cpg_id", "snp_id")))[cpg_id %in% mr_hits$cpg_id]

  exported <- fread(pdqtl_path(config, pipeline, "positions/export_allele.txt"),
                    header = FALSE, col.names = c("id", "counted"))
  exported[, snp_id := sub(":[ACGT]+:[ACGT]+$", "", id)]
  exported <- exported[snp_id %in% regional$snp_id]
  exported[, c("chr", "pos", "ref", "alt") := tstrsplit(id, ":", fixed = TRUE)]
  exported[, pos := as.integer(pos)]

  merge(regional[, .(cpg_id, snp_id, beta, se, eaf, n)],
        exported[, .(snp_id, chr, pos, ref, alt)], by = "snp_id")
}

peg_regional <- read_regional_with_alleles(EXPOSURE_COHORTS[1])
ppmi_regional <- read_regional_with_alleles(EXPOSURE_COHORTS[2])

# Fixed-effect meta-analysis per (CpG, SNP), for SNPs with the same alleles in both cohorts.
both_cohorts <- merge(peg_regional, ppmi_regional, by = c("cpg_id", "snp_id"), suffixes = c("_peg", "_ppmi"))
both_cohorts <- both_cohorts[ref_peg == ref_ppmi & alt_peg == alt_ppmi]
both_cohorts[, `:=`(weight_peg  = 1 / se_peg^2,
                    weight_ppmi = 1 / se_ppmi^2)]
regional <- both_cohorts[, .(
  cpg_id,
  snp_id,
  chr  = chr_peg,
  pos  = pos_peg,
  ref  = ref_peg,
  alt  = alt_peg,
  beta = (beta_peg * weight_peg + beta_ppmi * weight_ppmi) / (weight_peg + weight_ppmi),
  se   = sqrt(1 / (weight_peg + weight_ppmi)),
  eaf  = (eaf_peg * n_peg + eaf_ppmi * n_ppmi) / (n_peg + n_ppmi),
  n    = n_peg + n_ppmi)]
regional[, p := 2 * pnorm(-abs(beta / se))]
exposure_sample_size <- max(regional$n)
rm(peg_regional, ppmi_regional, both_cohorts)
logmsg("controls meta regional statistics: %d CpGs, %s CpG-SNP pairs",
       uniqueN(regional$cpg_id), format(nrow(regional), big.mark = ","))


# -----------------------------------------------------------------------------
# Harmonise the GWAS to the ALT allele (same function as steps 2 and 7)
# -----------------------------------------------------------------------------
regional_snps <- unique(regional[, .(snp_id, chr, pos, ref, alt, eaf)], by = "snp_id")
gwas <- read_gwas(outcome$file)
gwas_at_positions <- gwas[unique(regional_snps[, .(chr, pos)]), on = c("chr", "pos"), nomatch = NULL]
harmonised <- harmonise_gwas(regional_snps, gwas_at_positions, config$instruments)[is.na(drop)]
rm(gwas, gwas_at_positions)
gc(verbose = FALSE)
regional <- merge(regional, harmonised[, .(snp_id, beta_y, se_y)], by = "snp_id")


# -----------------------------------------------------------------------------
# 1000G EUR dosages, recoded to count the ALT allele (as in step 7)
# -----------------------------------------------------------------------------
reference_panel <- fread(config$clump$panel)
eur_keep_file <- tempfile()
writeLines(c("#IID", reference_panel[super_pop == config$clump$super_pop, sample]), eur_keep_file)

load_eur_dosages <- function(chromosome) {
  reference_prefix <- sub("\\{chrom\\}", chromosome, config$clump$ref_prefix)
  reference_variants <- fread(cmd = sprintf("grep -v '^##' %s.pvar | cut -f1-5", reference_prefix),
                              colClasses = list(character = c("#CHROM", "ID")))
  setnames(reference_variants, c("chr", "pos", "kid", "kref", "kalt"))

  # match on position and the same allele pair, in either orientation
  chromosome_snps <- unique(regional[chr == chromosome, .(snp_id, pos, ref, alt)])
  matched <- merge(chromosome_snps, reference_variants[, !"chr"], by = "pos")[
    (ref == kref & alt == kalt) | (ref == kalt & alt == kref)][!duplicated(snp_id)]

  variant_id_file <- tempfile()
  writeLines(matched$kid, variant_id_file)
  plink_output_prefix <- tempfile()
  stopifnot(system(sprintf(
    "%s --pfile %s --keep %s --extract %s --export Av --out %s --threads 4 --memory 8000 > /dev/null 2>&1",
    config$clump$plink2, reference_prefix, eur_keep_file, variant_id_file, plink_output_prefix)) == 0)

  traw <- fread(paste0(plink_output_prefix, ".traw"))
  dosage <- as.matrix(traw[, -(1:6)])                 # first 6 columns are variant info
  row_alt_alleles <- matched$alt[match(traw$SNP, matched$kid)]
  # plink counts its own allele; recode rows where that isn't our ALT
  counts_other_allele <- traw$COUNTED != row_alt_alleles
  dosage[counts_other_allele, ] <- 2 - dosage[counts_other_allele, ]
  rownames(dosage) <- matched$snp_id[match(traw$SNP, matched$kid)]
  dosage
}

# Only the SNPs that could be instruments are needed, which keeps the dosage matrices small.
regional <- regional[p < SNP_P_THRESHOLD]
eur_dosage_by_chromosome <- lapply(setNames(nm = unique(regional$chr)), load_eur_dosages)
logmsg("1000G EUR dosages loaded for %s SNPs",
       format(sum(vapply(eur_dosage_by_chromosome, nrow, 0L)), big.mark = ","))


# -----------------------------------------------------------------------------
# Helpers
# -----------------------------------------------------------------------------

# Greedy LD prune: walk SNPs from strongest to weakest mQTL and keep a SNP only if its
# r2 with every SNP already kept is below the threshold.
prune_near_duplicates <- function(snp_ids, mqtl_p_values, ld_correlation, r2_threshold) {
  snps_by_strength <- snp_ids[order(mqtl_p_values)]
  kept <- character(0)
  for (snp in snps_by_strength) {
    if (!length(kept) || max(ld_correlation[snp, kept]^2) < r2_threshold) kept <- c(kept, snp)
  }
  kept
}

# PCA-IVW (Burgess et al. 2017).
#   beta_exposure, beta_outcome, se_outcome: per-SNP summary statistics (same allele)
#   ld_correlation: SNP-SNP correlation matrix (signed, same allele coding)
# Returns the estimate, its standard error (random effects: inflated by the residual
# standard error when there is over-dispersion), the number of components, and Cochran's Q.
pca_ivw <- function(beta_exposure, beta_outcome, se_outcome, ld_correlation) {
  # Weighted LD matrix: how strongly each pair of SNPs carries the exposure signal.
  exposure_strength <- beta_exposure / se_outcome
  weighted_ld <- outer(exposure_strength, exposure_strength) * ld_correlation
  decomposition <- eigen(weighted_ld, symmetric = TRUE)
  variance_share <- cumsum(decomposition$values) / sum(decomposition$values)
  n_components <- which(variance_share >= PCA_VARIANCE_KEPT)[1]
  component_loadings <- decomposition$vectors[, seq_len(n_components), drop = FALSE]

  # Project the SNP statistics onto the components.
  beta_exposure_components <- crossprod(component_loadings, beta_exposure)
  beta_outcome_components <- crossprod(component_loadings, beta_outcome)
  outcome_covariance <- outer(se_outcome, se_outcome) * ld_correlation
  outcome_covariance_components <- crossprod(component_loadings, outcome_covariance %*% component_loadings)
  precision <- solve(outcome_covariance_components)

  # Generalised least squares of outcome on exposure components, no intercept.
  information <- as.numeric(t(beta_exposure_components) %*% precision %*% beta_exposure_components)
  estimate <- as.numeric(t(beta_exposure_components) %*% precision %*% beta_outcome_components) / information
  se_fixed_effect <- sqrt(1 / information)

  # Heterogeneity across components: does one causal effect fit them all?
  residuals <- beta_outcome_components - estimate * beta_exposure_components
  cochran_q <- as.numeric(t(residuals) %*% precision %*% residuals)
  q_degrees_of_freedom <- n_components - 1
  q_p_value <- if (q_degrees_of_freedom > 0) pchisq(cochran_q, q_degrees_of_freedom, lower.tail = FALSE) else NA_real_
  residual_standard_error <- if (q_degrees_of_freedom > 0) sqrt(cochran_q / q_degrees_of_freedom) else 1
  se_random_effects <- se_fixed_effect * max(1, residual_standard_error)

  list(estimate = estimate,
       se = se_random_effects,
       p = 2 * pnorm(-abs(estimate / se_random_effects)),
       n_components = n_components,
       q = cochran_q,
       q_df = q_degrees_of_freedom,
       q_p = q_p_value)
}

# PC-GMM from the MendelianRandomization package; NA on failure.
pc_gmm <- function(beta_exposure, se_exposure, beta_outcome, se_outcome, ld_correlation) {
  mr_object <- mr_input(bx = beta_exposure, bxse = se_exposure, by = beta_outcome, byse = se_outcome,
                        correlation = ld_correlation)
  fit <- tryCatch(suppressWarnings(mr_pcgmm(mr_object, nx = exposure_sample_size, ny = gwas_sample_size,
                                            thres = PCA_VARIANCE_KEPT)),
                  error = function(e) NULL)
  if (is.null(fit)) return(list(estimate = NA_real_, se = NA_real_, p = NA_real_, overdispersion = NA_real_))
  # With robust = TRUE (the default) the fit reports an estimated over-dispersion
  # parameter rather than a heterogeneity p-value; near 0 means little over-dispersion.
  list(estimate = fit@Estimate,
       se = fit@StdError,
       p = fit@Pvalue,
       overdispersion = fit@Overdispersion)
}


# -----------------------------------------------------------------------------
# Main: one CpG at a time
# -----------------------------------------------------------------------------
results_per_cpg <- list()

for (cpg in mr_hits$cpg_id) {
  region <- regional[cpg_id == cpg]
  result_row <- data.table(cpg_id = cpg, n_snps_p_threshold = nrow(region), n_snps_used = 0L,
                           n_components = NA_integer_,
                           pca_ivw_b = NA_real_, pca_ivw_se = NA_real_, pca_ivw_p = NA_real_,
                           pca_ivw_q = NA_real_, pca_ivw_q_df = NA_integer_, pca_ivw_q_p = NA_real_,
                           pcgmm_b = NA_real_, pcgmm_se = NA_real_, pcgmm_p = NA_real_,
                           pcgmm_overdispersion = NA_real_)

  if (nrow(region)) {
    eur_dosage <- eur_dosage_by_chromosome[[region$chr[1]]]
    # SNPs in the EUR panel and polymorphic there (otherwise their LD is undefined)
    in_panel <- intersect(region$snp_id, rownames(eur_dosage))
    panel_sd <- apply(eur_dosage[in_panel, , drop = FALSE], 1, sd)
    region <- region[snp_id %in% names(panel_sd)[panel_sd > 0]]
  }

  if (nrow(region) >= MIN_SNPS) {
    full_ld <- cor(t(eur_dosage[region$snp_id, , drop = FALSE]))
    kept_snps <- prune_near_duplicates(region$snp_id, region$p, full_ld, PRUNE_R2)
    region <- region[match(kept_snps, snp_id)]
    result_row[, n_snps_used := nrow(region)]
  }

  if (nrow(region) >= MIN_SNPS) {
    ld_correlation <- full_ld[region$snp_id, region$snp_id]
    pca_result <- pca_ivw(region$beta, region$beta_y, region$se_y, ld_correlation)
    gmm_result <- pc_gmm(region$beta, region$se, region$beta_y, region$se_y, ld_correlation)
    result_row[, `:=`(n_components = pca_result$n_components,
                      pca_ivw_b = pca_result$estimate, pca_ivw_se = pca_result$se, pca_ivw_p = pca_result$p,
                      pca_ivw_q = pca_result$q, pca_ivw_q_df = pca_result$q_df, pca_ivw_q_p = pca_result$q_p,
                      pcgmm_b = gmm_result$estimate, pcgmm_se = gmm_result$se, pcgmm_p = gmm_result$p,
                      pcgmm_overdispersion = gmm_result$overdispersion)]
  }

  results_per_cpg[[cpg]] <- result_row
  logmsg("  %s: %d SNPs used, %s components, PCA-IVW b = %s",
         cpg, result_row$n_snps_used, result_row$n_components,
         ifelse(is.na(result_row$pca_ivw_b), "NA", sprintf("%.3f", result_row$pca_ivw_b)))
}


# -----------------------------------------------------------------------------
# Combine with the step 4 estimates and write
# -----------------------------------------------------------------------------
cis_mr <- merge(mr_hits[, .(cpg_id, cpg_chr, cpg_pos, method, n_iv, b, se, p)],
                rbindlist(results_per_cpg), by = "cpg_id")
cis_mr <- merge(primary_hits_table, cis_mr, by = "cpg_id", all.y = TRUE)
cis_mr[, `:=`(same_direction_pca_ivw = sign(pca_ivw_b) == sign(b),
              ratio_pca_ivw_to_primary = pca_ivw_b / b)]
setorder(cis_mr, p)
output_file <- file.path(output_dir, sprintf("meta_controls__%s.tsv.gz", outcome_name))
fwrite(cis_mr, output_file, sep = "\t")

tested <- cis_mr[!is.na(pca_ivw_b)]
logmsg("%d of %d hits tested; PCA-IVW same direction as primary: %d; PCA-IVW p < 0.05: %d; heterogeneity Q p < 0.05: %d",
       nrow(tested), nrow(cis_mr), sum(tested$same_direction_pca_ivw), sum(tested$pca_ivw_p < 0.05),
       sum(tested$pca_ivw_q_p < 0.05, na.rm = TRUE))
logmsg("wrote %s", output_file)
