#!/usr/bin/env Rscript
# =============================================================================
# Phase 1, step 4a: methylation standard deviation per CpG, for MR estimates per SD
# =============================================================================
#
# Why this step exists
# --------------------
# Step 4's raw estimate is the log-OR of PD per 1.0 change in methylation beta-value, and
# we used to headline the OR per 0.1 beta-value. That scale depends on how the array was
# normalised: for one FDFT1 probe the first stage differs ~1.6x between PEG's raw and
# processed beta (step 20). A per-SD scale is invariant to any linear rescaling, and lets
# CpGs with very different methylation variability be compared. So the headline effect
# becomes the OR per SD of methylation, with the OR per 0.1 kept as a secondary column.
#
# Which SD
# --------
#   sd           SD of the methylation beta-value across the people analysed in the mQTL
#                run (methylation AND covariates AND genotypes; the same samples as the
#                first stage). This is the headline scale: "per SD of blood methylation in
#                the population sampled".
#   sd_residual  SD after regressing out the mQTL covariates (residual df n - 1 - n_cov).
#                Kept for comparison with GoDMC, whose per-SD effects are on
#                covariate-adjusted, standardised methylation. Not used for the headline.
# Meta-analysed exposures (step 4) use the pooled within-cohort SD of their cohorts,
#   sqrt( sum_k (n_k - 1) sd_k^2 / sum_k (n_k - 1) ),
# so a mean difference between cohorts (450K vs EPIC, different normalisation) doesn't
# inflate it. This is an approximation: the meta beta is a precision-weighted average of
# cohort betas on their own beta scales.
#
# Inputs:  PD-QTLs prepared mQTL datasets (results/{PIPE}/datasets/{cohort}/), all cohorts
#          in config$cohorts
# Output:  results/phase1/methylation_sd/{cohort}.tsv.gz
#          columns cpg_id, n, mean, sd, sd_residual (summary statistics only)
# Usage:   Rscript scripts/R/04a_methylation_sd.R [cohort ...]   (default: all in config)
#          Run before step 4.
# =============================================================================

source("scripts/R/phase1_lib.R")
config <- load_config()

command_line_cohorts <- commandArgs(trailingOnly = TRUE)
cohorts_to_run <- if (length(command_line_cohorts)) command_line_cohorts else names(config$cohorts)

for (cohort_name in cohorts_to_run) {
  logmsg("=== %s", cohort_name)
  samples <- align_mqtl_samples(config, cohort_name)

  # Whole methylation matrix (CpGs x people), only the analysed people's columns.
  # Columns are chosen by position: PPMI's IDs are numbers (PATNO), which fread's select
  # would not reliably treat as names.
  header <- read_gz_header(samples$methylation_file, ",")
  column_positions <- c(1L, match(samples$methylation_ids, header))
  stopifnot(!anyNA(column_positions))
  methylation_rows <- fread(samples$methylation_file, select = column_positions, colClasses = list(character = 1L))
  cpg_ids <- methylation_rows[[1]]
  methylation <- t(as.matrix(methylation_rows[, -1]))   # people x CpGs, in aligned order
  rm(methylation_rows)
  invisible(gc())
  logmsg("  %s CpGs x %d people (config n_samples %d)", format(length(cpg_ids), big.mark = ","),
         samples$n_samples, samples$cohort$n_samples)

  # Total SD and mean. CpGs with missing values (none expected) get their SD from the
  # non-missing people.
  n_non_missing <- colSums(!is.na(methylation))
  cpg_mean <- colMeans(methylation, na.rm = TRUE)
  cpg_sd <- sqrt(colSums(sweep(methylation, 2, cpg_mean)^2, na.rm = TRUE) / (n_non_missing - 1))

  # Residual SD after the mQTL covariates (only for complete CpGs).
  complete <- n_non_missing == samples$n_samples
  covariate_basis <- qr.Q(qr(cbind(1, samples$covariates)))
  residual <- methylation[, complete, drop = FALSE]
  residual <- residual - covariate_basis %*% crossprod(covariate_basis, residual)
  residual_df <- samples$n_samples - ncol(covariate_basis)
  cpg_sd_residual <- rep(NA_real_, length(cpg_ids))
  cpg_sd_residual[complete] <- sqrt(colSums(residual^2) / residual_df)
  rm(methylation, residual)
  invisible(gc())

  result <- data.table(cpg_id = cpg_ids, n = n_non_missing, mean = cpg_mean, sd = cpg_sd, sd_residual = cpg_sd_residual)
  fwrite(result, out_path(config, "methylation_sd", paste0(cohort_name, ".tsv.gz")), sep = "\t")
  logmsg("  median SD %.4f (residual %.4f); CpGs with missing values: %d",
         median(result$sd), median(result$sd_residual, na.rm = TRUE), sum(!complete))
}
