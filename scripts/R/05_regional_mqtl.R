#!/usr/bin/env Rscript
# =============================================================================
# Phase 1, step 5: untruncated regional cis-mQTL statistics for the MR hit CpGs
# =============================================================================
#
# Why this step exists
# --------------------
# Colocalisation (steps 6-7) compares the full association signal of a region for
# methylation with that for PD. The PD-QTLs cis files keep only pairs with p < 1e-3 (PPMI)
# or p < 1e-2 (PEG). A truncated region looks like a sharper, cleaner peak than it really
# is, which biases coloc. So for every MR hit CpG we refit *every* SNP within +-1 Mb.
#
# Model: exactly the PD-QTLs model
# --------------------------------
#   methylation beta-value ~ ALT dosage + covariates    (MatrixEQTL modelLINEAR)
# on the same prepared PD-QTLs inputs:
#   results/{PIPE}/datasets/{cohort}/methylation.csv.gz, covariates.csv, id_map.csv
#   results/{PIPE}/genotypes/{cohort}.geno.tsv.gz
#   results/{PIPE}/positions/snp_positions.csv          (the SNP universe)
#
# How it is fitted (the same algebra as MatrixEQTL)
# ------------------------------------------------
# Residualise methylation y and dosage g on [intercept + covariates] (Frisch-Waugh-Lovell:
# the slope of y on g with covariates equals the slope of the residuals y~ on g~). Then
#   beta = <g~, y~> / <g~, g~>
#   r    = cor(g~, y~)
#   df   = n - 2 - n_cov
#   t    = r * sqrt(df / (1 - r^2)),   se = |beta / t|
# The result is validated against the existing truncated cis file on the pairs both
# contain; they must agree (relative difference in t < 1e-3), otherwise the script stops.
#
# Targets: CpGs with FDR < config$fdr in any results/phase1/mr/*__nalls2019.tsv.gz.
# Output:  results/phase1/regional_mqtl/{cohort}.tsv.gz   summary statistics only
#          results/phase1/regional_mqtl/validation.tsv
# No individual-level values are written or printed.
# Usage:   Rscript scripts/R/05_regional_mqtl.R [cohort ...]   (default: all in config)
# =============================================================================

source("scripts/R/phase1_lib.R")
config <- load_config()

command_line_cohorts <- commandArgs(trailingOnly = TRUE)
cohorts_to_run <- if (length(command_line_cohorts)) command_line_cohorts else names(config$cohorts)

CIS_WINDOW_BP <- 1e6     # +- 1 Mb around the CpG, as in the PD-QTLs cis analysis


# -----------------------------------------------------------------------------
# Target CpGs: significant in the primary MR of any exposure dataset.
# -----------------------------------------------------------------------------
primary_mr_files <- list.files(out_path(config, "mr"), pattern = "__nalls2019\\.tsv\\.gz$", full.names = TRUE)
significant_per_file <- lapply(primary_mr_files, function(mr_file)
  fread(mr_file, select = c("cpg_id", "fdr"))[fdr < config$fdr])
target_cpgs <- unique(rbindlist(significant_per_file)$cpg_id)
logmsg("target CpGs (FDR < %.2f in any nalls2019 analysis): %d", config$fdr, length(target_cpgs))


# -----------------------------------------------------------------------------
# Main: one cohort at a time. The model, fit and validation against the PD-QTLs cis file
# are in fit_regional_mqtl() (phase1_lib.R, section 7), shared with step 21.
# -----------------------------------------------------------------------------
validation_rows <- list()

for (cohort_name in cohorts_to_run) {
  logmsg("=== %s (%s)", cohort_name, config$cohorts[[cohort_name]]$pipeline)
  fitted <- fit_regional_mqtl(config, cohort_name, target_cpgs, window_bp = CIS_WINDOW_BP)
  fwrite(fitted$statistics, out_path(config, "regional_mqtl", paste0(cohort_name, ".tsv.gz")), sep = "\t")
  logmsg("  wrote %s pair statistics", format(nrow(fitted$statistics), big.mark = ","))
  validation_rows[[cohort_name]] <- fitted$validation
}

# Validation table. When only some cohorts were run, keep the other cohorts' existing rows.
validation_file <- out_path(config, "regional_mqtl", "validation.tsv")
validation <- rbindlist(validation_rows)
if (file.exists(validation_file) && length(command_line_cohorts)) {
  previous_rows <- fread(validation_file)[!cohort %in% validation$cohort]
  validation <- rbind(previous_rows, validation)
}
fwrite(validation, validation_file, sep = "\t")
