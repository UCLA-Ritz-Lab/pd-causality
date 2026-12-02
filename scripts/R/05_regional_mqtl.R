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
# Reading helpers for the large gzipped matrices (one row per CpG or per SNP).
# -----------------------------------------------------------------------------

# Column names from the first line of a gzipped table.
read_header <- function(table_file, separator) {
  connection <- gzcon(file(table_file, "rb"))
  on.exit(close(connection))
  trimws(strsplit(readLines(connection, n = 1), separator)[[1]])
}

# The header plus the rows whose first field is in `keys`. The filtering is done by awk
# before R reads anything, so only the needed rows of a multi-GB file are loaded.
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


# -----------------------------------------------------------------------------
# Main: one cohort at a time
# -----------------------------------------------------------------------------
validation_rows <- list()

for (cohort_name in cohorts_to_run) {
  cohort <- config$cohorts[[cohort_name]]
  pipeline <- cohort$pipeline
  dataset_dir <- pdqtl_path(config, pipeline, "datasets", cohort_name)
  logmsg("=== %s (%s)", cohort_name, pipeline)

  # --- Samples: people with methylation, covariates and genotypes ------------
  methylation_file <- file.path(dataset_dir, "methylation.csv.gz")
  genotype_file <- pdqtl_path(config, pipeline, "genotypes", paste0(cohort_name, ".geno.tsv.gz"))

  # covariates.csv: one row per covariate, one column per person
  covariates <- read.csv(file.path(dataset_dir, "covariates.csv"), row.names = 1, check.names = FALSE)
  colnames(covariates) <- sub("^X", "", trimws(colnames(covariates)))

  # id_map.csv links the methylation ID (column 1) to the genotype ID (column 2):
  # PEG: Pegid, GWAS_ID;  PPMI: PATNO, plink_iid
  id_map <- read.csv(file.path(dataset_dir, "id_map.csv"), colClasses = "character")
  methylation_id_column <- names(id_map)[1]
  genotype_id_column <- names(id_map)[2]

  methylation_ids <- read_header(methylation_file, ",")[-1]
  genotype_ids <- read_header(genotype_file, "\t")[-1]
  aligned <- id_map[id_map[[methylation_id_column]] %in% methylation_ids &
                    id_map[[methylation_id_column]] %in% colnames(covariates) &
                    id_map[[genotype_id_column]] %in% genotype_ids, ]
  n_samples <- nrow(aligned)
  n_covariates <- nrow(covariates)
  stopifnot(n_covariates == cohort$n_cov,
            !anyDuplicated(aligned[[methylation_id_column]]),
            !anyDuplicated(aligned[[genotype_id_column]]))
  degrees_of_freedom <- n_samples - 2 - n_covariates
  logmsg("  aligned samples: %d (config n_samples %d); covariates: %d", n_samples, cohort$n_samples, n_covariates)

  # Residualising on [intercept + covariates]: with Q an orthonormal basis of that design,
  # the residual of any matrix M is M - Q Q'M.
  covariate_design <- cbind(1, t(as.matrix(covariates[, aligned[[methylation_id_column]], drop = FALSE])))
  storage.mode(covariate_design) <- "double"
  covariate_basis <- qr.Q(qr(covariate_design))
  residualise <- function(matrix_samples_by_variables) {
    matrix_samples_by_variables - covariate_basis %*% crossprod(covariate_basis, matrix_samples_by_variables)
  }

  # --- Methylation of the target CpGs (samples x CpGs) -----------------------
  methylation_rows <- read_rows(methylation_file, target_cpgs, ",")
  methylation <- t(as.matrix(methylation_rows[, aligned[[methylation_id_column]], with = FALSE]))
  colnames(methylation) <- methylation_rows[[1]]
  stopifnot(!anyNA(methylation))
  methylation_residual <- residualise(methylation)
  logmsg("  target CpGs on this array: %d of %d", ncol(methylation), length(target_cpgs))

  # --- SNPs in each target CpG's window --------------------------------------
  cpg_windows <- fread(pdqtl_path(config, cohort$probes), colClasses = "character")[cpg_id %in% colnames(methylation)]
  cpg_windows[, `:=`(lo = as.integer(pos) - CIS_WINDOW_BP, hi = as.integer(pos) + CIS_WINDOW_BP)]

  snp_positions <- fread(pdqtl_path(config, pipeline, "positions", "snp_positions.csv"), colClasses = "character")
  setnames(snp_positions, 1:3, c("snp_id", "chr", "pos"))
  snp_positions[, pos := as.integer(pos)]
  # PPMI's snp_positions.csv repeats ~2k chr:pos IDs (multiallelic sites). The genotype
  # matrix has one record per position, so one row per ID is all that can be tested.
  snp_positions <- unique(snp_positions, by = "snp_id")

  # every (CpG, SNP) pair with the SNP inside the CpG's window (non-equi join)
  window_pairs <- snp_positions[cpg_windows, on = .(chr, pos >= lo, pos <= hi), nomatch = NULL,
                                .(cpg_id = i.cpg_id, snp_id = x.snp_id, snp_pos = x.pos, cpg_pos = as.integer(i.pos))]
  window_snps <- unique(window_pairs$snp_id)
  logmsg("  window SNPs: %s; SNP-CpG pairs: %s", format(length(window_snps), big.mark = ","),
         format(nrow(window_pairs), big.mark = ","))

  # --- Dosages of the window SNPs (samples x SNPs) ---------------------------
  genotype_rows <- read_rows(genotype_file, window_snps, "\t")
  stopifnot(!anyDuplicated(genotype_rows[[1]]))
  dosage <- as.matrix(genotype_rows[, aligned[[genotype_id_column]], with = FALSE])
  rownames(dosage) <- genotype_rows[[1]]
  rm(genotype_rows)
  gc(verbose = FALSE)
  dosage <- t(dosage)

  # missing dosages: impute the SNP's mean (as MatrixEQTL does)
  if (anyNA(dosage)) {
    snp_means <- colMeans(dosage, na.rm = TRUE)
    missing_cells <- which(is.na(dosage), arr.ind = TRUE)
    dosage[missing_cells] <- snp_means[missing_cells[, 2]]
  }
  alt_allele_frequency <- colMeans(dosage) / 2
  dosage_residual <- residualise(dosage)
  dosage_sum_of_squares <- colSums(dosage_residual^2)

  # --- Association statistics, CpG by CpG ------------------------------------
  pair_statistics <- window_pairs[snp_id %in% colnames(dosage)][, {
    snp_columns <- match(snp_id, colnames(dosage))
    y <- methylation_residual[, cpg_id[1]]
    cross_product <- as.vector(crossprod(dosage_residual[, snp_columns, drop = FALSE], y))
    beta <- cross_product / dosage_sum_of_squares[snp_columns]
    correlation <- cross_product / sqrt(dosage_sum_of_squares[snp_columns] * sum(y^2))
    t_statistic <- correlation * sqrt(degrees_of_freedom / (1 - correlation^2))
    .(snp_id,
      dist_bp = snp_pos - cpg_pos,
      beta    = beta,
      se      = abs(beta / t_statistic),
      t       = t_statistic,
      p       = 2 * pt(-abs(t_statistic), degrees_of_freedom),
      eaf     = alt_allele_frequency[snp_columns])
  }, by = cpg_id]
  # monomorphic SNPs give t = NaN
  pair_statistics <- pair_statistics[is.finite(t)]
  pair_statistics[, `:=`(cohort = cohort_name, n = n_samples)]
  fwrite(pair_statistics, out_path(config, "regional_mqtl", paste0(cohort_name, ".tsv.gz")), sep = "\t")
  logmsg("  wrote %s pair statistics", format(nrow(pair_statistics), big.mark = ","))

  # --- Validate against the PD-QTLs cis file on the pairs both contain -------
  cis_file <- pdqtl_path(config, pipeline, "mqtl", cohort_name, "cis_mqtls.txt.gz")
  cpg_key_file <- tempfile()
  writeLines(colnames(methylation), cpg_key_file)
  cis <- fread(cmd = sprintf("zcat %s | awk -F'\\t' 'NR==FNR{k[$1]=1; next} FNR==1 || ($2 in k)' %s -",
                             shQuote(cis_file), cpg_key_file),
               colClasses = list(character = 1:2))
  cis[, SNP := sub(":[ACGT]+:[ACGT]+$", "", SNP)]
  shared <- merge(pair_statistics, cis, by.x = c("cpg_id", "snp_id"), by.y = c("gene", "SNP"), suffixes = c("", ".cis"))

  validation_rows[[cohort_name]] <- data.table(
    cohort            = cohort_name,
    n                 = n_samples,
    shared_pairs      = nrow(shared),
    cor_beta          = cor(shared$beta, shared$beta.cis),
    max_abs_diff_beta = max(abs(shared$beta - shared$beta.cis)),
    cor_t             = cor(shared$t, shared$`t-stat`),
    max_rel_diff_t    = max(abs(shared$t / shared$`t-stat` - 1)))
  print(validation_rows[[cohort_name]])
  stopifnot(nrow(shared) > 0, validation_rows[[cohort_name]]$max_rel_diff_t < 1e-3)
}

# Validation table. When only some cohorts were run, keep the other cohorts' existing rows.
validation_file <- out_path(config, "regional_mqtl", "validation.tsv")
validation <- rbindlist(validation_rows)
if (file.exists(validation_file) && length(command_line_cohorts)) {
  previous_rows <- fread(validation_file)[!cohort %in% validation$cohort]
  validation <- rbind(previous_rows, validation)
}
fwrite(validation, validation_file, sep = "\t")
