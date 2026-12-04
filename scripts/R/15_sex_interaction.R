#!/usr/bin/env Rscript
# =============================================================================
# Phase 1, step 15: does the first stage (instrument -> methylation) differ by sex?
# =============================================================================
#
# Why this step exists
# --------------------
# A Wald ratio pooled over men and women assumes one first-stage effect, beta_x. If a
# cis-mQTL is stronger in one sex, the pooled ratio averages two different first stages.
# The causal effect could then also differ by sex. Sex is a plausible effect modifier for
# PD, which is about 1.5x more common in men. So for every primary MR hit we test the
# SNP x sex interaction on methylation.
#
# What this can and cannot show
# -----------------------------
# - It tests the FIRST stage only. A sex-specific causal estimate also needs a
#   sex-stratified PD GWAS; this step does not use one.
# - Power is limited. The controls have about 130 women and 170 men, so only large
#   differences between the sexes are detectable. For each pair the output reports the
#   smallest interaction detectable with 80% power, as a fraction of the main effect.
# - GoDMC publishes no sex-stratified results, so there is no external replication.
#
# Model, per cohort and per (hit CpG, instrument SNP) pair
# --------------------------------------------------------
#   methylation ~ ALT dosage + female + ALT dosage x female + mQTL covariates
# - PEG's mQTL covariates already include sex (the "Female" row); it is not entered twice.
# - PPMI's mQTL model had no sex covariate. Sex comes from Demographics (PPMI codes
#   SEX 1 = male, 0 = female, as in step 8).
# With female coded 0/1:
#   beta_male   = coefficient of dosage
#   beta_female = coefficient of dosage + coefficient of the interaction
#   beta_int    = beta_female - beta_male
# Signs are oriented to the ALT allele of the primary instrument (controls meta). A cohort
# whose REF/ALT is swapped at that SNP is flipped; a cohort with other alleles is dropped.
#
# Meta-analysis: fixed-effect inverse-variance across cohorts.
# - Primary: controls (PEG1 + PPMI). Same samples as the primary exposure.
# - Sensitivity: controls + cases (all four). Case methylation is post-diagnosis, so the
#   first stage there is suspect (see step 1), but the extra people roughly double power.
# BH FDR across the tested pairs.
#
# Targets: the primary MR hits in results/phase1/tables/primary_hits.tsv, with every
# instrument SNP the primary MR used (from results/phase1/instruments/).
# Output:  results/phase1/sex_interaction/per_cohort.tsv
#          results/phase1/sex_interaction/meta.tsv
# Summary statistics and sex counts per cohort only; no individual-level values.
# Usage:   Rscript scripts/R/15_sex_interaction.R
# =============================================================================

source("scripts/R/phase1_lib.R")
config <- load_config()

CONTROL_COHORTS <- c("peg1_controls", "ppmi_controls")
ALL_COHORTS <- c("peg1_controls", "ppmi_controls", "peg1_cases", "ppmi_cases")
PPMI_DEMOGRAPHICS <- "data/raw/PPMI_covariates/Demographics_14Dec2025.csv"

# For the minimum detectable interaction: two-sided alpha Bonferroni-corrected over the
# tested pairs, 80% power.
POWER <- 0.80

dir.create(out_path(config, "sex_interaction"), showWarnings = FALSE, recursive = TRUE)


# -----------------------------------------------------------------------------
# Targets: (hit CpG, instrument SNP, REF, ALT) from the primary analysis
# -----------------------------------------------------------------------------
primary_hits <- fread(out_path(config, "tables", "primary_hits.tsv"),
                      select = c("cpg_id", "gene", "tier", "iv_group"))
instruments <- fread(out_path(config, "instruments", "meta_controls__nalls2019.tsv.gz"),
                     select = c("cpg_id", "snp_id", "ref", "alt", "beta", "se"),
                     colClasses = list(character = c("cpg_id", "snp_id")))
target_pairs <- merge(primary_hits, instruments, by = "cpg_id")
setnames(target_pairs, c("ref", "alt", "beta", "se"), c("iv_ref", "iv_alt", "meta_beta_x", "meta_se_x"))
logmsg("targets: %d hit CpGs, %d (CpG, instrument) pairs",
       uniqueN(target_pairs$cpg_id), nrow(target_pairs))


# -----------------------------------------------------------------------------
# Reading helpers (the same awk filter as step 5: only the needed rows are read)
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

# REF/ALT of each SNP as counted in this cohort's genotype matrix.
# export_allele.txt IDs are "chr:pos:REF:ALT"; dosages count ALT.
cohort_alleles <- function(pipeline, snp_ids) {
  exported <- fread(pdqtl_path(config, pipeline, "positions/export_allele.txt"),
                    header = FALSE, col.names = c("id", "counted"))
  exported[, snp_id := sub(":[ACGT]+:[ACGT]+$", "", id)]
  exported <- exported[snp_id %in% snp_ids]
  exported[, c("chr", "pos", "ref", "alt") := tstrsplit(id, ":", fixed = TRUE)]
  unique(exported[, .(snp_id, cohort_ref = ref, cohort_alt = alt)], by = "snp_id")
}

# 1 = female, 0 = male, in the order of `methylation_ids`.
female_indicator <- function(cohort_name, covariates, methylation_ids) {
  if (startsWith(cohort_name, "peg")) {
    return(as.numeric(unlist(covariates["Female", methylation_ids])))
  }
  demographics <- fread(PPMI_DEMOGRAPHICS, select = c("PATNO", "SEX"), colClasses = list(character = "PATNO"))
  demographics <- unique(demographics[, .(PATNO = trimws(PATNO), SEX)])
  stopifnot(!anyDuplicated(demographics$PATNO))
  sex_code <- demographics$SEX[match(methylation_ids, demographics$PATNO)]
  stopifnot(!anyNA(sex_code), all(sex_code %in% c(0, 1)))
  as.numeric(sex_code == 0)     # PPMI: 0 = female
}


# -----------------------------------------------------------------------------
# Per-cohort interaction fits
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

  female <- female_indicator(cohort_name, covariates, methylation_ids)
  # Sex enters the model explicitly, so drop PEG's own sex covariate.
  other_covariates <- t(as.matrix(covariates[setdiff(rownames(covariates), "Female"), methylation_ids, drop = FALSE]))
  storage.mode(other_covariates) <- "double"
  logmsg("  samples %d: %d female, %d male", length(female), sum(female), sum(1 - female))

  # Methylation (samples x CpGs) and dosages (samples x SNPs) for the targets only
  methylation_rows <- read_rows(methylation_file, unique(target_pairs$cpg_id), ",")
  methylation <- t(as.matrix(methylation_rows[, methylation_ids, with = FALSE]))
  colnames(methylation) <- methylation_rows[[1]]

  genotype_rows <- read_rows(genotype_file, unique(target_pairs$snp_id), "\t")
  dosage <- t(as.matrix(genotype_rows[, genotype_ids, with = FALSE]))
  colnames(dosage) <- genotype_rows[[1]]

  # Orient to the instrument's ALT allele
  pairs <- merge(target_pairs, cohort_alleles(pipeline, colnames(dosage)), by = "snp_id")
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
    fit <- lm(y ~ g * female + other_covariates)
    coefficients <- coef(fit)
    covariance <- vcov(fit)
    beta_male <- coefficients[["g"]]
    beta_int <- coefficients[["g:female"]]
    se_female <- sqrt(covariance["g", "g"] + covariance["g:female", "g:female"] + 2 * covariance["g", "g:female"])
    .(beta_male   = orientation * beta_male,
      se_male     = sqrt(covariance["g", "g"]),
      beta_female = orientation * (beta_male + beta_int),
      se_female   = se_female,
      beta_int    = orientation * beta_int,
      se_int      = sqrt(covariance["g:female", "g:female"]),
      eaf_female  = if (orientation == 1) mean(g[female == 1]) / 2 else 1 - mean(g[female == 1]) / 2,
      eaf_male    = if (orientation == 1) mean(g[female == 0]) / 2 else 1 - mean(g[female == 0]) / 2)
  }, by = .(cpg_id, snp_id)]
  results[, `:=`(cohort = cohort_name, n_female = sum(female), n_male = sum(1 - female))]
  results
}

per_cohort <- rbindlist(lapply(ALL_COHORTS, fit_cohort))
per_cohort[, p_int := 2 * pnorm(-abs(beta_int / se_int))]
fwrite(per_cohort, out_path(config, "sex_interaction", "per_cohort.tsv"), sep = "\t")


# -----------------------------------------------------------------------------
# Fixed-effect meta-analysis of the male, female and interaction effects
# -----------------------------------------------------------------------------
inverse_variance_meta <- function(beta, se) {
  weight <- 1 / se^2
  list(beta = sum(weight * beta) / sum(weight), se = sqrt(1 / sum(weight)))
}

meta_over <- function(cohorts, label) {
  per_cohort[cohort %in% cohorts, {
    male <- inverse_variance_meta(beta_male, se_male)
    female <- inverse_variance_meta(beta_female, se_female)
    interaction <- inverse_variance_meta(beta_int, se_int)
    .(cohorts_used = paste(cohort, collapse = "+"),
      n_female = sum(n_female), n_male = sum(n_male),
      beta_male = male$beta, se_male = male$se,
      beta_female = female$beta, se_female = female$se,
      beta_int = interaction$beta, se_int = interaction$se,
      # heterogeneity of the interaction between cohorts (Cochran's Q)
      q_int_p = if (.N > 1) pchisq(sum((beta_int - interaction$beta)^2 / se_int^2), .N - 1, lower.tail = FALSE) else NA_real_)
  }, by = .(cpg_id, snp_id)][, analysis := label]
}

meta <- rbind(meta_over(CONTROL_COHORTS, "controls"), meta_over(ALL_COHORTS, "controls_and_cases"))
meta[, p_int := 2 * pnorm(-abs(beta_int / se_int))]
meta[, fdr_int := p.adjust(p_int, "BH"), by = analysis]
# female / male ratio of the first stage; ratio of Wald ratios is its inverse
meta[, ratio_female_to_male := beta_female / beta_male]

# Smallest |beta_int| detectable with 80% power at Bonferroni alpha, relative to the
# sex-pooled first stage (approximated by the mean of the two sex-specific effects).
meta[, n_tests := .N, by = analysis]
meta[, detectable_int_fraction :=
       (qnorm(1 - 0.05 / (2 * n_tests)) + qnorm(POWER)) * se_int / abs((beta_male + beta_female) / 2)]

meta <- merge(target_pairs[, .(cpg_id, snp_id, gene, tier, iv_group)], meta, by = c("cpg_id", "snp_id"))
setorder(meta, analysis, p_int)
fwrite(meta, out_path(config, "sex_interaction", "meta.tsv"), sep = "\t")


# -----------------------------------------------------------------------------
# Console summary
# -----------------------------------------------------------------------------
for (label in unique(meta$analysis)) {
  rows <- meta[analysis == label]
  logmsg("--- %s: %d pairs; women %d, men %d", label, nrow(rows), rows$n_female[1], rows$n_male[1])
  logmsg("  interaction p < 0.05: %d (expected by chance %.1f); FDR < 0.05: %d; Bonferroni: %d",
         sum(rows$p_int < 0.05), 0.05 * nrow(rows), sum(rows$fdr_int < 0.05),
         sum(rows$p_int < 0.05 / nrow(rows)))
  logmsg("  lambda (interaction chi-square): %.2f",
         median(qchisq(rows$p_int, 1, lower.tail = FALSE)) / qchisq(0.5, 1))
  logmsg("  female/male first-stage ratio: median %.2f (IQR %.2f-%.2f)",
         median(rows$ratio_female_to_male), quantile(rows$ratio_female_to_male, 0.25),
         quantile(rows$ratio_female_to_male, 0.75))
  logmsg("  detectable interaction (80%% power, Bonferroni) as a fraction of beta_x: median %.2f",
         median(rows$detectable_int_fraction))
  print(rows[1:min(6, .N), .(gene, tier, iv_group, beta_male = signif(beta_male, 3),
                             beta_female = signif(beta_female, 3), ratio = round(ratio_female_to_male, 2),
                             p_int = signif(p_int, 2), fdr_int = signif(fdr_int, 2), q_int_p = signif(q_int_p, 2))])
}
