#!/usr/bin/env Rscript
# =============================================================================
# Phase 1, step 4: two-sample Mendelian randomization (MR), one estimate per CpG
# =============================================================================
#
# What this step does
# -------------------
# For every CpG that has at least one clumped cis-mQTL instrument (from step 3), combine
#   * the SNP -> methylation effects (exposure; beta-value scale, from the mQTL files) and
#   * the SNP -> PD effects (outcome; log-odds ratio, from the GWAS, harmonised in step 2)
# into one causal estimate: the change in PD log-odds per unit change in methylation.
#
# Effect scale
# ------------
# The raw estimate is the log-OR of PD per 1-unit increase in methylation beta-value, i.e.
# going from 0% to 100% methylated. That is not a biologically meaningful change, so we
# report two rescaled odds ratios:
#   or_per_sd   per SD of the CpG's methylation in the mQTL samples (step 4a; pooled
#               within-cohort SD for meta-analysed exposures). The headline scale: it is
#               invariant to linear rescaling of beta (array normalisation), and it makes
#               CpGs with very different variability comparable.
#   or_per_0.1  per 0.1 beta-value (10 percentage points); secondary.
# Rescaling doesn't change z or p. The SD is treated as fixed (no added uncertainty).
# The outcome is binary and these are ratio methods, so estimates are on the log-OR scale.
# ORs are non-collapsible, and this is a population-averaged two-sample estimate.
#
# Which MR method is used depends on the number of instruments (k) for the CpG
# ------------------------------------------------------------------------------
#   k = 1   Wald ratio: effect on PD divided by effect on methylation.
#   k >= 2  Inverse-variance weighted (IVW) estimate with multiplicative random effects:
#           the standard error is inflated by sqrt(Q / (k - 1)) when the instruments
#           disagree more than chance allows. Cochran's Q measures that disagreement.
#   k >= 3  Additionally the weighted median and MR-Egger (MendelianRandomization package),
#           which are robust to some invalid instruments but need at least 3 of them.
#
# Steiger directionality check
# ----------------------------
# Compares how much variance the instruments explain in methylation versus in PD liability.
# If they explain more in methylation, the direction SNP -> methylation -> PD is favoured.
# With strong cis-mQTLs this is almost always true, but we report it anyway.
#
# Multiple testing
# ----------------
# Benjamini-Hochberg FDR and Bonferroni, across CpGs, separately within each
# exposure x outcome analysis (one analysis = one instrument file).
#
# Inputs:  results/phase1/instruments/{exposure}__{outcome}.tsv.gz   (step 3)
#          results/phase1/methylation_sd/{cohort}.tsv.gz              (step 4a)
# Outputs: results/phase1/mr/{exposure}__{outcome}.tsv.gz            (one row per CpG)
#          results/phase1/mr/summary.tsv                             (one row per analysis)
# Usage:   Rscript scripts/R/04_mr.R
# =============================================================================

source("scripts/R/phase1_lib.R")
suppressPackageStartupMessages(library(MendelianRandomization))
config <- load_config()

# Constants used in the output columns
METHYLATION_STEP_FOR_OR <- 0.1     # report odds ratios per 0.1 beta-value (10 points)
Z_FOR_95_PERCENT_CI <- 1.96        # normal quantile for 95% confidence intervals
WEIGHTED_MEDIAN_BOOTSTRAP_ITERATIONS <- 1000
RANDOM_SEED <- 20261115            # the weighted-median SE uses a bootstrap


# -----------------------------------------------------------------------------
# MR estimators for one CpG.
# Arguments (vectors with one element per instrument SNP):
#   beta_exposure, se_exposure : SNP effect on methylation and its standard error
#   beta_outcome,  se_outcome  : SNP effect on PD (log-OR) and its standard error
# Each returns a named list. All of them return the same fields, in the same order, so
# that the per-CpG rows can be stacked into one table.
# -----------------------------------------------------------------------------

# Fields that are only filled in when there are enough instruments. They start as NA.
empty_multi_instrument_fields <- function() {
  list(
    Q = NA_real_, Q_p = NA_real_,                    # Cochran's Q heterogeneity (k >= 2)
    b_wm = NA_real_, se_wm = NA_real_,               # weighted median (k >= 3)
    b_egger = NA_real_, se_egger = NA_real_,         # MR-Egger slope (k >= 3)
    egger_int = NA_real_, egger_int_p = NA_real_     # MR-Egger intercept = directional pleiotropy (k >= 3)
  )
}

# One instrument: the Wald ratio.
wald_ratio <- function(beta_exposure, se_exposure, beta_outcome, se_outcome) {
  estimate <- beta_outcome / beta_exposure

  # First-order SE: treats the SNP -> methylation effect as known exactly. This is the
  # usual choice when the instrument is strong (large F), as cis-mQTLs usually are.
  se_first_order <- se_outcome / abs(beta_exposure)

  # Second-order SE (delta method): also propagates uncertainty in the SNP -> methylation
  # effect. Reported for comparison; it matters when the instrument is weak.
  se_second_order <- sqrt(se_outcome^2 / beta_exposure^2 +
                          beta_outcome^2 * se_exposure^2 / beta_exposure^4)

  c(list(method = "wald", b = estimate, se = se_first_order, se_2nd = se_second_order),
    empty_multi_instrument_fields())
}

# Two or more instruments: inverse-variance weighted, multiplicative random effects.
ivw_multiplicative_random_effects <- function(beta_exposure, beta_outcome, se_outcome) {
  n_instruments <- length(beta_exposure)

  # Each SNP gives its own Wald ratio; IVW is their weighted average, with weights equal to
  # the inverse variance of each ratio (first order).
  weights <- beta_exposure^2 / se_outcome^2
  estimate <- sum(beta_exposure * beta_outcome / se_outcome^2) / sum(weights)
  se_fixed_effect <- 1 / sqrt(sum(weights))

  # Cochran's Q: how much the per-SNP ratios scatter around the IVW estimate.
  per_snp_ratio <- beta_outcome / beta_exposure
  cochran_q <- sum((per_snp_ratio - estimate)^2 * weights)
  degrees_of_freedom <- n_instruments - 1

  # Multiplicative random effects: inflate the SE when there is more scatter than expected
  # (Q / df > 1), but never shrink it below the fixed-effect SE.
  overdispersion <- max(1, cochran_q / degrees_of_freedom)

  result <- c(list(method = "ivw_mre", b = estimate, se = se_fixed_effect * sqrt(overdispersion),
                   se_2nd = NA_real_),
              empty_multi_instrument_fields())
  result$Q <- cochran_q
  result$Q_p <- pchisq(cochran_q, degrees_of_freedom, lower.tail = FALSE)
  result
}

# Three or more instruments: add weighted median and MR-Egger to an existing IVW result.
# Either fit can fail (e.g. near-collinear instruments); its fields then stay NA.
add_weighted_median_and_egger <- function(result, beta_exposure, se_exposure, beta_outcome, se_outcome) {
  mr_data <- mr_input(bx = beta_exposure, bxse = se_exposure, by = beta_outcome, byse = se_outcome)

  weighted_median_fit <- tryCatch(
    mr_median(mr_data, weighting = "weighted", iterations = WEIGHTED_MEDIAN_BOOTSTRAP_ITERATIONS),
    error = function(e) NULL)
  if (!is.null(weighted_median_fit)) {
    result$b_wm  <- weighted_median_fit@Estimate
    result$se_wm <- weighted_median_fit@StdError
  }

  egger_fit <- tryCatch(mr_egger(mr_data), error = function(e) NULL)
  if (!is.null(egger_fit)) {
    result$b_egger     <- egger_fit@Estimate
    result$se_egger    <- egger_fit@StdError.Est
    result$egger_int   <- egger_fit@Intercept
    result$egger_int_p <- egger_fit@Pvalue.Int
  }
  result
}

# Choose the estimator(s) according to the number of instruments.
mr_for_one_cpg <- function(beta_exposure, se_exposure, beta_outcome, se_outcome) {
  n_instruments <- length(beta_exposure)

  if (n_instruments == 1) {
    return(wald_ratio(beta_exposure, se_exposure, beta_outcome, se_outcome))
  }

  result <- ivw_multiplicative_random_effects(beta_exposure, beta_outcome, se_outcome)
  if (n_instruments >= 3) {
    result <- add_weighted_median_and_egger(result, beta_exposure, se_exposure, beta_outcome, se_outcome)
  }
  result
}


# -----------------------------------------------------------------------------
# Steiger directionality: variance explained by each instrument SNP.
# -----------------------------------------------------------------------------

# In methylation: r^2 recovered from the mQTL t/z statistic and sample size.
variance_explained_in_methylation <- function(z, sample_size) {
  z^2 / (z^2 + sample_size - 2)
}

# In PD liability: the SNP's genetic variance on the log-odds scale, compared with the
# variance of the logistic distribution (pi^2 / 3), which plays the role of residual variance.
variance_explained_in_pd_liability <- function(beta_log_or, effect_allele_frequency) {
  genetic_variance <- beta_log_or^2 * 2 * effect_allele_frequency * (1 - effect_allele_frequency)
  genetic_variance / (genetic_variance + pi^2 / 3)
}


# -----------------------------------------------------------------------------
# One analysis = one instrument file = one exposure (mQTL cohort) x outcome (GWAS) pair.
# Writes the per-CpG table and returns one summary row.
# -----------------------------------------------------------------------------
# Methylation SD for an exposure dataset (step 4a). One cohort: its SD. Several cohorts
# (meta-analysis): the pooled within-cohort SD, sqrt( sum (n_k - 1) sd_k^2 / sum (n_k - 1) ),
# over the cohorts that measure the CpG.
# -----------------------------------------------------------------------------
methylation_sd_for_exposure <- function(exposure_name) {
  cohorts <- config$exposures[[exposure_name]]$cohorts
  per_cohort <- rbindlist(lapply(cohorts, function(cohort_name) {
    sd_file <- out_path(config, "methylation_sd", paste0(cohort_name, ".tsv.gz"))
    if (!file.exists(sd_file)) stop("Missing ", sd_file, " - run scripts/R/04a_methylation_sd.R first.")
    fread(sd_file, select = c("cpg_id", "n", "sd"))
  }))
  per_cohort[, .(methylation_sd = sqrt(sum((n - 1) * sd^2) / sum(n - 1))), by = cpg_id]
}


# -----------------------------------------------------------------------------
run_mr_for_instrument_file <- function(instrument_file) {
  # File names are "{exposure}__{outcome}.tsv.gz", e.g. "ppmi_controls__nalls2019.tsv.gz".
  analysis_name <- sub("\\.tsv\\.gz$", "", basename(instrument_file))
  exposure_name <- sub("__.*", "", analysis_name)
  outcome_name  <- sub(".*__", "", analysis_name)

  # Read ID and chromosome columns as text (otherwise "chr:pos" IDs can be mis-parsed).
  instruments <- fread(instrument_file, colClasses = list(character = c("snp_id", "chr", "cpg_chr")))
  logmsg("%s: %s CpGs, %s instruments", analysis_name,
         format(uniqueN(instruments$cpg_id), big.mark = ","), format(nrow(instruments), big.mark = ","))

  instruments[, r2_x := variance_explained_in_methylation(z, n)]
  instruments[, r2_y := variance_explained_in_pd_liability(beta_y, eaf_y)]

  # One row per CpG: the MR estimate plus descriptive columns about its instruments.
  # Within a CpG, the first instrument row is the lead SNP (step 3 sorts them that way).
  per_cpg <- instruments[, {
    mr_result <- mr_for_one_cpg(beta_exposure = beta, se_exposure = se,
                                beta_outcome = beta_y, se_outcome = se_y)
    instrument_description <- list(
      n_iv        = .N,
      snps        = paste(snp_id, collapse = ";"),
      min_F       = min(F_stat),
      mean_F      = mean(F_stat),
      min_dist_bp = min(abs(dist_bp)),
      r2_x        = sum(r2_x),      # total variance explained in methylation
      r2_y        = sum(r2_y),      # total variance explained in PD liability
      flag_region = paste(unique(na.omit(flag_region)), collapse = ";"),
      ld_ref      = ld_ref[1],
      cpg_chr     = cpg_chr[1],
      cpg_pos     = cpg_pos[1],
      lead_bx     = beta[1],
      lead_by     = beta_y[1],
      lead_p_y    = p_y[1])
    c(mr_result, instrument_description)
  }, by = cpg_id]

  # Test statistics, and odds ratios per SD and per 0.1 beta-value with 95% CI.
  per_cpg[, z := b / se]
  per_cpg[, p := 2 * pnorm(-abs(z))]
  per_cpg <- merge(per_cpg, methylation_sd_for_exposure(exposure_name), by = "cpg_id", all.x = TRUE)
  stopifnot(!anyNA(per_cpg$methylation_sd))
  per_cpg[, or_per_sd    := exp(methylation_sd * b)]
  per_cpg[, or_per_sd_lo := exp(methylation_sd * (b - Z_FOR_95_PERCENT_CI * se))]
  per_cpg[, or_per_sd_hi := exp(methylation_sd * (b + Z_FOR_95_PERCENT_CI * se))]
  per_cpg[, or_per_0.1    := exp(METHYLATION_STEP_FOR_OR * b)]
  per_cpg[, or_per_0.1_lo := exp(METHYLATION_STEP_FOR_OR * (b - Z_FOR_95_PERCENT_CI * se))]
  per_cpg[, or_per_0.1_hi := exp(METHYLATION_STEP_FOR_OR * (b + Z_FOR_95_PERCENT_CI * se))]
  per_cpg[, steiger_dir_ok := r2_x > r2_y]

  # Multiple testing across CpGs within this analysis.
  n_cpgs <- nrow(per_cpg)
  per_cpg[, fdr := p.adjust(p, "BH")]
  per_cpg[, p_bonf := pmin(1, p * n_cpgs)]

  # CpGs with no instrument in a flagged region get NA rather than an empty string.
  per_cpg[flag_region == "", flag_region := NA_character_]

  setorder(per_cpg, p)
  per_cpg[, exposure := exposure_name]
  per_cpg[, outcome := outcome_name]
  setcolorder(per_cpg, c("exposure", "outcome", "cpg_id", "cpg_chr", "cpg_pos", "method", "n_iv",
                         "b", "se", "z", "p", "fdr", "p_bonf",
                         "methylation_sd", "or_per_sd", "or_per_sd_lo", "or_per_sd_hi",
                         "or_per_0.1", "or_per_0.1_lo", "or_per_0.1_hi"))
  fwrite(per_cpg, out_path(config, "mr", paste0(analysis_name, ".tsv.gz")), sep = "\t")

  # Summary row for this analysis.
  is_fdr_significant <- per_cpg$fdr < config$fdr
  summary_row <- data.table(
    analysis          = analysis_name,
    cpgs              = n_cpgs,
    wald              = sum(per_cpg$method == "wald"),
    ivw               = sum(per_cpg$method != "wald"),
    fdr05             = sum(is_fdr_significant),
    bonf05            = sum(per_cpg$p_bonf < 0.05),
    fdr05_flag_region = sum(is_fdr_significant & !is.na(per_cpg$flag_region)),
    fdr05_Q_het       = sum(is_fdr_significant & per_cpg$Q_p < 0.05, na.rm = TRUE),
    steiger_ok_pct    = round(100 * mean(per_cpg$steiger_dir_ok), 1),
    # genomic-control lambda of the MR z-statistics: > 1 suggests inflation
    lambda_gc         = round(median(per_cpg$z^2) / qchisq(0.5, 1), 3))
  logmsg("  FDR<%.2f: %d CpGs (Bonferroni: %d); lambda %.3f", config$fdr,
         summary_row$fdr05, summary_row$bonf05, summary_row$lambda_gc)
  summary_row
}


# -----------------------------------------------------------------------------
# Main: run every exposure x outcome analysis, then write the summary.
# -----------------------------------------------------------------------------
instrument_files <- list.files(out_path(config, "instruments"), pattern = "__.*\\.tsv\\.gz$",
                               full.names = TRUE)

# Seed once, before all analyses, so the weighted-median bootstrap is reproducible.
set.seed(RANDOM_SEED)
summary_rows <- lapply(instrument_files, run_mr_for_instrument_file)

mr_summary <- rbindlist(summary_rows)
fwrite(mr_summary, out_path(config, "mr", "summary.tsv"), sep = "\t")
print(mr_summary)
