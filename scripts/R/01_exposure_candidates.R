#!/usr/bin/env Rscript
# =============================================================================
# Phase 1, step 1: candidate cis-mQTL instruments for each exposure dataset
# =============================================================================
#
# What this step does
# -------------------
# An "exposure dataset" is one set of cis-mQTL results: a single cohort (e.g. PPMI
# controls) or a meta-analysis of cohorts (META_MQTL). For each dataset this step collects
# every (SNP, CpG) pair below the p-value threshold and prepares it for MR:
#
#   1. Read the pairs at p < instruments$p_threshold.
#   2. Single cohorts: convert MatrixEQTL's t statistic to an equivalent z statistic, so
#      that z, -log10 p and F mean the same thing across datasets (see the comment there).
#   3. Attach the CpG position, and drop SNP-in-probe artefacts: a SNP within
#      snp_in_probe_bp of the CpG can change the probe's hybridisation and create a fake
#      mQTL.
#   4. Attach REF/ALT alleles from each pipeline's positions/export_allele.txt. The mQTL
#      beta is per ALT allele (the counted allele), so effect_allele = ALT and
#      other_allele = REF.
#      Meta datasets must have identical REF/ALT in every contributing pipeline. Each
#      pipeline picks its multiallelic record by its own frequencies, so a handful of
#      multiallelic sites disagree; those are dropped.
#   5. Attach the ALT allele frequency (the cohort-wide .afreq; for a meta dataset, the
#      sample-size-weighted mean across pipelines).
#
# Clumping to independent instruments happens later, in step 3.
#
# Output:  results/phase1/exposure/{dataset}.tsv.gz   all candidate pairs
#          results/phase1/exposure/summary.tsv        counts per dataset
# Usage:   Rscript scripts/R/01_exposure_candidates.R [dataset ...]   (default: all in config)
# =============================================================================

source("scripts/R/phase1_lib.R")
config <- load_config()

command_line_datasets <- commandArgs(trailingOnly = TRUE)
datasets_to_run <- if (length(command_line_datasets)) command_line_datasets else names(config$exposures)

p_threshold <- config$instruments$p_threshold
z_threshold <- z_for_p(p_threshold)       # the meta files are filtered on z, not p
snp_in_probe_bp <- config$instruments$snp_in_probe_bp


# -----------------------------------------------------------------------------
# Read the candidate (SNP, CpG) pairs for one exposure dataset.
# The files are large, so they are pre-filtered with awk before R reads them.
# Returns columns snp_id, cpg_id, beta, se, z (meta) or tstat (cohort), Q_pval, I2, chr, pos.
# -----------------------------------------------------------------------------
read_candidate_pairs <- function(exposure) {
  pairs_file <- pdqtl_path(config, exposure$file)

  if (exposure$type == "meta") {
    # META_MQTL csv columns: pair_id, snp_id, cpg_id, meta_beta, meta_se, meta_pval,
    # meta_z, ... Keep rows with |meta_z| above the threshold, and drop pair_id and
    # meta_pval (column 6), which can underflow.
    shell_command <- sprintf(
      "zcat %s | awk -F, 'NR==1 || $7 > %.6f || $7 < -%.6f' | cut -d, -f2-5,7-10",
      shQuote(pairs_file), z_threshold, z_threshold)
    pairs <- fread(cmd = shell_command, colClasses = list(character = c("snp_id", "cpg_id")))
    setnames(pairs, c("meta_beta", "meta_se", "meta_z"), c("beta", "se", "z"))
    pairs[, Q := NULL]
  } else {
    # MatrixEQTL output: SNP, gene, beta, t-stat, p-value, FDR (sorted by p).
    # Keep rows with p below the threshold.
    shell_command <- sprintf(
      "zcat %s | awk -F'\\t' 'NR==1 || $5 < %g' | cut -f1-4",
      shQuote(pairs_file), p_threshold)
    pairs <- fread(cmd = shell_command, colClasses = list(character = c("SNP", "gene")))
    setnames(pairs, c("SNP", "gene", "t-stat"), c("snp_id", "cpg_id", "tstat"))
    pairs[, se := abs(beta / tstat)]
    # heterogeneity statistics exist only for meta-analyses
    pairs[, `:=`(Q_pval = NA_real_, I2 = NA_real_)]
  }

  # SNP IDs may carry alleles ("chr:pos:REF:ALT"); the mQTL files key SNPs by "chr:pos".
  pairs[, snp_id := sub(":[ACGT]+:[ACGT]+$", "", snp_id)]
  pairs[, c("chr", "pos") := tstrsplit(snp_id, ":", fixed = TRUE)]
  pairs[, pos := as.integer(pos)]
  pairs
}


# -----------------------------------------------------------------------------
# REF/ALT alleles and ALT frequency for one genotype pipeline (e.g. PPMI_MQTL).
# The table is read once per pipeline and kept in memory, because meta datasets reuse it.
# Returns columns snp_id, ref, alt, eaf (= ALT frequency) for the requested SNPs.
# -----------------------------------------------------------------------------
allele_table_cache <- list()

pipeline_alleles <- function(pipeline, snp_ids) {
  if (is.null(allele_table_cache[[pipeline]])) {
    logmsg("  reading %s export_allele + afreq", pipeline)
    # export_allele.txt: variant ID and the allele that was counted in the dosages
    counted_alleles <- fread(pdqtl_path(config, pipeline, "positions/export_allele.txt"),
                             header = FALSE, col.names = c("id", "counted"))
    allele_frequencies <- fread(pdqtl_path(config, pipeline, "positions/cohort_allele_freq.afreq"),
                                select = c("ID", "REF", "ALT", "ALT_FREQS"))
    alleles <- merge(counted_alleles, allele_frequencies, by.x = "id", by.y = "ID")

    # Every exported variant must have a frequency, and the counted allele must be ALT;
    # otherwise the sign of the mQTL beta would be ambiguous.
    stopifnot(nrow(alleles) == nrow(counted_alleles), all(alleles$counted == alleles$ALT))

    alleles[, snp_id := sub(":[ACGT]+:[ACGT]+$", "", id)]
    # one record per position (the pipeline already chose one record per multiallelic site)
    stopifnot(!anyDuplicated(alleles$snp_id))
    allele_table_cache[[pipeline]] <<- alleles[, .(snp_id, ref = REF, alt = ALT, eaf = ALT_FREQS)]
  }
  allele_table_cache[[pipeline]][snp_id %in% snp_ids]
}


# -----------------------------------------------------------------------------
# CpG positions for the array(s) used by the dataset's cohorts.
# -----------------------------------------------------------------------------
cpg_positions <- function(exposure) {
  probe_files <- unique(vapply(exposure$cohorts, function(cohort) config$cohorts[[cohort]]$probes, ""))
  probes <- rbindlist(lapply(probe_files, function(f) fread(pdqtl_path(config, f), colClasses = "character")))
  probes <- unique(probes)
  stopifnot(!anyDuplicated(probes$cpg_id))
  probes[, .(cpg_id, cpg_chr = chr, cpg_pos = as.integer(pos))]
}


# -----------------------------------------------------------------------------
# Main: one exposure dataset at a time
# -----------------------------------------------------------------------------
summary_rows <- list()

for (dataset_name in datasets_to_run) {
  exposure <- config$exposures[[dataset_name]]
  logmsg("=== %s (%s) ===", dataset_name, exposure$type)

  # 1. Candidate pairs
  pairs <- read_candidate_pairs(exposure)
  n_pairs_below_threshold <- nrow(pairs)
  n_cpgs_below_threshold <- uniqueN(pairs$cpg_id)
  logmsg("  pairs at p < %g: %s (%s CpGs)", p_threshold,
         format(n_pairs_below_threshold, big.mark = ","), format(n_cpgs_below_threshold, big.mark = ","))

  # 2. t -> z for single cohorts.
  # MatrixEQTL reports t, not z. With n as small as 70 and 11-13 covariates, t and z
  # differ noticeably, so convert t -> p (t distribution on n - 2 - n_cov degrees of
  # freedom) -> z. Then -log10 p and F (= z^2) are comparable across datasets.
  cohort_sample_sizes <- vapply(exposure$cohorts, function(cohort) config$cohorts[[cohort]]$n_samples, 0)
  n_total <- sum(cohort_sample_sizes)
  if (exposure$type == "cohort") {
    n_covariates <- config$cohorts[[exposure$cohorts[[1]]]]$n_cov
    degrees_of_freedom <- n_total - 2 - n_covariates
    log_p_one_sided <- pt(-abs(pairs$tstat), df = degrees_of_freedom, log.p = TRUE)   # log scale: no underflow
    pairs[, z := sign(tstat) * qnorm(log_p_one_sided, lower.tail = FALSE, log.p = TRUE)]
    pairs[, tstat := NULL]
  }

  # 3. CpG position and the SNP-in-probe filter
  pairs <- merge(pairs, cpg_positions(exposure), by = "cpg_id", all.x = TRUE)
  stopifnot(!anyNA(pairs$cpg_pos))
  pairs[, dist_bp := pos - cpg_pos]
  n_snp_in_probe <- pairs[abs(dist_bp) <= snp_in_probe_bp, .N]
  pairs <- pairs[abs(dist_bp) > snp_in_probe_bp]

  # 4-5. Alleles and frequencies; for meta datasets all pipelines must agree.
  cohort_pipelines <- vapply(exposure$cohorts, function(cohort) config$cohorts[[cohort]]$pipeline, "")
  pipelines <- unique(cohort_pipelines)
  candidate_snps <- unique(pairs$snp_id)
  alleles_by_pipeline <- lapply(pipelines, pipeline_alleles, snp_ids = candidate_snps)
  names(alleles_by_pipeline) <- pipelines

  alleles <- alleles_by_pipeline[[1]]
  n_allele_mismatch <- 0L
  if (length(pipelines) > 1) {
    for (other_pipeline in pipelines[-1]) {
      other_alleles <- alleles_by_pipeline[[other_pipeline]]
      alleles <- merge(alleles, other_alleles[, .(snp_id, ref_b = ref, alt_b = alt, eaf_b = eaf)], by = "snp_id")

      # drop SNPs whose REF/ALT differ between pipelines
      disagrees <- alleles$ref != alleles$ref_b | alleles$alt != alleles$alt_b
      n_allele_mismatch <- n_allele_mismatch + sum(disagrees)
      alleles <- alleles[!disagrees]

      # ALT frequency: mean weighted by sample size (pipelines merged so far vs this one)
      n_merged_so_far <- sum(cohort_sample_sizes[cohort_pipelines != other_pipeline])
      n_this_pipeline <- sum(cohort_sample_sizes[cohort_pipelines == other_pipeline])
      alleles[, eaf := (eaf * n_merged_so_far + eaf_b * n_this_pipeline) / (n_merged_so_far + n_this_pipeline)]
      alleles[, c("ref_b", "alt_b", "eaf_b") := NULL]
    }
  }
  n_without_allele_info <- sum(!pairs$snp_id %in% alleles$snp_id)
  pairs <- merge(pairs, alleles, by = "snp_id")

  # Derived columns and output order. F = z^2 is the first-stage F for one SNP.
  pairs[, `:=`(neglog10p   = neglog10p_z(z),
               F_stat      = z^2,
               n           = n_total,
               flag_region = flag_region(chr, pos),
               dataset     = dataset_name)]
  setcolorder(pairs, c("dataset", "cpg_id", "cpg_chr", "cpg_pos", "snp_id", "chr", "pos", "dist_bp",
                       "ref", "alt", "eaf", "beta", "se", "z", "neglog10p", "F_stat", "n",
                       "Q_pval", "I2", "flag_region"))
  # strongest pair first within each CpG (step 3 relies on this order)
  setorder(pairs, cpg_id, -neglog10p)
  fwrite(pairs, out_path(config, "exposure", paste0(dataset_name, ".tsv.gz")), sep = "\t")

  summary_rows[[dataset_name]] <- data.table(
    dataset                 = dataset_name,
    n                       = n_total,
    pairs_p                 = n_pairs_below_threshold,
    cpgs_p                  = n_cpgs_below_threshold,
    dropped_snp_in_probe    = n_snp_in_probe,
    dropped_allele_mismatch = n_allele_mismatch,
    dropped_no_allele_info  = n_without_allele_info,
    pairs_kept              = nrow(pairs),
    cpgs_kept               = uniqueN(pairs$cpg_id),
    snps_kept               = uniqueN(pairs$snp_id),
    min_F                   = round(min(pairs$F_stat), 1))
  logmsg("  kept %s pairs, %s CpGs, %s unique SNPs (in-probe dropped %s, allele mismatch %s, no allele info %s)",
         format(nrow(pairs), big.mark = ","), format(uniqueN(pairs$cpg_id), big.mark = ","),
         format(uniqueN(pairs$snp_id), big.mark = ","), n_snp_in_probe, n_allele_mismatch, n_without_allele_info)
}

# Summary table. When only some datasets were run, keep the other datasets' existing rows.
dataset_summary <- rbindlist(summary_rows)
summary_file <- out_path(config, "exposure", "summary.tsv")
if (file.exists(summary_file) && length(command_line_datasets)) {
  previous_rows <- fread(summary_file)[!dataset %in% dataset_summary$dataset]
  dataset_summary <- rbind(previous_rows, dataset_summary)
}
fwrite(dataset_summary, summary_file, sep = "\t")
print(dataset_summary)
