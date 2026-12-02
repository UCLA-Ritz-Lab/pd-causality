#!/usr/bin/env Rscript
# =============================================================================
# Phase 1, step 2: harmonise exposure SNPs with each PD GWAS
# =============================================================================
#
# What this step does
# -------------------
# MR needs the SNP -> methylation effect and the SNP -> PD effect to refer to the same
# allele. The GWAS files have no rsIDs, so SNPs are matched on chr:pos plus alleles.
#
# The exposure's effect allele is ALT and its other allele is REF (HRC-imputed .pvar, GRCh37
# forward strand). For each exposure SNP, the GWAS row at the same chr:pos is matched on
# alleles (see harmonise_gwas() in phase1_lib.R):
#   GWAS effect/other == ALT/REF     -> aligned          (sign +1)
#   GWAS effect/other == REF/ALT     -> swapped          (sign -1)
#   complement of either             -> strand flip      (sign as above)
#   palindromic (A/T, C/G)           -> oriented by allele frequency; dropped if the
#                                       exposure MAF >= palindrome_maf_max (ambiguous)
# After alignment, SNPs whose exposure and GWAS ALT frequencies differ by more than
# eaf_discordance_max are dropped. This catches allele and strand errors (the GWAS is
# European, like the cohorts).
#
# Why harmonise before clumping
# -----------------------------
# Clumping (step 3) then only chooses among SNPs that exist in the GWAS. Whether a SNP is
# present in the GWAS doesn't depend on its PD p-value, so this does not bias the MR
# estimate. The number of exposure SNPs missing from each GWAS is reported.
#
# Crossed design
# --------------
# An outcome may list `exposures:` in the config to restrict which exposures it is paired
# with: the in-house GWAS are only paired with the *other* cohort's mQTLs, so the exposure
# and outcome never come from the same people.
#
# Output:  results/phase1/harmonised/{exposure}__{outcome}.tsv.gz   one row per SNP
#          results/phase1/harmonised/summary.tsv                    counts per pairing
# Usage:   Rscript scripts/R/02_harmonise_outcome.R [outcome ...]   (default: all)
# =============================================================================

source("scripts/R/phase1_lib.R")
config <- load_config()
instrument_settings <- config$instruments

command_line_outcomes <- commandArgs(trailingOnly = TRUE)
outcomes_to_run <- if (length(command_line_outcomes)) command_line_outcomes else names(config$outcomes)


# -----------------------------------------------------------------------------
# Exposure SNPs: the unique SNPs of each step-1 dataset, with their alleles.
# -----------------------------------------------------------------------------
exposure_files <- list.files(out_path(config, "exposure"), pattern = "\\.tsv\\.gz$", full.names = TRUE)
names(exposure_files) <- sub("\\.tsv\\.gz$", "", basename(exposure_files))

read_exposure_snps <- function(exposure_file) {
  snp_rows <- fread(exposure_file, select = c("snp_id", "chr", "pos", "ref", "alt", "eaf"),
                    colClasses = list(character = c("snp_id", "chr")))
  unique(snp_rows)    # a SNP appears once per CpG it is paired with; keep one row per SNP
}
exposure_snps <- lapply(exposure_files, read_exposure_snps)

# All exposure positions, used to cut each GWAS down before matching alleles.
all_exposure_positions <- unique(rbindlist(exposure_snps)[, .(chr, pos)])
logmsg("exposure datasets: %s; unique SNP positions: %s", paste(names(exposure_snps), collapse = ", "),
       format(nrow(all_exposure_positions), big.mark = ","))


# -----------------------------------------------------------------------------
# Main: one GWAS at a time (each is several GB), paired with every allowed exposure.
# -----------------------------------------------------------------------------
summary_rows <- list()

for (outcome_name in outcomes_to_run) {
  outcome <- config$outcomes[[outcome_name]]
  logmsg("=== outcome %s: reading %s", outcome_name, outcome$file)
  gwas <- read_gwas(outcome$file)
  n_gwas_rows <- nrow(gwas)
  gwas <- gwas[all_exposure_positions, on = c("chr", "pos"), nomatch = NULL]
  logmsg("  GWAS rows: %s; at exposure positions: %s", format(n_gwas_rows, big.mark = ","),
         format(nrow(gwas), big.mark = ","))

  for (exposure_name in names(exposure_snps)) {
    # crossed design: skip exposures this outcome must not be paired with
    allowed_exposures <- outcome$exposures
    if (!is.null(allowed_exposures) && !exposure_name %in% unlist(allowed_exposures)) next

    snps <- exposure_snps[[exposure_name]]
    stopifnot(!anyDuplicated(snps$snp_id))

    harmonised_all <- harmonise_gwas(snps, gwas, instrument_settings)
    snps_at_a_gwas_position <- snps[gwas, on = c("chr", "pos"), nomatch = NULL, unique(snp_id)]
    harmonised_kept <- harmonised_all[is.na(drop)]

    fwrite(harmonised_kept[, .(snp_id, chr, pos, ref, alt, eaf_x = eaf, beta_y, se_y, eaf_y, p_y,
                               harmonise = match, palindromic = pal)],
           out_path(config, "harmonised", sprintf("%s__%s.tsv.gz", exposure_name, outcome_name)), sep = "\t")

    summary_row <- data.table(
      exposure               = exposure_name,
      outcome                = outcome_name,
      snps_exposure          = nrow(snps),
      at_gwas_position       = length(snps_at_a_gwas_position),
      allele_matched         = nrow(harmonised_all),
      allele_mismatch        = length(snps_at_a_gwas_position) - nrow(harmonised_all),
      strand_flipped         = harmonised_all[match %like% "strand", .N],
      palindromic_kept       = harmonised_kept[pal == TRUE, .N],
      dropped_palindromic    = harmonised_all[drop %in% "palindromic_ambiguous", .N],
      dropped_eaf_discordant = harmonised_all[drop %in% "eaf_discordant", .N],
      harmonised             = nrow(harmonised_kept))
    summary_row[, pct_missing_from_gwas := round(100 * (1 - harmonised / snps_exposure), 1)]
    summary_rows[[paste(exposure_name, outcome_name)]] <- summary_row

    logmsg("  %s: %s of %s SNPs harmonised (%.1f%% missing/dropped)", exposure_name,
           format(nrow(harmonised_kept), big.mark = ","), format(nrow(snps), big.mark = ","),
           summary_row$pct_missing_from_gwas)
  }

  # free the GWAS before reading the next one
  rm(gwas)
  gc(verbose = FALSE)
}

# Summary table. When only some outcomes were run, keep the other outcomes' existing rows.
harmonisation_summary <- rbindlist(summary_rows)
summary_file <- out_path(config, "harmonised", "summary.tsv")
if (length(command_line_outcomes) && file.exists(summary_file)) {
  previous_rows <- fread(summary_file)[!outcome %in% outcomes_to_run]
  harmonisation_summary <- rbind(previous_rows, harmonisation_summary)
}
fwrite(harmonisation_summary, summary_file, sep = "\t")
print(harmonisation_summary)
