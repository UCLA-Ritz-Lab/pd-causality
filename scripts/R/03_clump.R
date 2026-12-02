#!/usr/bin/env Rscript
# =============================================================================
# Phase 1, step 3: LD-clump candidate instruments, separately for each CpG
# =============================================================================
#
# What this step does
# -------------------
# A CpG usually has many candidate SNPs from step 1, most of them in linkage
# disequilibrium (LD) with each other and so carrying the same signal. MR methods that
# combine several instruments assume they are independent, so for each CpG we keep a set of
# approximately independent SNPs ("clumping").
#
# Greedy clumping, per CpG:
#   repeat:
#     index SNP = the most significant remaining SNP (by exposure p) that is in the LD
#                 reference panel;
#     drop the remaining SNPs with r^2 >= clump$r2 with the index SNP.
# r^2 is computed among all candidates of the CpG (its 1 Mb cis window), with no distance cap.
#
# Why not plink --clump
# ---------------------
# The same SNP can instrument several CpGs, so clumping must be done per CpG. Calling
# plink --clump thousands of times would be slow. Instead, once per chromosome, we export
# LD-reference dosages for every harmonised candidate SNP and clump in R.
#
# LD reference
# ------------
# 1000 Genomes phase 3, GRCh37, EUR (n = 503), from the ANCESTRY_REF panel (biallelic SNPs
# with global MAF >= 5%). SNPs absent from it, or monomorphic in EUR, cannot be clumped and
# cannot be index SNPs. A CpG with no eligible SNP keeps its single most significant SNP,
# flagged ld_ref = "missing".
#
# Output:  results/phase1/instruments/{exposure}__{outcome}.tsv.gz   instrument rows, with
#          exposure and outcome effects aligned to ALT
#          results/phase1/instruments/summary.tsv
# Usage:   Rscript scripts/R/03_clump.R [combo ...]   (default: every harmonised combo)
# =============================================================================

source("scripts/R/phase1_lib.R")
config <- load_config()
clump_settings <- config$clump
ld_temp_dir <- out_path(config, "tmp_ld")
dir.create(ld_temp_dir, showWarnings = FALSE)


# -----------------------------------------------------------------------------
# Combos and their candidate instruments.
# A "combo" is one exposure x outcome pairing, named "{exposure}__{outcome}".
# -----------------------------------------------------------------------------
harmonised_files <- list.files(out_path(config, "harmonised"), pattern = "__.*\\.tsv\\.gz$", full.names = TRUE)
combos <- sub("\\.tsv\\.gz$", "", basename(harmonised_files))

command_line_combos <- commandArgs(trailingOnly = TRUE)
if (length(command_line_combos)) {
  stopifnot(all(command_line_combos %in% combos))
  combos <- command_line_combos
}

# Candidates = step-1 exposure pairs whose SNP was harmonised with this outcome in step 2.
candidates_by_combo <- list()
for (combo in combos) {
  exposure_name <- sub("__.*", "", combo)
  harmonised <- fread(file.path(out_path(config, "harmonised"), paste0(combo, ".tsv.gz")),
                      colClasses = list(character = c("snp_id", "chr")))
  exposure_pairs <- fread(out_path(config, "exposure", paste0(exposure_name, ".tsv.gz")),
                          colClasses = list(character = c("snp_id", "chr", "cpg_chr")))
  # position and alleles come from the exposure file; drop the duplicates from step 2
  candidates_by_combo[[combo]] <- merge(exposure_pairs, harmonised[, !c("chr", "pos", "ref", "alt")], by = "snp_id")
  logmsg("%s: %s candidate pairs, %s CpGs", combo,
         format(nrow(candidates_by_combo[[combo]]), big.mark = ","),
         format(uniqueN(candidates_by_combo[[combo]]$cpg_id), big.mark = ","))
}

# Every SNP that any combo needs, so LD dosages are exported only once per chromosome.
all_candidate_snps <- unique(rbindlist(lapply(candidates_by_combo, function(candidates)
  candidates[, .(snp_id, chr, pos, ref, alt)])))


# -----------------------------------------------------------------------------
# Keep list of EUR samples in the LD reference panel (for plink --keep).
# -----------------------------------------------------------------------------
reference_panel <- fread(clump_settings$panel)
eur_keep_file <- file.path(ld_temp_dir, "eur.keep")
writeLines(c("#IID", reference_panel[super_pop == clump_settings$super_pop, sample]), eur_keep_file)


# -----------------------------------------------------------------------------
# Greedy clumping for one CpG.
#   ordered_snp_ids    : the CpG's candidate SNPs, most significant first
#   standardised_dosage: LD-reference dosages, one row per SNP (mean 0, SD 1), rows named
#                        by snp_id; SNPs missing from the reference have no row
# Because the rows are standardised, the correlation of two SNPs is their dot product
# divided by (number of samples - 1).
# Returns the index SNPs and how the lead SNP relates to the reference.
# -----------------------------------------------------------------------------
clump_one_cpg <- function(ordered_snp_ids, standardised_dosage) {
  snps_in_reference <- ordered_snp_ids[ordered_snp_ids %in% rownames(standardised_dosage)]
  if (!length(snps_in_reference)) {
    return(list(index = ordered_snp_ids[1], ld_ref = "missing"))
  }

  n_reference_samples <- ncol(standardised_dosage)
  index_snps <- character(0)
  remaining <- snps_in_reference
  while (length(remaining)) {
    index_snp <- remaining[1]
    index_snps <- c(index_snps, index_snp)
    remaining <- remaining[-1]
    if (!length(remaining)) break

    correlation_with_index <- as.vector(standardised_dosage[remaining, , drop = FALSE] %*%
                                          standardised_dosage[index_snp, ]) / (n_reference_samples - 1)
    remaining <- remaining[correlation_with_index^2 < clump_settings$r2]
  }

  # Was the overall most significant SNP itself usable as the first index SNP?
  lead_status <- if (snps_in_reference[1] == ordered_snp_ids[1]) "lead_in_ref" else "lead_not_in_ref"
  list(index = index_snps, ld_ref = lead_status)
}


# -----------------------------------------------------------------------------
# Main: one chromosome at a time (keeps the dosage matrix small).
# -----------------------------------------------------------------------------
clumped_by_combo <- setNames(vector("list", length(combos)), combos)

for (chromosome in c(as.character(1:22))) {
  chromosome_snps <- all_candidate_snps[chr == chromosome]
  if (!nrow(chromosome_snps)) next

  # LD-reference variants on this chromosome
  reference_prefix <- sub("\\{chrom\\}", chromosome, clump_settings$ref_prefix)
  reference_variants <- fread(cmd = sprintf("grep -v '^##' %s.pvar | cut -f1-5", reference_prefix),
                              colClasses = list(character = c("#CHROM", "ID")))
  setnames(reference_variants, c("chr", "pos", "ref_id", "kref", "kalt"))

  # Match candidates to reference variants on position and the same allele pair, in either
  # orientation (r^2 doesn't depend on which allele is counted).
  matched <- merge(chromosome_snps, reference_variants, by = "pos")[
    (ref == kref & alt == kalt) | (ref == kalt & alt == kref)]
  matched <- matched[!duplicated(snp_id)]

  # Export the matched variants' EUR dosages with plink2 (.traw: one row per variant).
  variant_id_file <- file.path(ld_temp_dir, sprintf("chr%s.ids", chromosome))
  writeLines(matched$ref_id, variant_id_file)
  plink_output_prefix <- file.path(ld_temp_dir, sprintf("chr%s", chromosome))
  plink_command <- sprintf(
    "%s --pfile %s --keep %s --extract %s --export Av --out %s --threads 4 --memory 8000 > %s.plink.log 2>&1",
    clump_settings$plink2, reference_prefix, eur_keep_file, variant_id_file, plink_output_prefix, plink_output_prefix)
  stopifnot(system(plink_command) == 0)

  traw <- fread(paste0(plink_output_prefix, ".traw"))
  dosage <- as.matrix(traw[, -(1:6)])                 # first 6 columns are variant info
  rownames(dosage) <- matched$snp_id[match(traw$SNP, matched$ref_id)]
  stopifnot(!anyNA(rownames(dosage)))

  # Drop variants that are monomorphic in EUR, then standardise each row; missing
  # genotypes become 0 (the mean) after standardising.
  row_sd <- apply(dosage, 1, sd, na.rm = TRUE)
  dosage <- dosage[!is.na(row_sd) & row_sd > 0, , drop = FALSE]
  dosage <- (dosage - rowMeans(dosage, na.rm = TRUE)) / apply(dosage, 1, sd, na.rm = TRUE)
  dosage[is.na(dosage)] <- 0
  unlink(paste0(plink_output_prefix, ".traw"))
  logmsg("chr%s: %s candidate SNPs, %s in EUR ref (polymorphic)", chromosome,
         format(nrow(chromosome_snps), big.mark = ","), format(nrow(dosage), big.mark = ","))

  # Clump every CpG on this chromosome, for every combo.
  for (combo in combos) {
    candidates <- candidates_by_combo[[combo]][cpg_chr == chromosome]
    if (!nrow(candidates)) next
    # most significant first; ties broken by F
    setorder(candidates, cpg_id, -neglog10p, -F_stat)
    index_snps_per_cpg <- candidates[, {
      clumped <- clump_one_cpg(snp_id, dosage)
      .(snp_id = clumped$index,
        ld_ref = clumped$ld_ref,
        n_candidates = .N,
        n_candidates_in_ref = sum(snp_id %in% rownames(dosage)))
    }, by = cpg_id]
    # attach the full candidate rows (effects, alleles, ...) of the index SNPs
    clumped_by_combo[[combo]][[chromosome]] <- merge(index_snps_per_cpg, candidates, by = c("cpg_id", "snp_id"))
  }

  rm(dosage, traw)
  gc(verbose = FALSE)
}


# -----------------------------------------------------------------------------
# Write the instruments per combo, and the summary.
# -----------------------------------------------------------------------------
summary_rows <- list()
for (combo in combos) {
  instruments <- rbindlist(clumped_by_combo[[combo]])
  instruments[, n_instruments := .N, by = cpg_id]
  # lead (most significant) instrument first within each CpG: step 4 relies on this order
  setorder(instruments, cpg_id, -neglog10p)
  fwrite(instruments, out_path(config, "instruments", paste0(combo, ".tsv.gz")), sep = "\t")

  per_cpg <- unique(instruments[, .(cpg_id, n_instruments, ld_ref)])
  summary_rows[[combo]] <- data.table(
    combo           = combo,
    cpgs            = nrow(per_cpg),
    instruments     = nrow(instruments),
    cpgs_1_iv       = per_cpg[n_instruments == 1, .N],
    cpgs_2_iv       = per_cpg[n_instruments == 2, .N],
    cpgs_3plus_iv   = per_cpg[n_instruments >= 3, .N],
    lead_in_ref     = per_cpg[ld_ref == "lead_in_ref", .N],
    lead_not_in_ref = per_cpg[ld_ref == "lead_not_in_ref", .N],
    no_snp_in_ref   = per_cpg[ld_ref == "missing", .N])
}

# Summary table. When only some combos were run, keep the other combos' existing rows.
clump_summary <- rbindlist(summary_rows)
summary_file <- out_path(config, "instruments", "summary.tsv")
if (length(command_line_combos) && file.exists(summary_file)) {
  previous_rows <- fread(summary_file)[!combo %in% combos]
  clump_summary <- rbind(previous_rows, clump_summary)
}
fwrite(clump_summary, summary_file, sep = "\t")
print(clump_summary)
