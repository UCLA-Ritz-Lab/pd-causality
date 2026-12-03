#!/usr/bin/env Rscript
# =============================================================================
# Phase 1, step 14: GoDMC as an external first stage (replication and three-sample MR)
# =============================================================================
#
# Why this step exists
# --------------------
# Our mQTLs come from about 300 controls (PEG1 + PPMI). Two weaknesses follow:
#   * Replication. Reviewers will ask whether the instruments, and the MR results, hold up
#     in a large independent mQTL resource.
#   * Winner's curse. Instruments are selected (p < 5e-8) and their effects on methylation
#     (beta_X) estimated in the same people. Selection inflates beta_X, which shrinks the
#     Wald ratio beta_Y / beta_X toward the null and makes its p-value optimistic about
#     instrument strength.
#
# GoDMC (Min et al. 2021, Nat Genet 53:1311) is a blood mQTL meta-analysis of 27,750
# Europeans in 36 cohorts, independent of our samples. We use it in three ways:
#   1. Instrument replication: for each of our clumped instruments, does GoDMC find the same
#      SNP-CpG association, in the same direction?
#   2. Three-sample MR: keep OUR instrument selection, but take beta_X from GoDMC (and
#      beta_Y from the PD GWAS). The first stage is then independent of the selection, which
#      removes the winner's curse. Run for every CpG tested in step 4, with BH FDR.
#      Note: for a single-instrument Wald ratio the first-order SE is se_Y / |beta_X|, so the
#      z-score is beta_Y / se_Y whichever beta_X is used. Analysis 2 therefore corrects the
#      effect SIZE for winner's curse but reproduces our p-values exactly; it is not an
#      independent test of the association.
#   3. External instrument for the hits: GoDMC's own strongest cis SNP for each primary hit,
#      with beta_Y from the GWAS. The instrument choice is then external too. Its LD (r2,
#      1000G EUR) with our instrument is reported: a lead in high LD is the same signal with
#      a different tag. This tests whether a hit depends on one particular SNP; it does not
#      separate a causal CpG from LD confounding (both replicate with a SNP in the same LD
#      block), which is the job of colocalization and step 13.
#
# Scale: GoDMC effects are in SD units of rank-transformed, residualised methylation per
# allele (README of assoc_meta_all). So the GoDMC-based estimates are log-OR of PD per SD of
# methylation, not per beta-value unit. They are compared with ours by direction and
# significance, not by size. GoDMC is not pooled with our data: it would outweigh it ~90x
# and is on a different scale and model.
#
# Data access: the GoDMC REST API (http://api.godmc.org.uk/v0.1). Requests carry only
# public CpG IDs and SNP positions. Responses are cached as JSON under
# data/external/GoDMC/api/ so re-runs don't query again. GoDMC's cis results include only
# pairs with p < 1e-5 in at least one cohort, so an instrument missing from GoDMC is
# reported as "not found" (most likely no association in any cohort).
#
# Allele alignment: GoDMC reports the effect allele (a1) and the other allele (a2) on the
# + strand, hg19, like ours. Effects are re-expressed per our ALT allele. Palindromic SNPs are
# oriented by allele frequency and dropped if MAF is too close to 0.5, as in step 2.
#
# Output:  results/phase1/godmc/
#            instruments__{outcome}.tsv.gz : one row per (CpG, instrument): ours vs GoDMC
#            three_sample__{outcome}.tsv.gz: one row per tested CpG: our MR vs GoDMC-beta_X MR
#            hits__{outcome}.tsv           : primary hits, with all three GoDMC analyses
# Usage:   Rscript scripts/R/14_godmc.R [outcome]   (default nalls2019)
# =============================================================================

source("scripts/R/phase1_lib.R")
suppressPackageStartupMessages({
  library(httr)
  library(jsonlite)
})
config <- load_config()

command_line_arguments <- commandArgs(trailingOnly = TRUE)
outcome_name <- if (length(command_line_arguments)) command_line_arguments[1] else "nalls2019"
outcome <- config$outcomes[[outcome_name]]

GODMC_API <- "http://api.godmc.org.uk/v0.1"
QUERY_BATCH_SIZE <- 250          # CpGs per POST query
API_ATTEMPTS <- 5                # retries per request, with a pause between them
API_PAUSE_SECONDS <- 10
EXPOSURE_NAME <- "meta_controls" # our primary exposure

cache_dir <- "data/external/GoDMC/api"
dir.create(file.path(cache_dir, "batches"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(cache_dir, "cpg"), recursive = TRUE, showWarnings = FALSE)
output_dir <- out_path(config, "godmc")
dir.create(output_dir, showWarnings = FALSE)


# -----------------------------------------------------------------------------
# GoDMC API helpers (cached)
# -----------------------------------------------------------------------------

# Run one request (a function returning an httr response) with retries; returns the body text.
request_with_retries <- function(make_request) {
  for (attempt in seq_len(API_ATTEMPTS)) {
    response <- tryCatch(make_request(), error = function(e) NULL)
    if (!is.null(response) && status_code(response) == 200) return(content(response, as = "text", encoding = "UTF-8"))
    Sys.sleep(API_PAUSE_SECONDS)
  }
  stop("GoDMC API request failed after ", API_ATTEMPTS, " attempts")
}

# GoDMC rows as a data.table (empty table if none).
rows_from_json <- function(json_text) {
  parsed <- fromJSON(json_text)
  if (is.list(parsed) && !is.data.frame(parsed) && "assoc_meta" %in% names(parsed)) parsed <- parsed$assoc_meta
  if (!length(parsed) || !NROW(parsed)) return(data.table())
  as.data.table(parsed)
}

# All GoDMC cis rows for a set of CpGs x a set of SNPs (the API returns every combination
# present in its results). Cached per batch number.
fetch_cpg_snp_batch <- function(batch_number, cpg_ids, godmc_snp_names) {
  cache_file <- file.path(cache_dir, "batches", sprintf("%s__batch%04d.json", EXPOSURE_NAME, batch_number))
  if (!file.exists(cache_file)) {
    query <- list(cpgs = cpg_ids, snps = godmc_snp_names, cistrans = "cis")
    json_text <- request_with_retries(function()
      POST(paste0(GODMC_API, "/query"), body = query, encode = "json", timeout(600)))
    writeLines(json_text, cache_file)
  }
  rows_from_json(paste(readLines(cache_file, warn = FALSE), collapse = "\n"))
}

# Every GoDMC association for one CpG (cis and trans). Cached per CpG.
fetch_all_for_cpg <- function(cpg_id) {
  cache_file <- file.path(cache_dir, "cpg", paste0(cpg_id, ".json"))
  if (!file.exists(cache_file)) {
    json_text <- request_with_retries(function()
      GET(sprintf("%s/assoc_meta/cpg/%s", GODMC_API, cpg_id), timeout(600)))
    writeLines(json_text, cache_file)
  }
  rows_from_json(paste(readLines(cache_file, warn = FALSE), collapse = "\n"))
}

# Our SNP IDs are "chr:pos"; GoDMC's are "chr{chr}:{pos}:SNP" (or ":INDEL").
to_godmc_snp_name <- function(snp_id) paste0("chr", snp_id, ":SNP")
from_godmc_snp_name <- function(godmc_name) sub("^chr([^:]+:[0-9]+):.*$", "\\1", godmc_name)


# -----------------------------------------------------------------------------
# Allele alignment: GoDMC effect per OUR ALT allele.
#   ref, alt, alt_frequency : our alleles and ALT frequency
#   a1, a2, a1_frequency    : GoDMC effect / other allele and a1 frequency
# Returns +1 (a1 is our ALT), -1 (a1 is our REF) or NA (alleles don't match, or a
# palindromic SNP too close to MAF 0.5 to orient).
# -----------------------------------------------------------------------------
godmc_sign_to_alt <- function(ref, alt, alt_frequency, a1, a2, a1_frequency) {
  sign_to_alt <- fcase(
    a1 == alt & a2 == ref,                         1,
    a1 == ref & a2 == alt,                        -1,
    complement(a1) == alt & complement(a2) == ref,  1,
    complement(a1) == ref & complement(a2) == alt, -1,
    default = NA_real_)

  palindromic <- is_palindromic(alt, ref)
  minor_allele_frequency <- pmin(alt_frequency, 1 - alt_frequency)
  frequency_says_a1_is_alt <- (a1_frequency - 0.5) * (alt_frequency - 0.5) > 0
  sign_to_alt[palindromic] <- fifelse(frequency_says_a1_is_alt[palindromic], 1, -1)
  sign_to_alt[palindromic & minor_allele_frequency >= config$instruments$palindrome_maf_max] <- NA_real_
  sign_to_alt
}


# -----------------------------------------------------------------------------
# IVW of one CpG's instruments (Wald ratio when there is one), multiplicative random
# effects as in step 4.
# -----------------------------------------------------------------------------
ivw_estimate <- function(beta_exposure, beta_outcome, se_outcome) {
  weights <- beta_exposure^2 / se_outcome^2
  ratio_estimates <- beta_outcome / beta_exposure
  estimate <- sum(weights * ratio_estimates) / sum(weights)
  se_fixed_effect <- 1 / sqrt(sum(weights))
  n_instruments <- length(beta_exposure)
  if (n_instruments > 1) {
    cochran_q <- sum(weights * (ratio_estimates - estimate)^2)
    se_fixed_effect <- se_fixed_effect * max(1, sqrt(cochran_q / (n_instruments - 1)))
  }
  list(b = estimate, se = se_fixed_effect)
}


# -----------------------------------------------------------------------------
# Our instruments (step 3) and MR results (step 4)
# -----------------------------------------------------------------------------
instruments <- fread(out_path(config, "instruments", sprintf("%s__%s.tsv.gz", EXPOSURE_NAME, outcome_name)),
                     colClasses = list(character = c("cpg_id", "snp_id", "chr")))
our_mr <- fread(out_path(config, "mr", sprintf("%s__%s.tsv.gz", EXPOSURE_NAME, outcome_name)),
                colClasses = list(character = "cpg_chr"))
primary_hits_table <- fread(out_path(config, "tables", "primary_hits.tsv"),
                            select = c("cpg_id", "gene", "tier", "iv_group"))
logmsg("%s x %s: %s CpGs with %s instruments", EXPOSURE_NAME, outcome_name,
       format(uniqueN(instruments$cpg_id), big.mark = ","), format(nrow(instruments), big.mark = ","))


# -----------------------------------------------------------------------------
# 1. Fetch GoDMC beta_X for our (CpG, instrument) pairs, in batches of CpGs.
#    Primary hits go in the first batch, so they are available first.
# -----------------------------------------------------------------------------
hit_cpgs <- primary_hits_table$cpg_id
all_cpgs <- unique(instruments$cpg_id)
cpg_order <- c(intersect(hit_cpgs, all_cpgs), setdiff(all_cpgs, hit_cpgs))
batch_of_cpg <- ceiling(seq_along(cpg_order) / QUERY_BATCH_SIZE)

godmc_rows <- list()
for (batch_number in unique(batch_of_cpg)) {
  batch_cpgs <- cpg_order[batch_of_cpg == batch_number]
  batch_snps <- unique(to_godmc_snp_name(instruments[cpg_id %in% batch_cpgs, snp_id]))
  godmc_rows[[batch_number]] <- fetch_cpg_snp_batch(batch_number, batch_cpgs, batch_snps)
  if (batch_number %% 10 == 0) logmsg("  fetched %d of %d batches", batch_number, max(batch_of_cpg))
}
godmc_rows <- rbindlist(godmc_rows, fill = TRUE)
godmc_rows[, snp_id := from_godmc_snp_name(name)]
godmc_rows <- unique(godmc_rows[, .(cpg_id = cpg, snp_id, a1, a2, a1_frequency = freq_a1,
                                    godmc_beta_a1 = beta_a1, godmc_se = se, godmc_p = pval,
                                    godmc_n = samplesize, godmc_studies = num_studies, godmc_i2 = hetisq)],
                    by = c("cpg_id", "snp_id"))


# -----------------------------------------------------------------------------
# 2. Instrument replication: our beta_X vs GoDMC beta_X, per our ALT allele
# -----------------------------------------------------------------------------
instrument_comparison <- merge(
  instruments[, .(cpg_id, snp_id, ref, alt, eaf, our_beta_x = beta, our_se_x = se, our_F = F_stat,
                  beta_y, se_y)],
  godmc_rows, by = c("cpg_id", "snp_id"), all.x = TRUE)
instrument_comparison[, found_in_godmc := !is.na(godmc_beta_a1)]
instrument_comparison[found_in_godmc == TRUE,
                      sign_to_alt := godmc_sign_to_alt(ref, alt, eaf, a1, a2, a1_frequency)]
instrument_comparison[, `:=`(godmc_beta_x = sign_to_alt * godmc_beta_a1,
                             godmc_alleles_ok = !is.na(sign_to_alt))]
instrument_comparison[, same_direction_x := sign(godmc_beta_x) == sign(our_beta_x)]
instrument_comparison[, is_primary_hit := cpg_id %in% hit_cpgs]
fwrite(instrument_comparison, file.path(output_dir, sprintf("instruments__%s.tsv.gz", outcome_name)), sep = "\t")

usable <- instrument_comparison[godmc_alleles_ok == TRUE]
logmsg("instruments found in GoDMC: %s of %s (%.1f%%); allele-aligned: %s",
       format(sum(instrument_comparison$found_in_godmc), big.mark = ","),
       format(nrow(instrument_comparison), big.mark = ","),
       100 * mean(instrument_comparison$found_in_godmc), format(nrow(usable), big.mark = ","))
logmsg("  same beta_X direction as ours: %.1f%% (all), %.1f%% (primary hits); GoDMC p < 5e-8: %.1f%%",
       100 * mean(usable$same_direction_x), 100 * mean(usable[is_primary_hit == TRUE, same_direction_x]),
       100 * mean(usable$godmc_p < 5e-8))


# -----------------------------------------------------------------------------
# 3. Three-sample MR: our instruments, GoDMC beta_X, GWAS beta_Y
# -----------------------------------------------------------------------------
three_sample <- usable[, {
  estimate <- ivw_estimate(godmc_beta_x, beta_y, se_y)
  .(n_iv_godmc = .N, b_godmc_x = estimate$b, se_godmc_x = estimate$se,
    min_godmc_F = min((godmc_beta_x / godmc_se)^2))
}, by = cpg_id]
three_sample[, p_godmc_x := 2 * pnorm(-abs(b_godmc_x / se_godmc_x))]
three_sample[, fdr_godmc_x := p.adjust(p_godmc_x, method = "BH")]
three_sample <- merge(our_mr[, .(cpg_id, cpg_chr, cpg_pos, n_iv, b, se, p, fdr)], three_sample,
                      by = "cpg_id", all.x = TRUE)
three_sample[, `:=`(is_primary_hit = cpg_id %in% hit_cpgs,
                    same_direction_mr = sign(b_godmc_x) == sign(b))]
setorder(three_sample, p)
fwrite(three_sample, file.path(output_dir, sprintf("three_sample__%s.tsv.gz", outcome_name)), sep = "\t")

tested <- three_sample[!is.na(b_godmc_x)]
logmsg("three-sample MR: %s CpGs; FDR < %.2f: %d (ours: %d)", format(nrow(tested), big.mark = ","),
       config$fdr, sum(tested$fdr_godmc_x < config$fdr), sum(three_sample$fdr < config$fdr))
logmsg("  primary hits tested: %d; same direction: %d; p < 0.05: %d; FDR < %.2f: %d",
       sum(tested$is_primary_hit), sum(tested[is_primary_hit == TRUE, same_direction_mr]),
       sum(tested[is_primary_hit == TRUE, p_godmc_x < 0.05]), config$fdr,
       sum(tested[is_primary_hit == TRUE, fdr_godmc_x < config$fdr]))


# -----------------------------------------------------------------------------
# 4. External instrument for the primary hits: GoDMC's strongest cis SNP for the CpG
# -----------------------------------------------------------------------------
godmc_leads <- rbindlist(lapply(hit_cpgs, function(cpg) {
  cpg_rows <- fetch_all_for_cpg(cpg)
  if (!nrow(cpg_rows)) return(NULL)
  cis_snps <- cpg_rows[as.logical(cistrans) == TRUE & grepl(":SNP$", snp)]
  if (!nrow(cis_snps)) return(NULL)
  # p-values underflow to 0 for strong mQTLs, so rank by |z|
  lead <- cis_snps[which.max(abs(beta_a1 / se))]
  lead[, .(cpg_id = cpg, lead_snp_id = from_godmc_snp_name(snp), lead_rsid = rsid,
           lead_a1 = a1, lead_a2 = a2, lead_a1_frequency = freq_a1,
           lead_beta_a1 = beta_a1, lead_se = se, lead_z = beta_a1 / se, n_cis_rows = nrow(cis_snps))]
}))

# GWAS effect of each GoDMC lead SNP, harmonised to the lead's a1 allele (step 2's function)
lead_snps <- unique(godmc_leads[, .(snp_id = lead_snp_id,
                                    chr = sub(":.*", "", lead_snp_id),
                                    pos = as.integer(sub(".*:", "", lead_snp_id)),
                                    ref = lead_a2, alt = lead_a1, eaf = lead_a1_frequency)], by = "snp_id")
gwas <- read_gwas(outcome$file)
gwas_at_leads <- gwas[unique(lead_snps[, .(chr, pos)]), on = c("chr", "pos"), nomatch = NULL]
rm(gwas)
gc(verbose = FALSE)
lead_gwas <- harmonise_gwas(lead_snps, gwas_at_leads, config$instruments)[is.na(drop), .(snp_id, beta_y, se_y)]

godmc_leads <- merge(godmc_leads, lead_gwas, by.x = "lead_snp_id", by.y = "snp_id", all.x = TRUE)
godmc_leads[, `:=`(b_godmc_lead = beta_y / lead_beta_a1,
                   se_godmc_lead = se_y / abs(lead_beta_a1))]
godmc_leads[, p_godmc_lead := 2 * pnorm(-abs(b_godmc_lead / se_godmc_lead))]

# Is GoDMC's lead one of our instruments for that CpG?
godmc_leads[, lead_is_our_instrument := mapply(function(cpg, snp) snp %in% instruments[cpg_id == cpg, snp_id],
                                               cpg_id, lead_snp_id)]

# LD (r2, 1000G EUR) between GoDMC's lead and our instrument(s) for the CpG. A lead in high
# LD with our instrument makes analysis 4 close to a repeat of ours (same signal, different
# tag); a lead in low LD is a genuinely different instrument.
reference_panel <- fread(config$clump$panel)
eur_keep_file <- tempfile()
writeLines(c("#IID", reference_panel[super_pop == config$clump$super_pop, sample]), eur_keep_file)

# 1000G EUR dosages for a set of "chr:pos" SNPs on one chromosome (rows = SNPs). For r2 the
# counted allele doesn't matter, so variants are matched on position (biallelic records,
# first record per position).
eur_dosages_at_positions <- function(chromosome, snp_ids) {
  reference_prefix <- sub("\\{chrom\\}", chromosome, config$clump$ref_prefix)
  reference_variants <- fread(cmd = sprintf("grep -v '^##' %s.pvar | cut -f1-5", reference_prefix),
                              colClasses = list(character = c("#CHROM", "ID")))
  setnames(reference_variants, c("chr", "pos", "kid", "kref", "kalt"))
  wanted <- data.table(snp_id = snp_ids, pos = as.integer(sub(".*:", "", snp_ids)))
  matched <- merge(wanted, reference_variants[!grepl(",", kalt)], by = "pos")[!duplicated(snp_id)]
  if (!nrow(matched)) return(NULL)

  variant_id_file <- tempfile()
  writeLines(matched$kid, variant_id_file)
  plink_output_prefix <- tempfile()
  stopifnot(system(sprintf(
    "%s --pfile %s --keep %s --extract %s --export Av --out %s --threads 4 --memory 8000 > /dev/null 2>&1",
    config$clump$plink2, reference_prefix, eur_keep_file, variant_id_file, plink_output_prefix)) == 0)
  traw <- fread(paste0(plink_output_prefix, ".traw"))
  dosage <- as.matrix(traw[, -(1:6)])
  rownames(dosage) <- matched$snp_id[match(traw$SNP, matched$kid)]
  dosage
}

hit_instruments <- instruments[cpg_id %in% hit_cpgs, .(cpg_id, chr, snp_id)]
ld_pairs <- merge(hit_instruments, godmc_leads[, .(cpg_id, lead_snp_id)], by = "cpg_id")
ld_pairs[, r2_lead_vs_instrument := NA_real_]
for (chromosome in unique(ld_pairs$chr)) {
  chromosome_pairs <- ld_pairs[chr == chromosome]
  dosage <- eur_dosages_at_positions(chromosome, unique(c(chromosome_pairs$snp_id, chromosome_pairs$lead_snp_id)))
  if (is.null(dosage)) next
  for (row in which(ld_pairs$chr == chromosome)) {
    snp_a <- ld_pairs$snp_id[row]
    snp_b <- ld_pairs$lead_snp_id[row]
    if (snp_a == snp_b) {
      ld_pairs$r2_lead_vs_instrument[row] <- 1
    } else if (all(c(snp_a, snp_b) %in% rownames(dosage))) {
      ld_pairs$r2_lead_vs_instrument[row] <- suppressWarnings(cor(dosage[snp_a, ], dosage[snp_b, ]))^2
    }
  }
}
# with two instruments, report the higher r2
godmc_leads <- merge(godmc_leads,
                     ld_pairs[, .(r2_lead_vs_instrument = suppressWarnings(max(r2_lead_vs_instrument, na.rm = TRUE))), by = cpg_id],
                     by = "cpg_id", all.x = TRUE)
godmc_leads[!is.finite(r2_lead_vs_instrument), r2_lead_vs_instrument := NA_real_]


# -----------------------------------------------------------------------------
# Primary-hit summary table
# -----------------------------------------------------------------------------
hit_summary <- merge(primary_hits_table, three_sample[is_primary_hit == TRUE], by = "cpg_id", all.x = TRUE)
hit_instrument_replication <- instrument_comparison[is_primary_hit == TRUE, .(
  iv_found_in_godmc = all(found_in_godmc),
  iv_same_direction_x = all(same_direction_x, na.rm = FALSE),
  iv_godmc_min_p = if (any(found_in_godmc)) min(godmc_p, na.rm = TRUE) else NA_real_), by = cpg_id]
hit_summary <- merge(hit_summary, hit_instrument_replication, by = "cpg_id", all.x = TRUE)
hit_summary <- merge(hit_summary,
                     godmc_leads[, .(cpg_id, lead_snp_id, lead_rsid, lead_z, lead_is_our_instrument,
                                     r2_lead_vs_instrument, b_godmc_lead, se_godmc_lead, p_godmc_lead)],
                     by = "cpg_id", all.x = TRUE)
hit_summary[, same_direction_lead := sign(b_godmc_lead) == sign(b)]
setorder(hit_summary, tier, p)
fwrite(hit_summary, file.path(output_dir, sprintf("hits__%s.tsv", outcome_name)), sep = "\t")

logmsg("primary hits with a GoDMC lead: %d; lead is our instrument: %d; same MR direction: %d; p < 0.05: %d",
       sum(!is.na(hit_summary$b_godmc_lead)), sum(hit_summary$lead_is_our_instrument, na.rm = TRUE),
       sum(hit_summary$same_direction_lead, na.rm = TRUE), sum(hit_summary$p_godmc_lead < 0.05, na.rm = TRUE))
logmsg("wrote %s", output_dir)
