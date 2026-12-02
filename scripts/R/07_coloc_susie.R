#!/usr/bin/env Rscript
# =============================================================================
# Phase 1, step 7: coloc-SuSiE for the primary MR hits
# =============================================================================
#
# Why this step exists
# --------------------
# coloc.abf (step 6) assumes at most one causal variant per trait in a region. At
# multi-signal PD loci (SNCA, TMEM175/GAK, 16p11.2, MAPT, ...) it therefore compares the
# mQTL with the *strongest* GWAS signal, and returns H3 even when the methylation signal
# matches a secondary GWAS signal. coloc-SuSiE first splits each trait's signal into
# separate credible sets (SuSiE fine-mapping), then runs coloc on every pair of credible
# sets, one from each trait.
#
# LD set-up (decided 2026-11-15)
# ------------------------------
# SuSiE needs the LD (SNP correlation) matrix that goes with each set of statistics.
#   mQTL : PEG1 controls regional statistics (step 5), with IN-SAMPLE LD from the same 231
#          people: the correlation of covariate-residualised ALT dosages, i.e. the LD the
#          regression actually saw. A single cohort is used rather than the controls meta,
#          so that the statistics and the LD come from the same sample.
#   GWAS : PD GWAS z-scores with 1000 Genomes phase 3 EUR LD (n = 503), sign-aligned to ALT.
#   SNPs : PEG1-controls regional SNPs, also harmonised with the GWAS, also in the EUR panel
#          (biallelic, global MAF >= 5%, polymorphic in EUR).
#
# SuSiE: coloc::runsusie (L = 10 effects at most), then coloc.susie (p1 = p2 = 1e-4,
# p12 = 5e-6). A trait with no 95% credible set can't be tested by coloc.susie; then only
# the coloc.abf result applies.
# LD mismatch between 1000G and the Nalls meta-analysis can create spurious GWAS credible
# sets, so the z-vs-LD consistency check (estimate_s_rss "lambda"; near 0 is good) is
# reported per region.
#
# Targets: CpGs with FDR < config$fdr in results/phase1/mr/meta_controls__nalls2019.tsv.gz.
# Output:  results/phase1/coloc_susie/meta_controls__{outcome}.tsv.gz
#              one row per CpG: the best credible-set pair
#          results/phase1/coloc_susie/meta_controls__{outcome}_pairs.tsv.gz
#              every credible-set pair
#          Both include the pair's credible-set size, span and purity and the PIP overlap S
#          (see credible_set_pair_diagnostics below).
#          With a second argument (another outcome), the CpGs tested are that outcome's MR
#          hits, and the output is meta_controls__{outcome}_on_{hits_from}*.tsv.gz, e.g. the
#          no-proxy GWAS run on the primary hit set.
# Usage:   Rscript scripts/R/07_coloc_susie.R [outcome] [hits_from]   (default nalls2019)
# Testing: SUSIE_ONLY=cg1,cg2 restricts the run to those CpGs (it still writes the outputs).
# =============================================================================

source("scripts/R/phase1_lib.R")
suppressPackageStartupMessages({
  library(coloc)
  library(susieR)
})
config <- load_config()

command_line_arguments <- commandArgs(trailingOnly = TRUE)
outcome_name <- if (length(command_line_arguments)) command_line_arguments[1] else "nalls2019"
hits_from_outcome <- if (length(command_line_arguments) >= 2) command_line_arguments[2] else outcome_name
output_tag <- if (hits_from_outcome == outcome_name) outcome_name else sprintf("%s_on_%s", outcome_name, hits_from_outcome)
outcome <- config$outcomes[[outcome_name]]

LD_COHORT <- "peg1_controls"      # the cohort that supplies the mQTL statistics and their LD
ld_cohort <- config$cohorts[[LD_COHORT]]
pipeline <- ld_cohort$pipeline

SUSIE_MAX_EFFECTS <- 10
PRIOR_P1 <- 1e-4
PRIOR_P2 <- 1e-4
PRIOR_P12 <- 5e-6
set.seed(20261115)


# -----------------------------------------------------------------------------
# Hit CpGs and their regional mQTL statistics
# -----------------------------------------------------------------------------
mr_hits <- fread(out_path(config, "mr", sprintf("meta_controls__%s.tsv.gz", hits_from_outcome)),
                 colClasses = list(character = "cpg_chr"))[fdr < config$fdr]
regional <- fread(out_path(config, "regional_mqtl", paste0(LD_COHORT, ".tsv.gz")),
                  colClasses = list(character = c("cpg_id", "snp_id")))[cpg_id %in% mr_hits$cpg_id]
logmsg("%s: %d hit CpGs; %d with PEG1-controls regional stats", outcome_name, nrow(mr_hits), uniqueN(regional$cpg_id))


# -----------------------------------------------------------------------------
# Alleles (from export_allele.txt IDs "chr:pos:REF:ALT"), and the GWAS harmonised to ALT
# -----------------------------------------------------------------------------
exported <- fread(pdqtl_path(config, pipeline, "positions/export_allele.txt"),
                  header = FALSE, col.names = c("id", "counted"))
exported[, snp_id := sub(":[ACGT]+:[ACGT]+$", "", id)]
exported <- exported[snp_id %in% regional$snp_id]
exported[, c("chr", "pos", "ref", "alt") := tstrsplit(id, ":", fixed = TRUE)]
exported[, pos := as.integer(pos)]
regional <- merge(regional, exported[, .(snp_id, chr, pos, ref, alt)], by = "snp_id")

regional_snps <- unique(regional[, .(snp_id, chr, pos, ref, alt, eaf)], by = "snp_id")
gwas <- read_gwas(outcome$file)
gwas_at_positions <- gwas[unique(regional_snps[, .(chr, pos)]), on = c("chr", "pos"), nomatch = NULL]
harmonised <- harmonise_gwas(regional_snps, gwas_at_positions, config$instruments)[is.na(drop)]
rm(gwas)
gc(verbose = FALSE)
regional <- merge(regional, harmonised[, .(snp_id, beta_y, se_y)], by = "snp_id")


# -----------------------------------------------------------------------------
# PEG1 controls: covariate-residualised dosages, for the in-sample mQTL LD.
# Individual-level data: held in memory only, never written or printed.
# -----------------------------------------------------------------------------
dataset_dir <- pdqtl_path(config, pipeline, "datasets", LD_COHORT)
genotype_file <- pdqtl_path(config, pipeline, "genotypes", paste0(LD_COHORT, ".geno.tsv.gz"))

read_header <- function(table_file, separator) {
  connection <- gzcon(file(table_file, "rb"))
  on.exit(close(connection))
  trimws(strsplit(readLines(connection, n = 1), separator)[[1]])
}

# People with methylation, covariates and genotypes, as in the mQTL analysis (step 5).
covariates <- read.csv(file.path(dataset_dir, "covariates.csv"), row.names = 1, check.names = FALSE)
colnames(covariates) <- sub("^X", "", trimws(colnames(covariates)))
id_map <- read.csv(file.path(dataset_dir, "id_map.csv"), colClasses = "character")
methylation_ids <- read_header(file.path(dataset_dir, "methylation.csv.gz"), ",")[-1]
genotype_ids <- read_header(genotype_file, "\t")[-1]
aligned <- id_map[id_map[[1]] %in% methylation_ids & id_map[[1]] %in% colnames(covariates) &
                  id_map[[2]] %in% genotype_ids, ]
stopifnot(nrow(aligned) == ld_cohort$n_samples)

# orthonormal basis of [intercept + covariates], for residualising
covariate_design <- cbind(1, t(as.matrix(covariates[, aligned[[1]], drop = FALSE])))
storage.mode(covariate_design) <- "double"
covariate_basis <- qr.Q(qr(covariate_design))

# dosages of the regional SNPs only (rows filtered by awk before R reads them)
snp_key_file <- tempfile()
writeLines(unique(regional$snp_id), snp_key_file)
genotype_rows <- fread(cmd = sprintf("zcat %s | awk -F'\\t' 'NR==FNR{k[$1]=1; next} FNR==1 || ($1 in k)' %s -",
                                     shQuote(genotype_file), snp_key_file),
                       header = TRUE, sep = "\t", colClasses = list(character = 1))
setnames(genotype_rows, read_header(genotype_file, "\t"))
stopifnot(!anyDuplicated(genotype_rows[[1]]))
peg_dosage_residual <- as.matrix(genotype_rows[, aligned[[2]], with = FALSE])
rownames(peg_dosage_residual) <- genotype_rows[[1]]
rm(genotype_rows)
peg_dosage_residual <- t(peg_dosage_residual)                          # samples x SNPs
peg_dosage_residual <- peg_dosage_residual - covariate_basis %*% crossprod(covariate_basis, peg_dosage_residual)
logmsg("PEG1 controls: %d samples, %s SNPs loaded", nrow(peg_dosage_residual),
       format(ncol(peg_dosage_residual), big.mark = ","))


# -----------------------------------------------------------------------------
# 1000G EUR dosages (for the GWAS LD), recoded to count the ALT allele.
# -----------------------------------------------------------------------------
reference_panel <- fread(config$clump$panel)
eur_keep_file <- tempfile()
writeLines(c("#IID", reference_panel[super_pop == config$clump$super_pop, sample]), eur_keep_file)

eur_dosage_by_chromosome <- list()
for (chromosome in unique(regional$chr)) {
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
  row_snp_ids <- matched$snp_id[match(traw$SNP, matched$kid)]
  row_alt_alleles <- matched$alt[match(traw$SNP, matched$kid)]
  # plink counts its own allele; recode rows where that isn't our ALT
  counts_other_allele <- traw$COUNTED != row_alt_alleles
  dosage[counts_other_allele, ] <- 2 - dosage[counts_other_allele, ]
  rownames(dosage) <- row_snp_ids
  eur_dosage_by_chromosome[[chromosome]] <- dosage
}
logmsg("1000G EUR dosages loaded for %s SNPs",
       format(sum(vapply(eur_dosage_by_chromosome, nrow, 0L)), big.mark = ","))


# -----------------------------------------------------------------------------
# Credible-set diagnostics for one coloc.susie pair.
# The pair is identified by SuSiE effect indices (idx1, idx2 in coloc.susie's summary).
#
# S = sum_j alpha_mqtl[l1, j] * alpha_gwas[l2, j] is the probability that the two signals
# sit on the same SNP. The pair's H4 / (H3 + H4) is roughly 500 S / (1 + 500 S), where
# 500 = p12 / (p1 p2). So a high H4 can come from a small overlap of two diffuse credible
# sets, which is what the size, span and purity columns help spot.
# -----------------------------------------------------------------------------
credible_set_diagnostics <- function(susie_fit, effect_index) {
  set_number <- match(effect_index, susie_fit$sets$cs_index)
  snp_ids <- names(susie_fit$pip)[susie_fit$sets$cs[[set_number]]]
  positions <- as.integer(sub(".*:", "", snp_ids))
  list(snps    = snp_ids,
       size    = length(snp_ids),
       span_kb = (max(positions) - min(positions)) / 1e3,
       purity  = susie_fit$sets$purity[set_number, "min.abs.corr"])
}

credible_set_pair_diagnostics <- function(susie_mqtl, susie_gwas, effect_mqtl, effect_gwas) {
  mqtl_set <- credible_set_diagnostics(susie_mqtl, effect_mqtl)
  gwas_set <- credible_set_diagnostics(susie_gwas, effect_gwas)
  common_snps <- intersect(colnames(susie_mqtl$alpha), colnames(susie_gwas$alpha))
  data.table(
    cs_mqtl_size    = mqtl_set$size,
    cs_mqtl_span_kb = mqtl_set$span_kb,
    cs_mqtl_purity  = mqtl_set$purity,
    cs_gwas_size    = gwas_set$size,
    cs_gwas_span_kb = gwas_set$span_kb,
    cs_gwas_purity  = gwas_set$purity,
    cs_overlap_snps = length(intersect(mqtl_set$snps, gwas_set$snps)),
    pip_overlap_S   = sum(susie_mqtl$alpha[effect_mqtl, common_snps] * susie_gwas$alpha[effect_gwas, common_snps]))
}

# Correlation matrix of the columns of a matrix; monomorphic columns get correlation 0.
ld_matrix <- function(samples_by_snps) {
  correlation <- suppressWarnings(cor(samples_by_snps))
  correlation[is.na(correlation)] <- 0
  dimnames(correlation) <- list(colnames(samples_by_snps), colnames(samples_by_snps))
  correlation
}

# SNPs that vary in PEG1 controls after residualising (others have no in-sample LD).
peg_polymorphic_snps <- colnames(peg_dosage_residual)[apply(peg_dosage_residual, 2, sd) > 1e-8]


# -----------------------------------------------------------------------------
# Main: one CpG at a time
# -----------------------------------------------------------------------------
best_pair_rows <- list()
all_pairs <- list()

cpgs_to_test <- unique(regional$cpg_id)
only_these_cpgs <- Sys.getenv("SUSIE_ONLY")
if (nzchar(only_these_cpgs)) cpgs_to_test <- intersect(cpgs_to_test, strsplit(only_these_cpgs, ",")[[1]])

for (cpg in cpgs_to_test) {
  region <- regional[cpg_id == cpg]
  eur_dosage <- eur_dosage_by_chromosome[[region$chr[1]]]

  # SNPs usable for both LD matrices: polymorphic in EUR and in PEG1 controls
  eur_sd <- apply(eur_dosage[intersect(region$snp_id, rownames(eur_dosage)), , drop = FALSE], 1, sd)
  usable_snps <- intersect(intersect(region$snp_id, names(eur_sd)[eur_sd > 0]), peg_polymorphic_snps)
  region <- region[snp_id %in% usable_snps]
  setorder(region, pos)

  ld_mqtl <- ld_matrix(peg_dosage_residual[, region$snp_id, drop = FALSE])
  ld_gwas <- ld_matrix(t(eur_dosage[region$snp_id, , drop = FALSE]))
  minor_allele_frequency <- pmin(region$eaf, 1 - region$eaf)

  mqtl_dataset <- list(
    beta = setNames(region$beta, region$snp_id), varbeta = setNames(region$se^2, region$snp_id),
    snp = region$snp_id, type = "quant", N = ld_cohort$n_samples,
    MAF = setNames(minor_allele_frequency, region$snp_id), LD = ld_mqtl)
  gwas_dataset <- list(
    beta = setNames(region$beta_y, region$snp_id), varbeta = setNames(region$se_y^2, region$snp_id),
    snp = region$snp_id, type = "cc", s = outcome$n_cases / (outcome$n_cases + outcome$n_controls),
    N = outcome$n_cases + outcome$n_controls,
    MAF = setNames(minor_allele_frequency, region$snp_id), LD = ld_gwas)

  # z-vs-LD consistency (lambda near 0 = statistics and LD agree)
  z_mqtl <- region$beta / region$se
  z_gwas <- region$beta_y / region$se_y
  lambda_mqtl <- tryCatch(estimate_s_rss(z_mqtl, ld_mqtl, n = ld_cohort$n_samples), error = function(e) NA_real_)
  lambda_gwas <- tryCatch(estimate_s_rss(z_gwas, ld_gwas, n = gwas_dataset$N), error = function(e) NA_real_)

  # SuSiE fine-mapping of each trait; a failed fit counts as "not run"
  susie_mqtl <- tryCatch(suppressWarnings(suppressMessages(
    runsusie(mqtl_dataset, L = SUSIE_MAX_EFFECTS, repeat_until_convergence = FALSE))), error = function(e) NULL)
  susie_gwas <- tryCatch(suppressWarnings(suppressMessages(
    runsusie(gwas_dataset, L = SUSIE_MAX_EFFECTS, repeat_until_convergence = FALSE))), error = function(e) NULL)
  n_credible_sets_mqtl <- if (is.null(susie_mqtl)) NA_integer_ else length(susie_mqtl$sets$cs)
  n_credible_sets_gwas <- if (is.null(susie_gwas)) NA_integer_ else length(susie_gwas$sets$cs)

  # one result row per CpG; filled in below if both traits have a credible set
  best_pair <- data.table(
    cpg_id = cpg, nsnps = nrow(region), cs_mqtl = n_credible_sets_mqtl, cs_gwas = n_credible_sets_gwas,
    s_lambda_mqtl = lambda_mqtl, s_lambda_gwas = lambda_gwas,
    best_H4 = NA_real_, best_H3 = NA_real_, hit_mqtl = NA_character_, hit_gwas = NA_character_,
    cs_mqtl_size = NA_integer_, cs_mqtl_span_kb = NA_real_, cs_mqtl_purity = NA_real_,
    cs_gwas_size = NA_integer_, cs_gwas_span_kb = NA_real_, cs_gwas_purity = NA_real_,
    cs_overlap_snps = NA_integer_, pip_overlap_S = NA_real_)

  if (isTRUE(n_credible_sets_mqtl > 0) && isTRUE(n_credible_sets_gwas > 0)) {
    coloc_result <- suppressWarnings(suppressMessages(
      coloc.susie(susie_mqtl, susie_gwas, p1 = PRIOR_P1, p2 = PRIOR_P2, p12 = PRIOR_P12)))
    pair_summary <- as.data.table(coloc_result$summary)
    if (nrow(pair_summary)) {
      pair_summary[, cpg_id := cpg]
      pair_diagnostics <- rbindlist(lapply(seq_len(nrow(pair_summary)), function(i)
        credible_set_pair_diagnostics(susie_mqtl, susie_gwas, pair_summary$idx1[i], pair_summary$idx2[i])))
      pair_summary <- cbind(pair_summary, pair_diagnostics)
      all_pairs[[cpg]] <- pair_summary

      # the credible-set pair with the highest H4
      strongest <- pair_summary[which.max(PP.H4.abf)]
      best_pair[, `:=`(best_H4 = strongest$PP.H4.abf, best_H3 = strongest$PP.H3.abf,
                       hit_mqtl = strongest$hit1, hit_gwas = strongest$hit2)]
      diagnostic_columns <- names(credible_set_pair_diagnostics(susie_mqtl, susie_gwas, strongest$idx1, strongest$idx2))
      best_pair[, (diagnostic_columns) := strongest[, diagnostic_columns, with = FALSE]]
    }
  }

  best_pair_rows[[cpg]] <- best_pair
  logmsg("  %s: %d SNPs, CS mQTL %s, CS GWAS %s, best H4 %s", cpg, nrow(region),
         n_credible_sets_mqtl, n_credible_sets_gwas,
         ifelse(is.na(best_pair$best_H4), "NA", sprintf("%.2f", best_pair$best_H4)))
}


# -----------------------------------------------------------------------------
# Combine with the MR hits and the coloc.abf calls, classify, write.
# -----------------------------------------------------------------------------
susie_results <- rbindlist(best_pair_rows)
# coloc.abf results exist only for CpGs that are MR hits for this outcome
abf_file <- out_path(config, "coloc", sprintf("meta_controls__%s.tsv.gz", outcome_name))
abf_results <- fread(abf_file)[, .(cpg_id, abf_H3 = PP.H3, abf_H4 = PP.H4, abf_call = coloc)]
susie_results <- merge(mr_hits[, .(cpg_id, cpg_chr, cpg_pos, b, p, fdr, flag_region)], susie_results,
                       by = "cpg_id", all.x = TRUE)
susie_results <- merge(susie_results, abf_results, by = "cpg_id", all.x = TRUE)

susie_results[, susie_call := fcase(
  is.na(cs_mqtl) | is.na(cs_gwas), "not_run",
  cs_mqtl == 0 | cs_gwas == 0,     "no_credible_set",
  best_H4 >= 0.8,                  "strong_H4",
  best_H4 >= 0.5,                  "moderate_H4",
  best_H3 >= 0.5,                  "distinct_H3",
  default = "inconclusive")]
setorder(susie_results, p)
fwrite(susie_results, out_path(config, "coloc_susie", sprintf("meta_controls__%s.tsv.gz", output_tag)), sep = "\t")
if (length(all_pairs)) {
  fwrite(rbindlist(all_pairs, fill = TRUE),
         out_path(config, "coloc_susie", sprintf("meta_controls__%s_pairs.tsv.gz", output_tag)), sep = "\t")
}

# cross-tabulate the two coloc calls
print(susie_results[, .N, by = .(abf_call, susie_call)][order(abf_call, susie_call)])
