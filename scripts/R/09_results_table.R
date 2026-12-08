#!/usr/bin/env Rscript
# =============================================================================
# Phase 1, step 9: consolidated results table for the primary MR hits
# =============================================================================
#
# One row per primary-hit CpG (exposure meta_controls x outcome nalls2019, FDR < config$fdr)
# with, side by side:
#   * the primary MR estimate and its lead instrument;
#   * sensitivity MR: no-proxy GWAS, cases meta, single-cohort mQTLs;
#   * crossed replication with the in-house GWAS: PEG1-controls mQTL x PPMI GWAS (with and
#     without the genetic-cohort cases) and PPMI-controls mQTL x PEG GWAS;
#   * coloc.abf (step 6) and coloc-SuSiE (step 7), MAPT H1/H2 (step 10), shared
#     instruments (step 11), probe-body SNPs (step 12);
#   * an evidence tier (A/B/C), with which coloc result set it and whether it is fragile;
#   * the metadata CLAUDE.md requires on every result table: sample, cohort, methylation
#     timepoint, covariates, instrument strength, and the IV assumptions relied on.
#
# Summary-level only.
# Output:  results/phase1/tables/primary_hits.tsv        one row per CpG
#          results/phase1/tables/loci.tsv                CpGs grouped into loci (1 Mb)
#          results/phase1/tables/instrument_groups.tsv   one row per shared-instrument group
# Usage:   Rscript scripts/R/09_results_table.R
# =============================================================================

source("scripts/R/phase1_lib.R")
config <- load_config()

# Read an output table of an earlier step, or NULL if that step hasn't been run.
read_step_output <- function(...) {
  table_file <- out_path(config, ...)
  if (!file.exists(table_file)) return(NULL)
  suppressWarnings(fread(table_file, colClasses = list(character = "cpg_chr")))
}

LOCUS_GAP_BP <- 1e6            # CpGs more than 1 Mb apart start a new locus


# -----------------------------------------------------------------------------
# Primary MR hits and their lead instrument
# -----------------------------------------------------------------------------
primary_hits <- read_step_output("mr", "meta_controls__nalls2019.tsv.gz")[fdr < config$fdr]
primary_instruments <- fread(out_path(config, "instruments", "meta_controls__nalls2019.tsv.gz"),
                             colClasses = list(character = c("snp_id", "chr", "cpg_chr")))[cpg_id %in% primary_hits$cpg_id]
lead_instrument <- primary_instruments[order(-neglog10p)][!duplicated(cpg_id),
  .(cpg_id, iv_snp = snp_id, iv_ref = ref, iv_alt = alt, iv_eaf = round(eaf, 3),
    iv_bx = beta, iv_F = round(F_stat, 1), iv_dist_bp = dist_bp)]

results <- merge(primary_hits[, .(cpg_id, cpg_chr, cpg_pos, method, n_iv, b, se, p, fdr,
                                  methylation_sd, or_per_sd, or_per_sd_lo, or_per_sd_hi,
                                  or_per_0.1, or_per_0.1_lo, or_per_0.1_hi, steiger_dir_ok, flag_region)],
                 lead_instrument, by = "cpg_id")


# -----------------------------------------------------------------------------
# Sensitivity and replication MR: add b_<tag> and p_<tag> from another analysis.
# -----------------------------------------------------------------------------
add_mr_columns <- function(results, combo, tag) {
  other_mr <- read_step_output("mr", paste0(combo, ".tsv.gz"))
  if (is.null(other_mr)) return(results)
  other_mr <- other_mr[, .(cpg_id, b, p)]
  setnames(other_mr, c("b", "p"), paste0(c("b_", "p_"), tag))
  merge(results, other_mr, by = "cpg_id", all.x = TRUE)
}
results <- add_mr_columns(results, "meta_controls__nalls2019_noproxy", "noproxy")
results <- add_mr_columns(results, "meta_cases__nalls2019", "casesmeta")
results <- add_mr_columns(results, "peg1_controls__nalls2019", "peg1ctrl")
results <- add_mr_columns(results, "ppmi_controls__nalls2019", "ppmictrl")
# crossed replication (tags starting with x_ are counted below)
results <- add_mr_columns(results, "peg1_controls__ppmi_gwas", "x_pegmqtl_ppmigwas")
results <- add_mr_columns(results, "peg1_controls__ppmi_nogen_gwas", "x_pegmqtl_ppminogen")
results <- add_mr_columns(results, "ppmi_controls__peg_gwas", "x_ppmimqtl_peggwas")


# -----------------------------------------------------------------------------
# Colocalisation: coloc.abf (step 6) and coloc-SuSiE (step 7)
# -----------------------------------------------------------------------------
coloc_abf <- read_step_output("coloc", "meta_controls__nalls2019.tsv.gz")[,
  .(cpg_id, abf_H3 = round(PP.H3, 3), abf_H4 = round(PP.H4, 3), abf_call = coloc)]

coloc_susie <- read_step_output("coloc_susie", "meta_controls__nalls2019.tsv.gz")[,
  .(cpg_id,
    susie_cs_mqtl = cs_mqtl, susie_cs_gwas = cs_gwas,
    susie_H4 = round(best_H4, 3), susie_H3 = round(best_H3, 3), susie_call,
    # diagnostics of the best credible-set pair (step 7)
    susie_cs_mqtl_size     = cs_mqtl_size,
    susie_cs_mqtl_span_kb  = round(cs_mqtl_span_kb, 1),
    susie_cs_mqtl_purity   = round(cs_mqtl_purity, 2),
    susie_cs_gwas_size     = cs_gwas_size,
    susie_cs_gwas_span_kb  = round(cs_gwas_span_kb, 1),
    susie_cs_gwas_purity   = round(cs_gwas_purity, 2),
    susie_cs_overlap_snps  = cs_overlap_snps,
    susie_pip_overlap_S    = round(pip_overlap_S, 4))]

results <- merge(merge(results, coloc_abf, by = "cpg_id", all.x = TRUE), coloc_susie, by = "cpg_id", all.x = TRUE)

# Sensitivity only (does not change the tier): coloc-SuSiE with the no-proxy GWAS, same hits.
coloc_susie_noproxy <- read_step_output("coloc_susie", "meta_controls__nalls2019_noproxy_on_nalls2019.tsv.gz")
if (!is.null(coloc_susie_noproxy)) {
  results <- merge(results,
                   coloc_susie_noproxy[, .(cpg_id, susie_noproxy_cs_gwas = cs_gwas, susie_noproxy_H4 = round(best_H4, 3),
                                           susie_noproxy_H3 = round(best_H3, 3), susie_noproxy_call = susie_call)],
                   by = "cpg_id", all.x = TRUE)
}


# -----------------------------------------------------------------------------
# Steps 10-12
# -----------------------------------------------------------------------------
# MAPT H1/H2 (step 10): how strongly the instrument tags H2, and the H2-conditional MR/coloc.
mapt <- read_step_output("mapt", "cpgs.tsv")
if (!is.null(mapt)) {
  results <- merge(results,
                   mapt[, .(cpg_id, mapt_class, mapt_r2_h2 = round(r2_h2, 3), mapt_cond_mqtl_p = cond_lead_p,
                            mapt_cond_mr_p = cond_mr_p, mapt_cond_gwas_p = cond_gwas_p,
                            mapt_cond_abf_H4 = round(cond_abf_H4, 3))],
                   by = "cpg_id", all.x = TRUE)
}

# Shared instruments (step 11): CpGs in one group are one nomination, not separate ones.
shared_instruments <- read_step_output("shared_iv", "cpgs.tsv")
if (!is.null(shared_instruments)) {
  results <- merge(results,
                   shared_instruments[, .(cpg_id, iv_group = group_id, iv_group_size = group_size,
                                          iv_group_rank = rank_in_group, gene, gene_feature, island)],
                   by = "cpg_id", all.x = TRUE)
}

# Probe-body SNPs (step 12): reported next to the tier, does not change it.
probe_snps <- read_step_output("probe_snps", "cpgs.tsv")
if (!is.null(probe_snps)) {
  results <- merge(results,
                   probe_snps[, .(cpg_id, probe_type, n_probe_snps, probe_snps,
                                  probe_snp_max_r2_iv = round(probe_snp_max_r2_iv, 3),
                                  probe_snp_is_regional_lead, probe_snp_ld)],
                   by = "cpg_id", all.x = TRUE)
}


# -----------------------------------------------------------------------------
# Crossed replication: for each crossed analysis, same direction as the primary estimate,
# and same direction with p < 0.05.
# -----------------------------------------------------------------------------
crossed_estimate_columns <- grep("^b_x_", names(results), value = TRUE)
results[, crossed_same_dir := rowSums(sapply(crossed_estimate_columns, function(column)
  sign(get(column)) == sign(b)), na.rm = TRUE)]
results[, crossed_tested := rowSums(!is.na(.SD)), .SDcols = crossed_estimate_columns]
results[, crossed_nominal := rowSums(sapply(crossed_estimate_columns, function(column)
  sign(get(column)) == sign(b) & get(sub("^b_", "p_", column)) < 0.05), na.rm = TRUE)]


# -----------------------------------------------------------------------------
# Evidence tier. Colocalisation is the check on the exclusion restriction and on LD
# confounding (two distinct causal variants in LD).
#   A: shared variant supported by coloc-SuSiE (H4 >= 0.8), or by coloc.abf (H4 >= 0.8)
#      where SuSiE could not run; and no SuSiE H3 >= 0.5
#   B: moderate shared-variant support (H4 0.5-0.8 by either method, no SuSiE H3 >= 0.5)
#   C: everything else, including distinct signals (H3 >= 0.5 by SuSiE, or by coloc.abf
#      where SuSiE had no credible set)
# -----------------------------------------------------------------------------
susie_unavailable <- c("no_credible_set", "not_run")
results[, tier := fcase(
  susie_call == "strong_H4",                                      "A",
  susie_call %in% susie_unavailable & abf_call == "strong_H4",    "A",
  susie_call == "moderate_H4",                                    "B",
  susie_call %in% susie_unavailable & abf_call == "moderate_H4",  "B",
  default = "C")]

# MAPT: no CpG-attributable estimate unless an H2-conditional signal colocalises.
if ("mapt_class" %in% names(results)) {
  results[!is.na(mapt_class) & (is.na(mapt_cond_abf_H4) | mapt_cond_abf_H4 < 0.8), tier := "C"]
}

# Which coloc result set the tier, and whether a tier A/B call from coloc-SuSiE is fragile.
# coloc.susie's H4/(H3+H4) for a pair is roughly 500 S / (1 + 500 S), with
# S = sum_j alpha1_j alpha2_j, so H4 >= 0.8 needs only S ~ 0.01: two diffuse credible sets
# that barely touch can produce it. Fragility flags (any one makes the call fragile; all that
# apply are listed in coloc_fragile_reason):
#   no_shared_snp : the two 95% credible sets have no SNP in common
#   low_overlap   : S < 0.05 (H4 would stay >= 0.8 with S as low as 0.008)
#   diffuse_cs    : either credible set has > 10 SNPs or spans > 100 kb
#   abf_disagrees : coloc.abf (controls meta, single variant) favours distinct signals (H3 >= 0.5)
# Not assessable (NA) where the tier came from coloc.abf (no SuSiE credible set for a trait).
results[, tier_basis := fcase(
  !is.na(mapt_class),                                          "mapt_conditional",
  susie_call %in% susie_unavailable | is.na(susie_call),       "coloc_abf",
  default = "coloc_susie")]

results[, coloc_fragile_reason := NA_character_]
results[tier %in% c("A", "B") & tier_basis == "coloc_susie", coloc_fragile_reason := {
  flags <- cbind(
    fifelse(susie_cs_overlap_snps == 0, "no_shared_snp", NA_character_),
    fifelse(susie_pip_overlap_S < 0.05, "low_overlap", NA_character_),
    fifelse(pmax(susie_cs_mqtl_size, susie_cs_gwas_size) > 10 |
              pmax(susie_cs_mqtl_span_kb, susie_cs_gwas_span_kb) > 100, "diffuse_cs", NA_character_),
    fifelse(abf_H3 >= 0.5, "abf_disagrees", NA_character_))
  apply(flags, 1, function(row_flags) paste(na.omit(row_flags), collapse = ";"))
}]
results[, coloc_fragile := fifelse(is.na(coloc_fragile_reason), NA, nzchar(coloc_fragile_reason))]


# -----------------------------------------------------------------------------
# Metadata required on every result table (CLAUDE.md)
# -----------------------------------------------------------------------------
results[, `:=`(
  exposure_sample = "PEG1 controls (n=231, 450K) + PPMI controls (n=69, EPIC v1); common-effect IVW meta of per-cohort cis-mQTLs",
  methylation_timepoint = "baseline blood (controls: no PD diagnosis, no levodopa)",
  mqtl_covariates = "PEG: sex, age, 6 cell types, 5 ancestry PCs; PPMI: age, 5 cell types, 5 ancestry PCs (no sex)",
  outcome_sample = "Nalls 2019 GCST009325: 15,056 PD + 18,618 UKB proxy cases vs 449,056 controls, European, excl. 23andMe",
  estimand = "log-OR of PD per 1.0 beta-value (OR per 0.1 given); two-sample, ratio method",
  instrument_rule = "cis (<=1 Mb) p<5e-8, SNP >50 bp from CpG, clumped per CpG r2<0.001 (1000G EUR)",
  iv_assumptions = paste("relevance: F reported;",
                         "independence: two-sample, ancestry-matched (EUR GWAS; mQTL adjusted for 5 PCs); small PPMI-in-Nalls overlap;",
                         "exclusion: single instrument for most CpGs, pleiotropy-robust MR not possible -> relies on coloc;",
                         "neighbouring CpGs sharing one instrument are not distinguishable;",
                         "coloc: tier_basis says which coloc set the tier; coloc_fragile = SuSiE tier A/B resting on little credible-set overlap;",
                         "measurement: probe_snp_ld = instrument in LD (r2>=0.8) with a SNP in the probe body, so the mQTL may be partly a hybridisation artefact"))]
setorder(results, tier, p)
fwrite(results, out_path(config, "tables", "primary_hits.tsv"), sep = "\t")


# -----------------------------------------------------------------------------
# Loci: consecutive CpGs on a chromosome less than 1 Mb apart form one locus.
# -----------------------------------------------------------------------------
setorder(results, cpg_chr, cpg_pos)
results[, locus := cumsum(c(TRUE, diff(cpg_pos) > LOCUS_GAP_BP | cpg_chr[-1] != cpg_chr[-.N]))]
loci <- results[, .(chr                 = cpg_chr[1],
                    start               = min(cpg_pos),
                    end                 = max(cpg_pos),
                    n_cpg               = .N,
                    best_p              = min(p),
                    best_tier           = min(tier),
                    cpgs_tier_A         = sum(tier == "A"),
                    cpgs_tier_B         = sum(tier == "B"),
                    flag_region         = flag_region[1],
                    crossed_nominal_any = any(crossed_nominal > 0)),
                by = locus]
setorder(loci, best_tier, best_p)
fwrite(loci, out_path(config, "tables", "loci.tsv"), sep = "\t")

print(results[, .N, by = tier][order(tier)])
print(results[tier %in% c("A", "B"), .N, by = .(tier, tier_basis, coloc_fragile, coloc_fragile_reason)][order(tier, tier_basis)])


# -----------------------------------------------------------------------------
# Instrument groups (from step 11): one row per group of CpGs sharing an instrument.
# -----------------------------------------------------------------------------
if ("iv_group" %in% names(results)) {
  instrument_groups <- results[, .(
    n_cpg              = .N,
    best_tier          = min(tier),
    probe_snp_ld_cpgs  = if ("probe_snp_ld" %in% names(results)) sum(probe_snp_ld, na.rm = TRUE) else NA_integer_,
    coloc_fragile_cpgs = sum(coloc_fragile, na.rm = TRUE)),
    by = iv_group]
  fwrite(instrument_groups, out_path(config, "tables", "instrument_groups.tsv"), sep = "\t")
  print(instrument_groups[, .(groups = .N, cpgs = sum(n_cpg)), by = best_tier][order(best_tier)])
}
print(loci)
