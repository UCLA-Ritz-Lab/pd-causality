#!/usr/bin/env Rscript
# =============================================================================
# Phase 1, step 16: does methylation at each hit CpG share a causal variant with the
# expression of a nearby gene, and does that gene's expression share it with PD?
# =============================================================================
#
# Why this step exists
# --------------------
# MR says the instrument moves methylation and PD risk together. It doesn't say how
# methylation would act. A common route is gene expression: CpG methylation changes the
# expression of a nearby gene, which changes PD risk. If that is happening, the same
# causal variant should drive all three traits: methylation (our mQTL), expression (an
# eQTL) and PD (the GWAS). Hong et al. 2025 (npj Parkinson's Disease 11:302) already
# found FDFT1 and KRTCAP3 expression in T cells colocalising with PD, so this step also
# tests whether our methylation signal is the same signal as theirs.
#
# What this can and cannot show
# -----------------------------
# Shared causal variants across the three traits are CONSISTENT with
#   variant -> methylation -> expression -> PD,
# but they don't prove the order. Methylation and expression could both be downstream of
# the variant independently (horizontal pleiotropy), or expression could drive
# methylation. With one instrument per CpG, formal mediation (multivariable MR) isn't
# identifiable. So results are reported as "consistent with mediation through gene X",
# not as mediation estimates.
#
# Resources
# ---------
# Primary: eQTLGen (Vosa et al. 2021, Nat Genet), bulk whole blood, ~31,700 people, cis
#   eQTLs within 1 Mb of each gene's centre, GRCh37, z-scores only. Whole blood matches
#   the tissue of our methylation (PEG 450K and PPMI EPIC are whole blood, including
#   granulocytes). Per-SNP effects are recovered from z on the SD-of-expression scale
#   (Zhu et al. 2016, SMR):
#     beta = z / sqrt(2 p (1 - p) (n + z^2)),   se = 1 / sqrt(2 p (1 - p) (n + z^2))
#   with p the frequency of the assessed allele (eQTLGen's allele frequency file).
# Secondary: OneK1K (Yazar et al. 2022) single-cell PBMC eQTLs, 24 cell types, from the
#   eQTL Catalogue release 7 (GRCh38). Used only for cell-type attribution of genes that
#   colocalise in eQTLGen. Remote region queries to the Catalogue time out, so instead of
#   full statistics we use the published SuSiE 95% credible sets: a gene's signal in a cell
#   type is attributed to our instrument if the credible set contains the instrument or a
#   SNP in LD with it (r2 >= CS_PROXY_R2, 1000G EUR). Variants are matched on rsID, mapped
#   to GRCh37 positions through eQTLGen's allele frequency file, so no liftover is needed.
#
# Method (eQTLGen)
# ----------------
# For each primary MR hit CpG, every gene whose eQTLGen statistics cover the CpG's region
# and that has some expression signal there (min eQTL p < GENE_SIGNAL_P) is tested with
# coloc.abf, on the SNPs present in all three datasets:
#   H4_methylation_expression : mQTL (controls meta) vs eQTL
#   H4_expression_pd          : eQTL vs PD GWAS (Nalls 2019, GCST009325)
#   H4_methylation_pd         : mQTL vs PD on the same SNP set (comparable to step 6)
# Priors as in step 6: p1 = p2 = 1e-4, p12 = 5e-6. "Consistent with mediation" = all three
# H4 >= H4_STRONG.
# Direction chain at the instrument SNP (all effects per ALT allele of the instrument):
#   beta_x  methylation (beta-value), beta_e expression (SD), beta_y PD (log-OR)
#   methylation -> expression: beta_e / beta_x, reported per 0.1 beta-value
#   expression -> PD:          Wald ratio beta_y / beta_e, log-OR per SD of expression
#
# Output (results/phase1/eqtl/):
#   eqtlgen_regions.tsv.gz  eQTLGen rows in the hit regions (cache of the 3.9 GB file)
#   eqtlgen_coloc.tsv       one row per (hit CpG, gene)
#   onek1k_cell_types.tsv   one row per (hit CpG, gene, OneK1K cell type) with a credible
#                           set for that gene; whether it contains the instrument or a proxy
# Summary statistics only. Requests to external servers: none (all files are local).
# Usage:   Rscript scripts/R/16_eqtl_coloc.R
# =============================================================================

source("scripts/R/phase1_lib.R")
suppressPackageStartupMessages(library(coloc))
config <- load_config()

EXPOSURE_COHORTS <- c("peg1_controls", "ppmi_controls")   # the primary exposure: controls meta
outcome <- config$outcomes$nalls2019

EQTLGEN_DIR <- "data/external/eQTLGen"
EQTLGEN_CIS_FILE <- file.path(EQTLGEN_DIR, "2019-12-11-cis-eQTLsFDR-ProbeLevel-CohortInfoRemoved-BonferroniAdded.txt.gz")
EQTLGEN_FREQUENCY_FILE <- file.path(EQTLGEN_DIR, "2018-07-18_SNP_AF_for_AlleleB_combined_allele_counts_and_MAF_pos_added.txt.gz")
ONEK1K_DIR <- "data/external/OneK1K"

REGION_HALF_WIDTH_BP <- 1e6   # the CpG's region, as in steps 5-7
GENE_SIGNAL_P <- 1e-5         # a gene is tested only if it has some eQTL signal in the region
MIN_SHARED_SNPS <- 50         # fewer SNPs in common: coloc isn't run
PRIOR_P1 <- 1e-4
PRIOR_P2 <- 1e-4
PRIOR_P12 <- 5e-6
H4_STRONG <- 0.8
H4_MODERATE <- 0.5
CS_PROXY_R2 <- 0.8            # OneK1K credible set "contains our signal" at this LD

output_dir <- out_path(config, "eqtl")
dir.create(output_dir, showWarnings = FALSE)


# -----------------------------------------------------------------------------
# 1. Hits, instruments and regional statistics (methylation and PD)
# -----------------------------------------------------------------------------
primary_hits <- fread(out_path(config, "tables", "primary_hits.tsv"),
                      select = c("cpg_id", "cpg_chr", "cpg_pos", "gene", "tier", "iv_group", "abf_H4"),
                      colClasses = list(character = "cpg_chr"))
setnames(primary_hits, c("gene", "abf_H4"), c("cpg_gene", "step6_abf_H4"))
instruments <- fread(out_path(config, "instruments", "meta_controls__nalls2019.tsv.gz"),
                     select = c("cpg_id", "snp_id", "beta", "se", "beta_y", "se_y"),
                     colClasses = list(character = c("cpg_id", "snp_id")))[cpg_id %in% primary_hits$cpg_id]
setnames(instruments, c("snp_id", "beta", "se"), c("iv_snp", "beta_x", "se_x"))
logmsg("%d primary hits, %d instruments", nrow(primary_hits), nrow(instruments))

# Regional mQTL statistics of the controls meta, with REF/ALT (as in step 13)
read_regional_with_alleles <- function(cohort_name) {
  pipeline <- config$cohorts[[cohort_name]]$pipeline
  regional <- fread(out_path(config, "regional_mqtl", paste0(cohort_name, ".tsv.gz")),
                    colClasses = list(character = c("cpg_id", "snp_id")))[cpg_id %in% primary_hits$cpg_id]
  exported <- fread(pdqtl_path(config, pipeline, "positions/export_allele.txt"),
                    header = FALSE, col.names = c("id", "counted"))
  exported[, snp_id := sub(":[ACGT]+:[ACGT]+$", "", id)]
  exported <- exported[snp_id %in% regional$snp_id]
  exported[, c("chr", "pos", "ref", "alt") := tstrsplit(id, ":", fixed = TRUE)]
  exported[, pos := as.integer(pos)]
  merge(regional[, .(cpg_id, snp_id, beta, se, eaf, n)],
        exported[, .(snp_id, chr, pos, ref, alt)], by = "snp_id")
}
both_cohorts <- merge(read_regional_with_alleles(EXPOSURE_COHORTS[1]),
                      read_regional_with_alleles(EXPOSURE_COHORTS[2]),
                      by = c("cpg_id", "snp_id"), suffixes = c("_peg", "_ppmi"))
both_cohorts <- both_cohorts[ref_peg == ref_ppmi & alt_peg == alt_ppmi]
both_cohorts[, `:=`(weight_peg = 1 / se_peg^2, weight_ppmi = 1 / se_ppmi^2)]
regional <- both_cohorts[, .(
  cpg_id, snp_id, chr = chr_peg, pos = pos_peg, ref = ref_peg, alt = alt_peg,
  beta = (beta_peg * weight_peg + beta_ppmi * weight_ppmi) / (weight_peg + weight_ppmi),
  se   = sqrt(1 / (weight_peg + weight_ppmi)),
  eaf  = (eaf_peg * n_peg + eaf_ppmi * n_ppmi) / (n_peg + n_ppmi),
  n    = n_peg + n_ppmi)]
rm(both_cohorts)

# PD GWAS harmonised to the ALT allele (as in steps 6, 7 and 13)
regional_snps <- unique(regional[, .(snp_id, chr, pos, ref, alt, eaf)], by = "snp_id")
gwas <- read_gwas(outcome$file)
gwas_at_positions <- gwas[unique(regional_snps[, .(chr, pos)]), on = c("chr", "pos"), nomatch = NULL]
gwas_harmonised <- harmonise_gwas(regional_snps, gwas_at_positions, config$instruments)[is.na(drop)]
rm(gwas, gwas_at_positions)
gc(verbose = FALSE)
regional <- merge(regional, gwas_harmonised[, .(snp_id, beta_y, se_y)], by = "snp_id")
logmsg("controls meta regional statistics with PD GWAS: %s CpG-SNP pairs", format(nrow(regional), big.mark = ","))


# -----------------------------------------------------------------------------
# 2. eQTLGen rows in the hit regions, with effects recovered from z
# -----------------------------------------------------------------------------
eqtlgen_cache <- file.path(output_dir, "eqtlgen_regions.tsv.gz")
if (!file.exists(eqtlgen_cache)) {
  # One pass over the 3.9 GB file with awk, keeping SNPs inside any hit region.
  # Columns: Pvalue SNP SNPChr SNPPos AssessedAllele OtherAllele Zscore Gene GeneSymbol
  #          GeneChr GenePos NrCohorts NrSamples FDR BonferroniP
  ranges_file <- tempfile()
  fwrite(primary_hits[, .(chr = cpg_chr, lo = cpg_pos - REGION_HALF_WIDTH_BP, hi = cpg_pos + REGION_HALF_WIDTH_BP)],
         ranges_file, sep = "\t", col.names = FALSE)
  awk_program <- paste0("NR==FNR {n++; c[n]=$1; lo[n]=$2; hi[n]=$3; next} ",
                        "FNR==1 {print; next} ",
                        "{for (i = 1; i <= n; i++) if ($3 == c[i] && $4 >= lo[i] && $4 <= hi[i]) {print; next}}")
  logmsg("extracting hit regions from eQTLGen (one pass over the full file)")
  stopifnot(system(sprintf("zcat %s | awk -F'\\t' -v OFS='\\t' '%s' %s - | gzip > %s",
                           shQuote(EQTLGEN_CIS_FILE), awk_program, ranges_file, shQuote(eqtlgen_cache))) == 0)
}
eqtlgen <- fread(eqtlgen_cache, colClasses = list(character = c("SNPChr", "GeneChr")))
eqtlgen <- eqtlgen[, .(rsid = SNP, chr = SNPChr, pos = as.integer(SNPPos),
                       assessed = AssessedAllele, other = OtherAllele, z = Zscore,
                       gene_id = Gene, gene_symbol = GeneSymbol, n_samples = NrSamples, p_e = Pvalue)]

# Frequency of the assessed allele. The frequency file's AlleleB is the assessed allele.
frequencies <- fread(cmd = sprintf("zcat %s | cut -f1-5,9", shQuote(EQTLGEN_FREQUENCY_FILE)),
                     colClasses = list(character = "hg19_chr"))
setnames(frequencies, c("rsid", "chr", "pos", "allele_a", "allele_b", "freq_b"))
frequencies <- frequencies[rsid %in% eqtlgen$rsid]
eqtlgen <- merge(eqtlgen, frequencies[, .(rsid, allele_a, allele_b, freq_b)], by = "rsid")
eqtlgen[, assessed_frequency := fcase(assessed == allele_b & other == allele_a, freq_b,
                                      assessed == allele_a & other == allele_b, 1 - freq_b,
                                      default = NA_real_)]
eqtlgen <- eqtlgen[!is.na(assessed_frequency) & assessed_frequency > 0 & assessed_frequency < 1]
eqtlgen[, scale := 1 / sqrt(2 * assessed_frequency * (1 - assessed_frequency) * (n_samples + z^2))]
eqtlgen[, `:=`(beta_assessed = z * scale, se_e = scale)]

# Orient to our ALT allele. harmonise_gwas() keeps one row per SNP, so it is run on the
# unique SNPs to get the sign, which is then applied to every gene at that SNP.
eqtlgen_snps <- unique(eqtlgen[, .(chr, pos, ea = assessed, oa = other, eaf_g = assessed_frequency)],
                       by = c("chr", "pos", "ea", "oa"))
eqtlgen_snps[, `:=`(beta_g = 0, se_y = NA_real_)]
orientation <- harmonise_gwas(regional_snps, eqtlgen_snps, config$instruments)[is.na(drop)]
orientation <- orientation[, .(snp_id, chr, pos, ea, oa, sign_to_alt = sgn)]
eqtlgen <- merge(eqtlgen, orientation, by.x = c("chr", "pos", "assessed", "other"), by.y = c("chr", "pos", "ea", "oa"))
eqtlgen[, beta_e := sign_to_alt * beta_assessed]
logmsg("eQTLGen in hit regions, matched to our SNPs: %s SNP-gene rows, %d genes",
       format(nrow(eqtlgen), big.mark = ","), uniqueN(eqtlgen$gene_id))

# rsID <-> our chr:pos SNP ID (used for OneK1K below)
rsid_to_snp <- unique(eqtlgen[, .(rsid, snp_id)])


# -----------------------------------------------------------------------------
# 3. coloc.abf for each (hit CpG, gene)
# -----------------------------------------------------------------------------
quantitative_dataset <- function(beta, se, snp, n, eaf) {
  list(beta = beta, varbeta = se^2, snp = snp, type = "quant", N = n, MAF = pmin(eaf, 1 - eaf))
}
pd_dataset <- function(beta, se, snp, eaf) {
  list(beta = beta, varbeta = se^2, snp = snp, type = "cc",
       s = outcome$n_cases / (outcome$n_cases + outcome$n_controls),
       N = outcome$n_cases + outcome$n_controls, MAF = pmin(eaf, 1 - eaf))
}
run_coloc <- function(dataset1, dataset2) {
  capture.output(result <- suppressWarnings(suppressMessages(
    coloc.abf(dataset1, dataset2, p1 = PRIOR_P1, p2 = PRIOR_P2, p12 = PRIOR_P12))))
  list(H3 = result$summary[["PP.H3.abf"]], H4 = result$summary[["PP.H4.abf"]],
       top_snp = result$results$snp[which.max(result$results$SNP.PP.H4)])
}

# Genes with some expression signal in each CpG's region
candidate_pairs <- unique(merge(regional[, .(cpg_id, snp_id)], eqtlgen[, .(snp_id, gene_id, p_e)],
                                by = "snp_id", allow.cartesian = TRUE)[
  , .(min_p_e = min(p_e)), by = .(cpg_id, gene_id)][min_p_e < GENE_SIGNAL_P])
logmsg("(CpG, gene) pairs with eQTL p < %g in the region: %d", GENE_SIGNAL_P, nrow(candidate_pairs))

coloc_rows <- vector("list", nrow(candidate_pairs))
for (row in seq_len(nrow(candidate_pairs))) {
  this_cpg <- candidate_pairs$cpg_id[row]
  this_gene <- candidate_pairs$gene_id[row]
  shared <- merge(regional[cpg_id == this_cpg], eqtlgen[gene_id == this_gene, .(snp_id, beta_e, se_e, n_samples)],
                  by = "snp_id")
  if (nrow(shared) < MIN_SHARED_SNPS) next

  methylation <- quantitative_dataset(shared$beta, shared$se, shared$snp_id, shared$n[1], shared$eaf)
  expression <- quantitative_dataset(shared$beta_e, shared$se_e, shared$snp_id, median(shared$n_samples), shared$eaf)
  pd <- pd_dataset(shared$beta_y, shared$se_y, shared$snp_id, shared$eaf)

  methylation_expression <- run_coloc(methylation, expression)
  expression_pd <- run_coloc(expression, pd)
  methylation_pd <- run_coloc(methylation, pd)
  coloc_rows[[row]] <- data.table(
    cpg_id = this_cpg, gene_id = this_gene, n_snps = nrow(shared), min_p_e = candidate_pairs$min_p_e[row],
    H4_methylation_expression = methylation_expression$H4, H3_methylation_expression = methylation_expression$H3,
    top_snp_methylation_expression = methylation_expression$top_snp,
    H4_expression_pd = expression_pd$H4, H3_expression_pd = expression_pd$H3,
    H4_methylation_pd = methylation_pd$H4)
}
eqtl_coloc <- rbindlist(coloc_rows)
eqtl_coloc <- merge(eqtl_coloc, unique(eqtlgen[, .(gene_id, gene_symbol)]), by = "gene_id")

# Direction chain at the instrument (for CpGs with two instruments: the stronger one)
strongest_instrument <- instruments[order(cpg_id, -abs(beta_x / se_x))][!duplicated(cpg_id)]
at_instrument <- merge(strongest_instrument,
                       eqtlgen[, .(iv_snp = snp_id, gene_id, beta_e_iv = beta_e, se_e_iv = se_e, p_e_iv = p_e)],
                       by = "iv_snp")
eqtl_coloc <- merge(eqtl_coloc,
                    at_instrument[, .(cpg_id, gene_id, iv_snp, beta_x, beta_e_iv, p_e_iv, beta_y, se_y)],
                    by = c("cpg_id", "gene_id"), all.x = TRUE)
eqtl_coloc[, `:=`(
  expression_sd_per_0.1_methylation = 0.1 * beta_e_iv / beta_x,
  logor_per_sd_expression           = beta_y / beta_e_iv,
  se_logor_per_sd_expression        = se_y / abs(beta_e_iv))]
eqtl_coloc[, call := fcase(
  H4_methylation_expression >= H4_STRONG & H4_expression_pd >= H4_STRONG & H4_methylation_pd >= H4_STRONG,
    "all_three_shared",
  H4_methylation_expression >= H4_MODERATE & H4_expression_pd >= H4_MODERATE,
    "moderate",
  H4_methylation_expression >= H4_STRONG,
    "methylation_expression_only",
  default = "no")]
eqtl_coloc <- merge(primary_hits, eqtl_coloc, by = "cpg_id")
setorder(eqtl_coloc, iv_group, cpg_id, -H4_methylation_expression)
fwrite(eqtl_coloc, file.path(output_dir, "eqtlgen_coloc.tsv"), sep = "\t")


# -----------------------------------------------------------------------------
# 4. OneK1K cell-type attribution for genes colocalising with methylation in eQTLGen
# -----------------------------------------------------------------------------
onek1k_datasets <- fread(file.path(ONEK1K_DIR, "dataset_metadata_r7.tsv"))[study_label == "OneK1K",
                                                                            .(dataset_id, cell_type = sample_group, sample_size)]
credible_sets <- rbindlist(lapply(onek1k_datasets$dataset_id, function(dataset)
  fread(file.path(ONEK1K_DIR, "credible_sets", paste0(dataset, ".credible_sets.tsv.gz")),
        select = c("gene_id", "cs_id", "variant", "rsid", "pip", "beta"))[, dataset_id := dataset]))
credible_sets <- merge(credible_sets, onek1k_datasets, by = "dataset_id")

genes_to_attribute <- unique(eqtl_coloc[H4_methylation_expression >= H4_MODERATE, .(cpg_id, gene_id, gene_symbol, iv_snp, chr = cpg_chr)])
attribution <- merge(genes_to_attribute, credible_sets, by = "gene_id", allow.cartesian = TRUE)
attribution <- merge(attribution, rsid_to_snp, by = "rsid", all.x = TRUE)   # credible-set variant -> chr:pos

# 1000G EUR dosages (same helper as step 14) for r2 between our instrument and each
# credible-set variant. Positions only; the counted allele doesn't matter for r2.
reference_panel <- fread(config$clump$panel)
eur_keep_file <- tempfile()
writeLines(c("#IID", reference_panel[super_pop == config$clump$super_pop, sample]), eur_keep_file)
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

attribution[, r2_with_instrument := fifelse(snp_id == iv_snp, 1, NA_real_)]
for (chromosome in unique(attribution$chr)) {
  rows <- which(attribution$chr == chromosome & !is.na(attribution$snp_id))
  dosage <- eur_dosages_at_positions(chromosome, unique(c(attribution$iv_snp[rows], attribution$snp_id[rows])))
  if (is.null(dosage)) next
  for (row in rows) {
    pair <- c(attribution$iv_snp[row], attribution$snp_id[row])
    if (pair[1] != pair[2] && all(pair %in% rownames(dosage)))
      attribution$r2_with_instrument[row] <- suppressWarnings(cor(dosage[pair[1], ], dosage[pair[2], ]))^2
  }
}

# One row per (CpG, gene, cell type, credible set)
cell_types <- attribution[, .(
  cs_size              = .N,
  instrument_in_cs     = any(snp_id == iv_snp, na.rm = TRUE),
  max_r2_instrument    = suppressWarnings(max(r2_with_instrument, na.rm = TRUE)),
  pip_of_best_proxy    = if (any(!is.na(r2_with_instrument))) pip[which.max(fifelse(is.na(r2_with_instrument), -1, r2_with_instrument))] else NA_real_,
  cs_lead_rsid         = rsid[which.max(pip)]),
  by = .(cpg_id, gene_id, gene_symbol, cell_type, sample_size, cs_id)]
cell_types[!is.finite(max_r2_instrument), max_r2_instrument := NA_real_]
cell_types[, contains_our_signal := !is.na(max_r2_instrument) & max_r2_instrument >= CS_PROXY_R2]
setorder(cell_types, cpg_id, gene_symbol, -contains_our_signal, -max_r2_instrument)
fwrite(cell_types, file.path(output_dir, "onek1k_cell_types.tsv"), sep = "\t")


# -----------------------------------------------------------------------------
# Console summary
# -----------------------------------------------------------------------------
logmsg("eQTLGen coloc: %d (CpG, gene) pairs tested over %d hit CpGs", nrow(eqtl_coloc), uniqueN(eqtl_coloc$cpg_id))
logmsg("  calls: %s", paste(names(table(eqtl_coloc$call)), table(eqtl_coloc$call), collapse = "; "))
best_per_cpg <- eqtl_coloc[order(-H4_methylation_expression)][!duplicated(cpg_id)]
print(best_per_cpg[H4_methylation_expression >= H4_MODERATE][order(iv_group),
  .(iv_group, tier, cpg_gene, eqtl_gene = gene_symbol, n_snps,
    H4_me = round(H4_methylation_expression, 2), H4_ey = round(H4_expression_pd, 2), H4_my = round(H4_methylation_pd, 2),
    expr_per_0.1 = round(expression_sd_per_0.1_methylation, 2), logor_per_sd = round(logor_per_sd_expression, 3), call)])
logmsg("OneK1K: credible sets containing our signal (r2 >= %.1f):", CS_PROXY_R2)
print(cell_types[contains_our_signal == TRUE, .(cell_types = paste(sort(unique(cell_type)), collapse = ", ")),
                 by = .(gene_symbol)])
