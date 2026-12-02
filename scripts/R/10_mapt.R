#!/usr/bin/env Rscript
# =============================================================================
# Phase 1, step 10: the MAPT 17q21.31 H1/H2 inversion
# =============================================================================
#
# The problem
# -----------
# The ~900 kb H1/H2 inversion keeps a ~1.5 Mb block in near-complete LD. H2 protects
# against PD, and it changes methylation (and expression) of many CpGs and genes in the
# block. So for a CpG whose instrument tags H2, the single-SNP Wald ratio really estimates
# "the effect of the H2 haplotype on PD, scaled by its effect on this CpG". Every
# H2-regulated CpG gets a significant estimate, and none of them can be singled out: the
# exclusion restriction fails by construction (one instrument, many mediators).
#
# What this step does
# -------------------
# For MAPT-region CpGs with MR FDR < config$fdr in any *__nalls2019 analysis (and regional
# statistics from step 5):
#   1. H2 tag. rs8070723, 17:44081064 A>G; G (ALT) = H2. Report how strongly each CpG's
#      primary instrument tags H2 (r^2, 1000G EUR), and the haplotype-level mQTL and Wald
#      ratio.
#   2. Conditional mQTL (exact, in-sample). Refit the regional mQTL in PEG1 and PPMI
#      controls with the H2-tag dosage added to the covariates (otherwise the step-5 model),
#      then common-effect IVW meta over SNPs with identical alleles in both cohorts.
#   3. Conditional GWAS (approximate, summary-level). For SNP j and tag k with signed LD r
#      (1000G EUR, ALT-coded):
#          z_j|k  = (z_j - r z_k) / sqrt(1 - r^2)
#          se_j|k = se_j / sqrt(1 - r^2)
#      This assumes the 1000G EUR LD matches the GWAS sample.
#   4. H2-independent signal. If a conditional mQTL at p < 5e-8 remains: conditional MR
#      (Wald ratio at the conditional mQTL lead SNP) and conditional coloc.abf (p12 = 5e-6)
#      on the conditional statistics.
#   5. The H2 effect in every PD GWAS (Nalls, no-proxy, in-house), and the number of CpGs
#      genome-wide whose cis-mQTL includes the H2 tag at p < 5e-8 (breadth of pleiotropy).
#
# Classification per CpG
# ----------------------
#   H2_haplotype       : the instrument (or, for non-primary hits, the controls-meta lead
#                        SNP) has r^2 >= 0.5 with H2, and no conditional mQTL at p < 5e-8
#   H2_tagging_residual: the instrument tags H2 (r^2 >= 0.5) but a conditional mQTL remains
#   not_H2             : the instrument's r^2 with H2 is < 0.5
#   lead_not_in_ref    : no r^2 available (SNP not in the EUR reference)
#
# Summary statistics only.
# Output:  results/phase1/mapt/cpgs.tsv      one row per MAPT-region CpG
#          results/phase1/mapt/gwas_h2.tsv   the H2 effect in each PD GWAS
#          results/phase1/mapt/breadth.tsv   CpGs per cohort whose mQTL includes the H2 tag
# Usage:   Rscript scripts/R/10_mapt.R
# =============================================================================

source("scripts/R/phase1_lib.R")
suppressPackageStartupMessages(library(coloc))
config <- load_config()

CIS_WINDOW_BP <- 1e6
H2_TAG <- list(snp_id = "17:44081064", ref = "A", alt = "G", rsid = "rs8070723")
CONTROL_COHORTS <- c("peg1_controls", "ppmi_controls")
P_GENOME_WIDE <- 5e-8


# -----------------------------------------------------------------------------
# Targets: MAPT-region CpGs significant in any primary-GWAS MR analysis
# -----------------------------------------------------------------------------
primary_mr_files <- list.files(out_path(config, "mr"), pattern = "__nalls2019\\.tsv\\.gz$", full.names = TRUE)
all_primary_mr <- rbindlist(lapply(primary_mr_files, function(mr_file)
  fread(mr_file, select = c("cpg_id", "cpg_chr", "cpg_pos", "fdr", "flag_region"),
        colClasses = list(character = "cpg_chr"))[, analysis := sub("\\.tsv\\.gz$", "", basename(mr_file))]))
targets <- unique(all_primary_mr[fdr < config$fdr & flag_region == "MAPT_17q21.31", .(cpg_id, cpg_pos)])
logmsg("MAPT-region CpGs with FDR < %.2f in any nalls2019 analysis: %d", config$fdr, nrow(targets))

# Reading helpers (as in step 5): header, and rows whose first field is in `keys`.
read_header <- function(table_file, separator) {
  connection <- gzcon(file(table_file, "rb"))
  on.exit(close(connection))
  trimws(strsplit(readLines(connection, n = 1), separator)[[1]])
}
read_rows <- function(table_file, keys, separator) {
  key_file <- tempfile()
  writeLines(keys, key_file)
  on.exit(unlink(key_file))
  rows <- fread(cmd = sprintf("zcat %s | awk -F'%s' 'NR==FNR{k[$1]=1; next} FNR==1 || ($1 in k)' %s -",
                              shQuote(table_file), separator, key_file),
                header = TRUE, sep = separator, colClasses = list(character = 1))
  setnames(rows, read_header(table_file, separator))
  rows
}


# -----------------------------------------------------------------------------
# 2. Marginal and H2-conditional regional mQTL in each control cohort
# -----------------------------------------------------------------------------

# Regression statistics for (CpG, SNP) pairs from residualised dosages and methylation
# (the same algebra as step 5).
fit_pairs <- function(pairs, dosage_residual, methylation_residual, degrees_of_freedom) {
  dosage_sum_of_squares <- colSums(dosage_residual^2)
  pairs[snp_id %in% colnames(dosage_residual)][, {
    snp_columns <- match(snp_id, colnames(dosage_residual))
    y <- methylation_residual[, cpg_id[1]]
    cross_product <- as.vector(crossprod(dosage_residual[, snp_columns, drop = FALSE], y))
    beta <- cross_product / dosage_sum_of_squares[snp_columns]
    correlation <- cross_product / sqrt(dosage_sum_of_squares[snp_columns] * sum(y^2))
    t_statistic <- correlation * sqrt(degrees_of_freedom / (1 - correlation^2))
    .(snp_id, beta = beta, se = abs(beta / t_statistic), t = t_statistic)
  }, by = cpg_id][is.finite(t)]
}

regional_fits <- list()          # regional_fits[[cohort]]$marg / $cond
h2_frequency_rows <- list()

for (cohort_name in CONTROL_COHORTS) {
  cohort <- config$cohorts[[cohort_name]]
  pipeline <- cohort$pipeline
  dataset_dir <- pdqtl_path(config, pipeline, "datasets", cohort_name)
  methylation_file <- file.path(dataset_dir, "methylation.csv.gz")
  genotype_file <- pdqtl_path(config, pipeline, "genotypes", paste0(cohort_name, ".geno.tsv.gz"))

  # People with methylation, covariates and genotypes (as in step 5)
  covariates <- read.csv(file.path(dataset_dir, "covariates.csv"), row.names = 1, check.names = FALSE)
  colnames(covariates) <- sub("^X", "", trimws(colnames(covariates)))
  id_map <- read.csv(file.path(dataset_dir, "id_map.csv"), colClasses = "character")
  methylation_id_column <- names(id_map)[1]
  genotype_id_column <- names(id_map)[2]
  aligned <- id_map[id_map[[methylation_id_column]] %in% read_header(methylation_file, ",")[-1] &
                    id_map[[methylation_id_column]] %in% colnames(covariates) &
                    id_map[[genotype_id_column]] %in% read_header(genotype_file, "\t")[-1], ]
  n_samples <- nrow(aligned)
  n_covariates <- nrow(covariates)
  stopifnot(n_samples == cohort$n_samples, n_covariates == cohort$n_cov)

  # Methylation of the target CpGs (samples x CpGs)
  methylation_rows <- read_rows(methylation_file, targets$cpg_id, ",")
  methylation <- t(as.matrix(methylation_rows[, aligned[[methylation_id_column]], with = FALSE]))
  colnames(methylation) <- methylation_rows[[1]]

  # SNP-CpG pairs within the cis window (all targets are on chromosome 17)
  cpg_windows <- targets[cpg_id %in% colnames(methylation)]
  snp_positions <- fread(pdqtl_path(config, pipeline, "positions", "snp_positions.csv"), colClasses = "character")
  setnames(snp_positions, 1:3, c("snp_id", "chr", "pos"))
  snp_positions <- unique(snp_positions[chr == "17"], by = "snp_id")[, pos := as.integer(pos)]
  cpg_windows[, `:=`(lo = cpg_pos - CIS_WINDOW_BP, hi = cpg_pos + CIS_WINDOW_BP)]
  window_pairs <- snp_positions[cpg_windows, on = .(pos >= lo, pos <= hi), nomatch = NULL,
                                .(cpg_id = i.cpg_id, snp_id = x.snp_id)]

  # Dosages of the window SNPs and the H2 tag (samples x SNPs); missing -> SNP mean
  genotype_rows <- read_rows(genotype_file, unique(c(window_pairs$snp_id, H2_TAG$snp_id)), "\t")
  stopifnot(!anyDuplicated(genotype_rows[[1]]), H2_TAG$snp_id %in% genotype_rows[[1]])
  dosage <- t(as.matrix(genotype_rows[, aligned[[genotype_id_column]], with = FALSE]))
  colnames(dosage) <- genotype_rows[[1]]
  rm(genotype_rows)
  if (anyNA(dosage)) {
    snp_means <- colMeans(dosage, na.rm = TRUE)
    missing_cells <- which(is.na(dosage), arr.ind = TRUE)
    dosage[missing_cells] <- snp_means[missing_cells[, 2]]
  }
  h2_dosage <- dosage[, H2_TAG$snp_id]
  h2_frequency_rows[[cohort_name]] <- data.table(cohort = cohort_name, n = n_samples, h2_freq = mean(h2_dosage) / 2)

  # Fit twice: marginal (the step-5 model) and conditional on the H2-tag dosage.
  base_design <- cbind(1, t(as.matrix(covariates[, aligned[[methylation_id_column]], drop = FALSE])))
  storage.mode(base_design) <- "double"
  fits <- list()
  for (condition_on_h2 in c(FALSE, TRUE)) {
    design <- if (condition_on_h2) cbind(base_design, h2_dosage) else base_design
    design_basis <- qr.Q(qr(design))
    residualise <- function(matrix_samples_by_variables) {
      matrix_samples_by_variables - design_basis %*% crossprod(design_basis, matrix_samples_by_variables)
    }
    degrees_of_freedom <- n_samples - 2 - (ncol(design) - 1)
    pair_fits <- fit_pairs(window_pairs, residualise(dosage), residualise(methylation), degrees_of_freedom)
    pair_fits[, p := 2 * pt(-abs(t), degrees_of_freedom)]
    # the H2 tag itself has no meaning once it is conditioned on
    if (condition_on_h2) pair_fits <- pair_fits[snp_id != H2_TAG$snp_id]
    fits[[if (condition_on_h2) "cond" else "marg"]] <- pair_fits
  }

  # Alleles (IDs "chr:pos:REF:ALT", ALT counted) and ALT frequencies
  exported <- fread(pdqtl_path(config, pipeline, "positions/export_allele.txt"), header = FALSE, col.names = c("id", "counted"))
  exported[, snp_id := sub(":[ACGT]+:[ACGT]+$", "", id)]
  exported <- exported[snp_id %in% colnames(dosage)][, c("chr", "pos", "ref", "alt") := tstrsplit(id, ":", fixed = TRUE)]
  stopifnot(exported[snp_id == H2_TAG$snp_id, ref == H2_TAG$ref & alt == H2_TAG$alt])
  allele_frequency <- data.table(snp_id = colnames(dosage), eaf = colMeans(dosage) / 2)
  for (fit_name in names(fits)) {
    fits[[fit_name]] <- merge(merge(fits[[fit_name]], exported[, .(snp_id, chr, pos = as.integer(pos), ref, alt)], by = "snp_id"),
                              allele_frequency, by = "snp_id")
    fits[[fit_name]][, `:=`(cohort = cohort_name, n = n_samples)]
  }
  regional_fits[[cohort_name]] <- fits
  logmsg("%s: n = %d, %d CpGs, H2 frequency %.3f", cohort_name, n_samples, ncol(methylation), mean(h2_dosage) / 2)
}

# Sanity check: the marginal refit must match step 5's regional file (same model).
for (cohort_name in CONTROL_COHORTS) {
  step5 <- fread(out_path(config, "regional_mqtl", paste0(cohort_name, ".tsv.gz")),
                 colClasses = list(character = c("cpg_id", "snp_id")))
  both <- merge(regional_fits[[cohort_name]]$marg, step5[, .(cpg_id, snp_id, t5 = t)], by = c("cpg_id", "snp_id"))
  stopifnot(nrow(both) > 0, max(abs(both$t / both$t5 - 1)) < 1e-6)
}

# Common-effect IVW meta of the two control cohorts, for the marginal or conditional fits.
meta_analyse <- function(fit_name) {
  combined <- rbindlist(lapply(CONTROL_COHORTS, function(cohort_name) regional_fits[[cohort_name]][[fit_name]]))
  # only SNPs present in both cohorts with identical alleles
  combined[, ok := .N == length(CONTROL_COHORTS) & uniqueN(paste(ref, alt)) == 1, by = .(cpg_id, snp_id)]
  combined <- combined[ok == TRUE][, w := 1 / se^2]
  combined[, .(chr  = chr[1],
               pos  = pos[1],
               ref  = ref[1],
               alt  = alt[1],
               beta = sum(w * beta) / sum(w),
               se   = sqrt(1 / sum(w)),
               eaf  = sum(n * eaf) / sum(n),
               n    = sum(n)),
           by = .(cpg_id, snp_id)][, z := beta / se]
}
marginal_meta <- meta_analyse("marg")
conditional_meta <- meta_analyse("cond")


# -----------------------------------------------------------------------------
# 3. GWAS (Nalls) harmonised to ALT, EUR LD with the H2 tag, and the conditional GWAS
# -----------------------------------------------------------------------------
regional_snps <- unique(marginal_meta[, .(snp_id, chr, pos, ref, alt, eaf)])
gwas <- read_gwas(config$outcomes$nalls2019$file)
gwas_at_positions <- gwas[unique(regional_snps[, .(chr, pos)]), on = c("chr", "pos"), nomatch = NULL]
gwas_harmonised <- harmonise_gwas(regional_snps, gwas_at_positions, config$instruments)[is.na(drop)]
rm(gwas)
gc(verbose = FALSE)
gwas_harmonised <- gwas_harmonised[, .(snp_id, beta_y, se_y, z_y = beta_y / se_y, p_y)]
stopifnot(H2_TAG$snp_id %in% gwas_harmonised$snp_id)

# 1000G EUR dosages on chromosome 17, recoded to count ALT
reference_panel <- fread(config$clump$panel)
eur_keep_file <- tempfile()
writeLines(c("#IID", reference_panel[super_pop == config$clump$super_pop, sample]), eur_keep_file)
reference_prefix <- sub("\\{chrom\\}", "17", config$clump$ref_prefix)
reference_variants <- fread(cmd = sprintf("grep -v '^##' %s.pvar | cut -f1-5", reference_prefix),
                            colClasses = list(character = c("#CHROM", "ID")))
setnames(reference_variants, c("chr", "pos", "kid", "kref", "kalt"))
matched <- merge(regional_snps[, .(snp_id, pos, ref, alt)], reference_variants[, !"chr"], by = "pos")[
  (ref == kref & alt == kalt) | (ref == kalt & alt == kref)][!duplicated(snp_id)]
variant_id_file <- tempfile()
writeLines(matched$kid, variant_id_file)
plink_output_prefix <- tempfile()
stopifnot(system(sprintf(
  "%s --pfile %s --keep %s --extract %s --export Av --out %s --threads 4 --memory 8000 > /dev/null 2>&1",
  config$clump$plink2, reference_prefix, eur_keep_file, variant_id_file, plink_output_prefix)) == 0)
traw <- fread(paste0(plink_output_prefix, ".traw"))
eur_dosage <- as.matrix(traw[, -(1:6)])
row_alt_alleles <- matched$alt[match(traw$SNP, matched$kid)]
counts_other_allele <- traw$COUNTED != row_alt_alleles
eur_dosage[counts_other_allele, ] <- 2 - eur_dosage[counts_other_allele, ]
rownames(eur_dosage) <- matched$snp_id[match(traw$SNP, matched$kid)]
eur_dosage <- eur_dosage[apply(eur_dosage, 1, sd) > 0, , drop = FALSE]
stopifnot(H2_TAG$snp_id %in% rownames(eur_dosage))

# signed LD (correlation) of every SNP with the H2 tag
ld_with_h2 <- data.table(snp_id = rownames(eur_dosage),
                         r_h2 = as.vector(cor(t(eur_dosage), eur_dosage[H2_TAG$snp_id, ])))
logmsg("EUR LD with H2 tag: %s SNPs; %d with r^2 >= 0.8", format(nrow(ld_with_h2), big.mark = ","),
       ld_with_h2[r_h2^2 >= 0.8, .N])

# Conditional GWAS statistics (formula in the header). SNPs in near-perfect LD with the
# tag (r^2 >= 0.95) are dropped: conditioning leaves nothing to estimate.
z_h2_tag <- gwas_harmonised[snp_id == H2_TAG$snp_id, z_y]
gwas_conditional <- merge(gwas_harmonised, ld_with_h2, by = "snp_id")[snp_id != H2_TAG$snp_id & r_h2^2 < 0.95]
gwas_conditional[, `:=`(z_y_c = (z_y - r_h2 * z_h2_tag) / sqrt(1 - r_h2^2),
                        se_y_c = se_y / sqrt(1 - r_h2^2))]
gwas_conditional[, `:=`(beta_y_c = z_y_c * se_y_c,
                        p_y_c = 2 * pnorm(-abs(z_y_c)))]


# -----------------------------------------------------------------------------
# 1 + 4. Per-CpG summary
# -----------------------------------------------------------------------------
primary_instruments <- fread(out_path(config, "instruments", "meta_controls__nalls2019.tsv.gz"),
                             colClasses = list(character = c("snp_id", "cpg_id")))
primary_instruments <- primary_instruments[cpg_id %in% targets$cpg_id][order(-neglog10p)][!duplicated(cpg_id),
                                                                                           .(cpg_id, iv_snp = snp_id)]
primary_mr <- fread(out_path(config, "mr", "meta_controls__nalls2019.tsv.gz"))[cpg_id %in% targets$cpg_id,
  .(cpg_id, primary_b = b, primary_p = p, primary_fdr = fdr)]
h2_gwas <- gwas_harmonised[snp_id == H2_TAG$snp_id]

# coloc.abf on the conditional mQTL and conditional GWAS statistics
run_conditional_coloc <- function(region) {
  outcome <- config$outcomes$nalls2019
  minor_allele_frequency <- pmin(region$eaf, 1 - region$eaf)
  capture.output(coloc_result <- suppressWarnings(suppressMessages(coloc.abf(
    list(beta = region$beta, varbeta = region$se^2, snp = region$snp_id, type = "quant",
         N = region$n[1], MAF = minor_allele_frequency),
    list(beta = region$beta_y_c, varbeta = region$se_y_c^2, snp = region$snp_id, type = "cc",
         s = outcome$n_cases / (outcome$n_cases + outcome$n_controls),
         N = outcome$n_cases + outcome$n_controls, MAF = minor_allele_frequency),
    p1 = 1e-4, p2 = 1e-4, p12 = 5e-6))))
  coloc_result$summary
}

per_cpg_rows <- list()
for (cpg in targets$cpg_id) {
  if (!cpg %in% marginal_meta$cpg_id) next
  marginal <- marginal_meta[cpg_id == cpg]
  conditional <- conditional_meta[cpg_id == cpg]
  h2_mqtl <- marginal[snp_id == H2_TAG$snp_id]

  instrument <- primary_instruments[cpg_id == cpg, iv_snp]
  instrument_r2_h2 <- if (length(instrument) && instrument %in% ld_with_h2$snp_id) {
    ld_with_h2[snp_id == instrument, r_h2^2]
  } else {
    NA_real_
  }
  marginal_lead <- marginal[which.max(abs(z))]
  conditional_lead <- conditional[which.max(abs(z))]

  # Conditional MR at the conditional mQTL lead SNP that is also in the conditional GWAS;
  # conditional coloc only if the region is big enough and a genome-wide conditional mQTL remains.
  conditional_with_gwas <- merge(conditional, gwas_conditional[, .(snp_id, beta_y_c, se_y_c, p_y_c)], by = "snp_id")
  conditional_mr_lead <- conditional_with_gwas[which.max(abs(z))]
  has_conditional_signal <- nrow(conditional_with_gwas) >= 50 &&
    min(2 * pnorm(-abs(conditional_with_gwas$z))) < P_GENOME_WIDE
  coloc_posterior <- if (has_conditional_signal) run_conditional_coloc(conditional_with_gwas) else NULL

  per_cpg_rows[[cpg]] <- data.table(
    cpg_id          = cpg,
    cpg_pos         = targets[cpg_id == cpg, cpg_pos],
    iv_snp          = if (length(instrument)) instrument else NA_character_,
    iv_r2_h2_eur    = instrument_r2_h2,
    marg_lead_snp   = marginal_lead$snp_id,
    marg_lead_z     = marginal_lead$z,
    marg_lead_r2_h2 = ld_with_h2[snp_id == marginal_lead$snp_id, r_h2^2][1],
    # the H2 tag as instrument: haplotype-level mQTL and Wald ratio
    h2_mqtl_beta    = h2_mqtl$beta,
    h2_mqtl_z       = h2_mqtl$z,
    h2_wald_b       = h2_gwas$beta_y / h2_mqtl$beta,
    h2_wald_se      = h2_gwas$se_y / abs(h2_mqtl$beta),
    # conditional on H2
    cond_lead_snp   = conditional_lead$snp_id,
    cond_lead_z     = conditional_lead$z,
    cond_lead_p     = 2 * pnorm(-abs(conditional_lead$z)),
    cond_n_gw       = conditional[2 * pnorm(-abs(z)) < P_GENOME_WIDE, .N],
    cond_mr_snp     = conditional_mr_lead$snp_id,
    cond_mr_bx      = conditional_mr_lead$beta,
    cond_mr_px      = 2 * pnorm(-abs(conditional_mr_lead$z)),
    cond_mr_b       = conditional_mr_lead$beta_y_c / conditional_mr_lead$beta,
    cond_mr_se      = conditional_mr_lead$se_y_c / abs(conditional_mr_lead$beta),
    cond_gwas_p     = conditional_mr_lead$p_y_c,
    cond_abf_H3     = if (is.null(coloc_posterior)) NA_real_ else coloc_posterior[["PP.H3.abf"]],
    cond_abf_H4     = if (is.null(coloc_posterior)) NA_real_ else coloc_posterior[["PP.H4.abf"]])
}
mapt_cpgs <- rbindlist(per_cpg_rows)
mapt_cpgs[, cond_mr_p := 2 * pnorm(-abs(cond_mr_b / cond_mr_se))]
# no conditional MR unless the conditional instrument is genome-wide significant
mapt_cpgs[cond_mr_px >= P_GENOME_WIDE, c("cond_mr_b", "cond_mr_se", "cond_mr_p") := NA_real_]
# CpGs that are hits only in non-primary analyses have no primary instrument: use the
# marginal controls-meta lead SNP instead.
mapt_cpgs[, r2_h2 := fifelse(is.na(iv_r2_h2_eur), marg_lead_r2_h2, iv_r2_h2_eur)]
mapt_cpgs[, mapt_class := fcase(
  is.na(r2_h2),                  "lead_not_in_ref",
  r2_h2 >= 0.5 & cond_n_gw == 0, "H2_haplotype",
  r2_h2 >= 0.5,                  "H2_tagging_residual",
  default = "not_H2")]
mapt_cpgs <- merge(mapt_cpgs, primary_mr, by = "cpg_id", all.x = TRUE)
setorder(mapt_cpgs, cpg_pos)
fwrite(mapt_cpgs, out_path(config, "mapt", "cpgs.tsv"), sep = "\t")


# -----------------------------------------------------------------------------
# 5a. The H2 effect in each PD GWAS
# -----------------------------------------------------------------------------
h2_per_gwas <- list()
for (outcome_name in names(config$outcomes)) {
  outcome <- config$outcomes[[outcome_name]]
  tag_rows <- read_gwas(outcome$file)[chr == "17" & pos == 44081064L]
  tag_rows <- tag_rows[(ea == H2_TAG$alt & oa == H2_TAG$ref) | (ea == H2_TAG$ref & oa == H2_TAG$alt)]
  if (!nrow(tag_rows)) next
  sign_to_h2 <- fifelse(tag_rows$ea == H2_TAG$alt, 1, -1)       # +1 if the effect allele is H2
  h2_per_gwas[[outcome_name]] <- data.table(
    outcome    = outcome_name,
    n_cases    = outcome$n_cases,
    n_controls = outcome$n_controls,
    h2_logOR   = sign_to_h2 * tag_rows$beta_g,
    se         = tag_rows$se_y,
    p          = tag_rows$p_y,
    h2_freq    = fifelse(sign_to_h2 > 0, tag_rows$eaf_g, 1 - tag_rows$eaf_g))
}
h2_per_gwas <- rbindlist(h2_per_gwas)
fwrite(h2_per_gwas, out_path(config, "mapt", "gwas_h2.tsv"), sep = "\t")


# -----------------------------------------------------------------------------
# 5b. Breadth: CpGs whose cis-mQTL includes the H2 tag at p < 5e-8 (and < 1e-5)
# -----------------------------------------------------------------------------
breadth_rows <- list()
for (cohort_name in c(CONTROL_COHORTS, "peg1_cases", "ppmi_cases")) {
  pipeline <- config$cohorts[[cohort_name]]$pipeline
  cis_file <- pdqtl_path(config, pipeline, "mqtl", cohort_name, "cis_mqtls.txt.gz")
  # rows for the H2 tag, whether its ID is "17:44081064" or "17:44081064:A:G"
  h2_tag_rows <- fread(cmd = sprintf("zcat %s | awk -F'\\t' 'NR==1 || $1==\"%s\" || index($1, \"%s:\")==1'",
                                     shQuote(cis_file), H2_TAG$snp_id, H2_TAG$snp_id))
  p_column <- grep("^p", names(h2_tag_rows), value = TRUE)[1]
  breadth_rows[[cohort_name]] <- data.table(
    cohort       = cohort_name,
    cpgs_h2_p5e8 = h2_tag_rows[get(p_column) < P_GENOME_WIDE, uniqueN(gene)],
    cpgs_h2_p1e5 = h2_tag_rows[get(p_column) < 1e-5, uniqueN(gene)])
}
breadth <- merge(rbindlist(breadth_rows), rbindlist(h2_frequency_rows), by = "cohort", all.x = TRUE)
fwrite(breadth, out_path(config, "mapt", "breadth.tsv"), sep = "\t")

print(mapt_cpgs[, .(cpg_id, cpg_pos, iv_r2 = round(iv_r2_h2_eur, 2), marg_z = round(marg_lead_z, 1), h2_z = round(h2_mqtl_z, 1),
                    cond_z = round(cond_lead_z, 1), cond_n_gw, cond_mr_p = signif(cond_mr_p, 2), cond_gwas_p = signif(cond_gwas_p, 2),
                    cond_H4 = round(cond_abf_H4, 2), cond_H3 = round(cond_abf_H3, 2), r2_h2 = round(r2_h2, 2), mapt_class,
                    primary_fdr = signif(primary_fdr, 2))])
print(h2_per_gwas)
print(breadth)
print(mapt_cpgs[, .N, by = mapt_class])
