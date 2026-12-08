# =============================================================================
# Shared helpers for Phase 1 (two-sample MR: cis-mQTL exposure x PD GWAS outcome)
# =============================================================================
# Every Phase 1 script sources this file from the repo root:
#     source("scripts/R/phase1_lib.R")
#
# Contents
#   1. Configuration and paths     load_config(), pdqtl_path(), out_path()
#   2. Logging                     logmsg()
#   3. Statistics helpers          neglog10p_z(), z_for_p()
#   4. Alleles and harmonisation   complement(), is_palindromic(), read_gwas(), harmonise_gwas()
#   5. Regions needing caution     FLAG_REGIONS, flag_region()
#   6. Intensity call rule         call_intensity_pattern()
#   7. Individual-level mQTL data  read_gz_header(), read_gz_rows(), align_mqtl_samples(),
#                                  fit_regional_mqtl()
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(yaml)
})


# -----------------------------------------------------------------------------
# 1. Configuration and paths
# -----------------------------------------------------------------------------

# Read the (git-ignored) project config and make sure the output directory exists.
load_config <- function(path = "config/config.yaml") {
  if (!file.exists(path)) {
    stop("Missing ", path, " - copy config/config.example.yaml and edit it.")
  }
  config <- yaml::read_yaml(path)
  dir.create(config$out_dir, recursive = TRUE, showWarnings = FALSE)
  config
}

# Path inside the linked PD-QTLs results tree (data/pdqtl), e.g.
# pdqtl_path(cfg, "PEG_MQTL", "mqtl", "peg1_controls", "cis_mqtls.txt.gz").
pdqtl_path <- function(cfg, ...) {
  file.path(cfg$pdqtl, ...)
}

# Path inside this project's Phase 1 output directory. Creates the parent directory, so
# callers can write to the returned path straight away.
out_path <- function(cfg, ...) {
  path <- file.path(cfg$out_dir, ...)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  path
}


# -----------------------------------------------------------------------------
# 2. Logging
# -----------------------------------------------------------------------------

# Print a timestamped, sprintf-formatted message: logmsg("%d CpGs kept", n).
logmsg <- function(...) {
  timestamp <- format(Sys.time(), "%F %T")
  cat(sprintf("[%s] %s\n", timestamp, sprintf(...)))
}


# -----------------------------------------------------------------------------
# 3. Statistics helpers
# -----------------------------------------------------------------------------

# -log10 of the two-sided p-value for a z statistic, computed on the log scale.
# Strong cis-mQTLs often have p < 1e-308, which underflows to 0 as an ordinary double,
# so we never form p itself:  log(p) = log(2) + log(pnorm(-|z|)).
neglog10p_z <- function(z) {
  log_p_one_sided <- pnorm(-abs(z), log.p = TRUE)
  log_p_two_sided <- log_p_one_sided + log(2)
  -log_p_two_sided / log(10)
}

# The |z| that corresponds to a two-sided p-value threshold, e.g. z_for_p(5e-8) = 5.45.
z_for_p <- function(p) {
  qnorm(p / 2, lower.tail = FALSE)
}


# -----------------------------------------------------------------------------
# 4. Alleles and harmonisation
# -----------------------------------------------------------------------------

# Base on the opposite DNA strand: A <-> T, C <-> G (vectorised over strings).
complement <- function(alleles) {
  chartr("ACGT", "TGCA", alleles)
}

# A/T and C/G SNPs look the same on both strands, so the alleles alone cannot tell us
# which strand a study reported.
is_palindromic <- function(allele_1, allele_2) {
  allele_1 == complement(allele_2)
}

# Read a Nalls-format PD GWAS file (its first 8 columns) with standard column names.
# Alleles are uppercased because GCST009324 stores them in lowercase.
read_gwas <- function(gwas_file) {
  gwas <- fread(gwas_file, select = 1:8, colClasses = list(character = "chromosome"))
  setnames(gwas, c("chr", "pos", "ea", "oa", "beta_g", "se_y", "eaf_g", "p_y"))
  gwas[, `:=`(ea = toupper(ea), oa = toupper(oa), pos = as.integer(pos))]
  gwas
}

# Align GWAS effects to the exposure's effect allele (the ALT allele of the mQTL files).
#
# Arguments
#   x  : exposure SNPs with columns snp_id, chr, pos, ref, alt, eaf (= ALT frequency)
#   g  : GWAS rows from read_gwas()
#   ic : config$instruments (uses palindrome_maf_max and eaf_discordance_max)
#
# Returns one row per matched snp_id, with
#   beta_y, eaf_y : the GWAS effect and frequency for the exposure's ALT allele
#   drop          : NA if usable, otherwise the reason ("palindromic_ambiguous",
#                   "eaf_discordant"). Rows are flagged, not removed, so callers can count
#                   the reasons.
# The intermediate columns (pal, match, pri, sgn, maf_x) are kept in the result.
harmonise_gwas <- function(x, g, ic) {
  # Join on position; a position can have several GWAS rows (multiallelic sites).
  matched <- merge(x, g, by = c("chr", "pos"), allow.cartesian = TRUE)
  matched[, pal := is_palindromic(alt, ref)]

  # How the GWAS alleles relate to the exposure's (ALT = effect, REF = other):
  #   aligned / swapped              : same strand, same or opposite effect allele
  #   strand_aligned / strand_swapped: the GWAS reported the opposite strand
  matched[, match := fcase(
    ea == alt & oa == ref,                         "aligned",
    ea == ref & oa == alt,                         "swapped",
    complement(ea) == alt & complement(oa) == ref, "strand_aligned",
    complement(ea) == ref & complement(oa) == alt, "strand_swapped",
    default = "mismatch")]
  matched <- matched[match != "mismatch"]

  # If a position still has several GWAS rows, keep one per SNP: an exact allele match
  # (priority 1) is preferred over a strand-flipped one (priority 2).
  matched[, pri := fifelse(match %in% c("aligned", "swapped"), 1L, 2L)]
  setorder(matched, snp_id, pri)
  matched <- matched[!duplicated(snp_id)]

  # Sign of the GWAS effect relative to the exposure's ALT allele.
  matched[, sgn := fifelse(match %in% c("aligned", "strand_aligned"), 1, -1)]

  # Palindromic SNPs: the alleles cannot tell the strand, so orient them by allele
  # frequency instead. If both frequencies are on the same side of 0.5, the effect alleles
  # are taken to be the same allele.
  matched[pal == TRUE, sgn := fifelse((eaf - 0.5) * (eaf_g - 0.5) > 0, 1, -1)]

  matched[, `:=`(beta_y = sgn * beta_g,
                 eaf_y = fifelse(sgn > 0, eaf_g, 1 - eaf_g))]

  # Flag SNPs whose alignment can't be trusted:
  #   * palindromic with a minor allele frequency too close to 0.5 to orient by frequency;
  #   * exposure and GWAS ALT frequencies too different (likely a mismatch or a different
  #     population).
  matched[, maf_x := pmin(eaf, 1 - eaf)]
  matched[, drop := fcase(
    pal & maf_x >= ic$palindrome_maf_max,          "palindromic_ambiguous",
    abs(eaf - eaf_y) > ic$eaf_discordance_max,     "eaf_discordant",
    default = NA_character_)]
  matched
}


# -----------------------------------------------------------------------------
# 5. Regions needing caution (CLAUDE.md IV assumption 3)
# -----------------------------------------------------------------------------
# Long-range LD and pleiotropy-prone regions, GRCh37, with generous windows: the MAPT
# H1/H2 inversion, HLA, GBA1 and LRRK2. Instruments in these regions are flagged, not
# dropped.
FLAG_REGIONS <- data.table(
  region = c("MAPT_17q21.31", "HLA", "GBA1", "LRRK2"),
  chr    = c("17", "6", "1", "12"),
  start  = c(43400000, 28477797, 154200000, 39600000),
  end    = c(44900000, 33448354, 156200000, 41800000)
)

# Name of the flagged region containing each (chr, pos), or NA if none.
flag_region <- function(chr, pos) {
  region_name <- rep(NA_character_, length(chr))
  for (i in seq_len(nrow(FLAG_REGIONS))) {
    region <- FLAG_REGIONS[i]
    inside <- chr == region$chr & pos >= region$start & pos <= region$end
    region_name[inside] <- region$region
  }
  region_name
}


# -----------------------------------------------------------------------------
# Probe intensity pattern: real methylation change or hybridisation artefact?
# (steps 17, 18, 20)
# -----------------------------------------------------------------------------
# beta = M / (M + U). If only methylation changes, the total M + U stays the same and
# beta moves from b to b + d, so the expected fold changes are
#   methylated   (b + d) / b
#   unmethylated (1 - b - d) / (1 - b)
# At low methylation (b ~ 0.1) U hardly moves: a real 0.01 drop in beta changes M by
# about -10% but U by only +1%. So requiring a significant U change (the first version of
# step 17's rule) under-calls low- and high-beta CpGs. The rule used instead:
#   total significant, M and U significant in opposite directions -> mixed
#   total significant, otherwise                                    -> artefact_like
#   total not significant, beta significant                        -> methylation_like
#   neither                                                         -> unclear
# The expected M and U fold changes are returned next to the observed ones, so a reader
# can check that a "methylation_like" call has the predicted shape.
# Arguments are vectors (one element per probe); folds are per ALT allele; alpha is the
# significance threshold (callers pass a Bonferroni-corrected value).
call_intensity_pattern <- function(mean_beta, beta_effect, beta_p, total_fold, total_p,
                                   methylated_fold, methylated_p, unmethylated_fold, unmethylated_p, alpha) {
  total_significant <- total_p < alpha
  opposite <- methylated_p < alpha & unmethylated_p < alpha &
    sign(log(methylated_fold)) != sign(log(unmethylated_fold))
  data.table(
    expected_methylated_fold   = (mean_beta + beta_effect) / mean_beta,
    expected_unmethylated_fold = (1 - mean_beta - beta_effect) / (1 - mean_beta),
    call = fcase(total_significant & opposite,  "mixed",
                 total_significant,             "artefact_like",
                 beta_p < alpha,                "methylation_like",
                 default =                      "unclear"))
}


# -----------------------------------------------------------------------------
# 7. Individual-level mQTL data (steps 4a, 5, 21)
# -----------------------------------------------------------------------------
# These read the prepared PD-QTLs mQTL inputs (results/{PIPE}/datasets/{cohort}/...)
# and return summary statistics only. Nothing individual-level is written or printed.

# Column names from the first line of a gzipped table.
read_gz_header <- function(table_file, separator) {
  connection <- gzcon(file(table_file, "rb"))
  on.exit(close(connection))
  trimws(strsplit(readLines(connection, n = 1), separator)[[1]])
}

# The header plus the rows whose first field is in `keys`. The filtering is done by awk
# before R reads anything, so only the needed rows of a multi-GB file are loaded.
read_gz_rows <- function(table_file, keys, separator) {
  key_file <- tempfile()
  writeLines(keys, key_file)
  on.exit(unlink(key_file))
  shell_command <- sprintf("zcat %s | awk -F'%s' 'NR==FNR{k[$1]=1; next} FNR==1 || ($1 in k)' %s -",
                           shQuote(table_file), separator, key_file)
  rows <- fread(cmd = shell_command, header = TRUE, sep = separator, colClasses = list(character = 1))
  setnames(rows, read_gz_header(table_file, separator))
  rows
}

# The people analysed in a cohort's mQTL run: methylation AND covariates AND genotypes,
# matched through id_map.csv. Returns the file paths, the aligned ID table, and the
# covariate matrix (people x covariates) in the aligned order.
align_mqtl_samples <- function(config, cohort_name) {
  cohort <- config$cohorts[[cohort_name]]
  dataset_dir <- pdqtl_path(config, cohort$pipeline, "datasets", cohort_name)
  methylation_file <- file.path(dataset_dir, "methylation.csv.gz")
  genotype_file <- pdqtl_path(config, cohort$pipeline, "genotypes", paste0(cohort_name, ".geno.tsv.gz"))

  # covariates.csv: one row per covariate, one column per person
  covariates <- read.csv(file.path(dataset_dir, "covariates.csv"), row.names = 1, check.names = FALSE)
  colnames(covariates) <- sub("^X", "", trimws(colnames(covariates)))

  # id_map.csv links the methylation ID (column 1) to the genotype ID (column 2):
  # PEG: Pegid, GWAS_ID;  PPMI: PATNO, plink_iid
  id_map <- read.csv(file.path(dataset_dir, "id_map.csv"), colClasses = "character")
  methylation_id_column <- names(id_map)[1]
  genotype_id_column <- names(id_map)[2]

  methylation_ids <- read_gz_header(methylation_file, ",")[-1]
  genotype_ids <- read_gz_header(genotype_file, "\t")[-1]
  aligned <- id_map[id_map[[methylation_id_column]] %in% methylation_ids &
                    id_map[[methylation_id_column]] %in% colnames(covariates) &
                    id_map[[genotype_id_column]] %in% genotype_ids, ]
  stopifnot(nrow(covariates) == cohort$n_cov,
            !anyDuplicated(aligned[[methylation_id_column]]),
            !anyDuplicated(aligned[[genotype_id_column]]))

  covariate_matrix <- t(as.matrix(covariates[, aligned[[methylation_id_column]], drop = FALSE]))
  storage.mode(covariate_matrix) <- "double"
  list(cohort = cohort, methylation_file = methylation_file, genotype_file = genotype_file,
       methylation_ids = aligned[[methylation_id_column]], genotype_ids = aligned[[genotype_id_column]],
       n_samples = nrow(aligned), covariates = covariate_matrix)
}

# Untruncated cis-mQTL statistics: every SNP within +-window_bp of each CpG in `cpgs`,
# fitted with exactly the PD-QTLs model (methylation beta-value ~ ALT dosage + covariates,
# MatrixEQTL modelLINEAR) on the same prepared inputs.
#
# Algebra (as MatrixEQTL): residualise methylation y and dosage g on [intercept +
# covariates] (Frisch-Waugh-Lovell), then
#   beta = <g~, y~> / <g~, g~>,  r = cor(g~, y~),  df = n - 2 - n_cov,
#   t = r * sqrt(df / (1 - r^2)),  se = |beta / t|.
#
# The result is validated against the PD-QTLs truncated cis file on the pairs both contain
# (relative difference in t must be < 1e-3). This also catches stale genotype matrices
# (see CLAUDE.md), because a sign or sample-order error breaks the agreement.
# Returns list(statistics = one row per CpG-SNP pair, validation = one-row table).
fit_regional_mqtl <- function(config, cohort_name, cpgs, window_bp = 1e6) {
  samples <- align_mqtl_samples(config, cohort_name)
  pipeline <- samples$cohort$pipeline
  degrees_of_freedom <- samples$n_samples - 2 - samples$cohort$n_cov
  logmsg("  %s: aligned samples %d (config n_samples %d)", cohort_name, samples$n_samples, samples$cohort$n_samples)

  # Residualising on [intercept + covariates]: with Q an orthonormal basis of that design,
  # the residual of any matrix M is M - Q Q'M.
  covariate_basis <- qr.Q(qr(cbind(1, samples$covariates)))
  residualise <- function(matrix_samples_by_variables) {
    matrix_samples_by_variables - covariate_basis %*% crossprod(covariate_basis, matrix_samples_by_variables)
  }

  # --- Methylation of the requested CpGs (samples x CpGs) ----------------------
  methylation_rows <- read_gz_rows(samples$methylation_file, cpgs, ",")
  methylation <- t(as.matrix(methylation_rows[, samples$methylation_ids, with = FALSE]))
  colnames(methylation) <- methylation_rows[[1]]
  stopifnot(!anyNA(methylation))
  methylation_residual <- residualise(methylation)
  logmsg("  CpGs on this array: %d of %d", ncol(methylation), length(cpgs))

  # --- SNPs in each CpG's window ------------------------------------------------
  cpg_windows <- fread(pdqtl_path(config, samples$cohort$probes), colClasses = "character")[cpg_id %in% colnames(methylation)]
  cpg_windows[, `:=`(lo = as.integer(pos) - window_bp, hi = as.integer(pos) + window_bp)]

  snp_positions <- fread(pdqtl_path(config, pipeline, "positions", "snp_positions.csv"), colClasses = "character")
  setnames(snp_positions, 1:3, c("snp_id", "chr", "pos"))
  snp_positions[, pos := as.integer(pos)]
  # PPMI's snp_positions.csv repeats ~2k chr:pos IDs (multiallelic sites). The genotype
  # matrix has one record per position, so one row per ID is all that can be tested.
  snp_positions <- unique(snp_positions, by = "snp_id")

  # every (CpG, SNP) pair with the SNP inside the CpG's window (non-equi join)
  window_pairs <- snp_positions[cpg_windows, on = .(chr, pos >= lo, pos <= hi), nomatch = NULL,
                                .(cpg_id = i.cpg_id, snp_id = x.snp_id, snp_pos = x.pos, cpg_pos = as.integer(i.pos))]
  window_snps <- unique(window_pairs$snp_id)
  logmsg("  window SNPs: %s; SNP-CpG pairs: %s", format(length(window_snps), big.mark = ","),
         format(nrow(window_pairs), big.mark = ","))

  # --- Dosages of the window SNPs (samples x SNPs) ------------------------------
  genotype_rows <- read_gz_rows(samples$genotype_file, window_snps, "\t")
  stopifnot(!anyDuplicated(genotype_rows[[1]]))
  dosage <- as.matrix(genotype_rows[, samples$genotype_ids, with = FALSE])
  rownames(dosage) <- genotype_rows[[1]]
  rm(genotype_rows)
  gc(verbose = FALSE)
  dosage <- t(dosage)

  # missing dosages: impute the SNP's mean (as MatrixEQTL does)
  if (anyNA(dosage)) {
    snp_means <- colMeans(dosage, na.rm = TRUE)
    missing_cells <- which(is.na(dosage), arr.ind = TRUE)
    dosage[missing_cells] <- snp_means[missing_cells[, 2]]
  }
  alt_allele_frequency <- colMeans(dosage) / 2
  dosage_residual <- residualise(dosage)
  dosage_sum_of_squares <- colSums(dosage_residual^2)

  # --- Association statistics, CpG by CpG ----------------------------------------
  pair_statistics <- window_pairs[snp_id %in% colnames(dosage)][, {
    snp_columns <- match(snp_id, colnames(dosage))
    y <- methylation_residual[, cpg_id[1]]
    cross_product <- as.vector(crossprod(dosage_residual[, snp_columns, drop = FALSE], y))
    beta <- cross_product / dosage_sum_of_squares[snp_columns]
    correlation <- cross_product / sqrt(dosage_sum_of_squares[snp_columns] * sum(y^2))
    t_statistic <- correlation * sqrt(degrees_of_freedom / (1 - correlation^2))
    .(snp_id,
      dist_bp = snp_pos - cpg_pos,
      beta    = beta,
      se      = abs(beta / t_statistic),
      t       = t_statistic,
      p       = 2 * pt(-abs(t_statistic), degrees_of_freedom),
      eaf     = alt_allele_frequency[snp_columns])
  }, by = cpg_id]
  # monomorphic SNPs give t = NaN
  pair_statistics <- pair_statistics[is.finite(t)]
  pair_statistics[, `:=`(cohort = cohort_name, n = samples$n_samples)]

  # --- Validate against the PD-QTLs cis file on the pairs both contain ------------
  cis_file <- pdqtl_path(config, pipeline, "mqtl", cohort_name, "cis_mqtls.txt.gz")
  cpg_key_file <- tempfile()
  writeLines(colnames(methylation), cpg_key_file)
  cis <- fread(cmd = sprintf("zcat %s | awk -F'\\t' 'NR==FNR{k[$1]=1; next} FNR==1 || ($2 in k)' %s -",
                             shQuote(cis_file), cpg_key_file),
               colClasses = list(character = 1:2))
  unlink(cpg_key_file)
  cis[, SNP := sub(":[ACGT]+:[ACGT]+$", "", SNP)]
  shared <- merge(pair_statistics, cis, by.x = c("cpg_id", "snp_id"), by.y = c("gene", "SNP"), suffixes = c("", ".cis"))
  validation <- data.table(
    cohort            = cohort_name,
    n                 = samples$n_samples,
    shared_pairs      = nrow(shared),
    cor_beta          = cor(shared$beta, shared$beta.cis),
    max_abs_diff_beta = max(abs(shared$beta - shared$beta.cis)),
    cor_t             = cor(shared$t, shared$`t-stat`),
    max_rel_diff_t    = max(abs(shared$t / shared$`t-stat` - 1)))
  print(validation)
  stopifnot(nrow(shared) > 0, validation$max_rel_diff_t < 1e-3)

  list(statistics = pair_statistics, validation = validation)
}
