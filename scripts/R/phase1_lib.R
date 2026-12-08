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
