#!/usr/bin/env Rscript
# =============================================================================
# Phase 1, step 8: in-house PD GWAS in PPMI and PEG, for the crossed two-sample design
# =============================================================================
#
# Why this step exists
# --------------------
# Two-sample MR needs the exposure (mQTL) and outcome (GWAS) from different people. Besides
# the Nalls GWAS, we replicate with a crossed design using our own cohorts:
#   PEG mQTLs x PPMI GWAS, and PPMI mQTLs x PEG GWAS (never same-cohort pairs).
# These GWAS are small, so expect wide intervals; they test direction, not precision.
#
# Model
# -----
# PLINK2 Firth-penalised logistic regression of PD status on each variant's imputed dosage
# (HRC r1.1, hg19), for variants with MAF >= 0.01 in the analysed sample and imputation
# R2 >= 0.3. Covariates: sex, age, ancestry PCs 1-5 (variance-standardised).
#
# Firth for every variant, not just as a fallback: plink2 falls back to Firth only when the
# ordinary fit fails to converge, so quasi-separated rare variants (e.g. LRRK2 G2019S,
# carried almost only by cases) came out with |log-OR| in the hundreds. Firth gives
# finite, shrunk estimates.
#
# Samples: European-ancestry participants only (ANCESTRY_REF assigned_superpop == EUR), to
# match Nalls and the mQTL instruments.
#   ppmi       : all genotyped PD vs healthy controls; prodromal and SWEDD excluded.
#                Age = ENROLL_AGE; sex from Demographics (PPMI codes 1 = male).
#   ppmi_nogen : as ppmi, but without PD cases enrolled through LRRK2/GBA/SNCA, who were
#                ascertained on genotype.
#   peg        : PEG1 + PEG2 participants with covariates (the methylation study; the full
#                PEG genotype set has no phenotype file locally). PD status from
#                PDstudyDiseaseNumeric; age and Female from the PEG covariate files.
# The individual-level phenotype and covariate files that plink needs are written only
# under results/ (git-ignored).
#
# Output:  results/phase1/inhouse_gwas/{name}.tsv.gz, in the Nalls column format
#          (chromosome, base_pair_location, effect_allele, other_allele, beta = log-OR,
#           standard_error, effect_allele_frequency, p_value, n_cases, n_controls)
# Usage:   Rscript scripts/R/08_inhouse_gwas.R [name ...]   (default: all three)
# =============================================================================

source("scripts/R/phase1_lib.R")
config <- load_config()
command_line_runs <- commandArgs(trailingOnly = TRUE)
gwas_dir <- out_path(config, "inhouse_gwas")
dir.create(gwas_dir, showWarnings = FALSE)

# Inferred super-population per participant, for the EUR restriction.
ancestry <- fread(pdqtl_path(config, "ANCESTRY_REF/ancestry_pcs_all.csv"),
                  select = c("IID", "cohort", "assigned_superpop"))

# PLINK codes a binary phenotype as 1 = control, 2 = case.
PLINK_CONTROL <- 1L
PLINK_CASE <- 2L


# -----------------------------------------------------------------------------
# Phenotype + covariate tables, one row per participant:
#   IID, PD (1/2), MALE (0/1), AGE, PC1-PC5
# -----------------------------------------------------------------------------
build_ppmi <- function(exclude_genetic_enrolment) {
  participant_status <- fread("data/raw/PPMI_covariates/Participant_Status_14Dec2025.csv",
                              colClasses = list(character = "PATNO"))
  demographics <- fread("data/raw/PPMI_covariates/Demographics_14Dec2025.csv", select = c("PATNO", "SEX"),
                        colClasses = list(character = "PATNO"))
  ancestry_pcs <- fread(pdqtl_path(config, "ANCESTRY_REF/covariates/ancestry_pcs_PPMI.csv"))

  participants <- participant_status[COHORT_DEFINITION %in% c("Parkinson's Disease", "Healthy Control")]
  if (exclude_genetic_enrolment) {
    enrolled_on_genotype <- participants$COHORT_DEFINITION == "Parkinson's Disease" &
      (participants$ENRLLRRK2 == 1 | participants$ENRLGBA == 1 | participants$ENRLSNCA == 1)
    participants <- participants[!enrolled_on_genotype]
  }
  participants <- merge(participants, demographics, by = "PATNO")
  participants[, `:=`(IID  = paste0("PPMISI", PATNO),          # genotype IDs are PPMISI<PATNO>
                      PD   = fifelse(COHORT_DEFINITION == "Parkinson's Disease", PLINK_CASE, PLINK_CONTROL),
                      MALE = SEX,
                      AGE  = ENROLL_AGE)]
  participants <- merge(participants[, .(IID, PD, MALE, AGE)],
                        ancestry_pcs[, .(IID, PC1, PC2, PC3, PC4, PC5)], by = "IID")
  eur_ids <- ancestry[cohort == "PPMI" & assigned_superpop == "EUR", IID]
  participants[IID %in% eur_ids]
}

build_peg <- function() {
  # links PEG study IDs to genotype IDs; DUP == "0" drops duplicate genotype samples
  linkage <- fread("data/raw/PEG_WGS/gwas_linkage.csv", colClasses = "character")[DUP == "0"]
  covariates_peg1 <- fread("data/raw/PEG_covariates/covariates_peg1.csv", colClasses = list(character = "ExternalDNACode"))
  covariates_peg2 <- fread("data/raw/PEG_covariates/covariates_peg2.csv", colClasses = list(character = "PEGID"))
  covariates <- unique(rbind(
    covariates_peg1[, .(Pegid = ExternalDNACode, PDn = PDstudyDiseaseNumeric, Female, Age)],
    covariates_peg2[, .(Pegid = PEGID,           PDn = PDstudyDiseaseNumeric, Female, Age)]), by = "Pegid")
  ancestry_pcs <- fread(pdqtl_path(config, "ANCESTRY_REF/covariates/ancestry_pcs_PEG.csv"))

  participants <- merge(covariates, unique(linkage[, .(Pegid, IID = GWAS_ID)], by = "Pegid"), by = "Pegid")
  participants[, `:=`(PD   = PDn + 1L,                         # 0/1 -> PLINK 1/2
                      MALE = 1L - Female,
                      AGE  = Age)]
  participants <- merge(participants[, .(IID, PD, MALE, AGE)],
                        ancestry_pcs[, .(IID, PC1, PC2, PC3, PC4, PC5)], by = "IID")
  participants <- participants[!duplicated(IID)]
  eur_ids <- ancestry[cohort == "PEG" & assigned_superpop == "EUR", IID]
  participants[IID %in% eur_ids]
}

gwas_runs <- list(
  ppmi       = list(pfile = pdqtl_path(config, "PPMI_WGS/post_imputed/ppmi_imputed"),
                    build = function() build_ppmi(exclude_genetic_enrolment = FALSE)),
  ppmi_nogen = list(pfile = pdqtl_path(config, "PPMI_WGS/post_imputed/ppmi_imputed"),
                    build = function() build_ppmi(exclude_genetic_enrolment = TRUE)),
  peg        = list(pfile = pdqtl_path(config, "PEG_WGS/post_imputed/peg_imputed"),
                    build = build_peg))
if (length(command_line_runs)) gwas_runs <- gwas_runs[command_line_runs]


# -----------------------------------------------------------------------------
# Main: one GWAS at a time
# -----------------------------------------------------------------------------
for (run_name in names(gwas_runs)) {
  gwas_run <- gwas_runs[[run_name]]

  # Participants with genotypes and complete covariates
  participants <- gwas_run$build()
  genotyped <- fread(paste0(gwas_run$pfile, ".psam"), colClasses = "character")
  participants <- participants[IID %in% genotyped$IID & complete.cases(participants)]
  n_cases <- participants[PD == PLINK_CASE, .N]
  n_controls <- participants[PD == PLINK_CONTROL, .N]
  logmsg("%s: %d cases, %d controls (EUR, complete covariates)", run_name, n_cases, n_controls)

  # plink input files (FID = IID in these .psam files)
  phenotype_file <- file.path(gwas_dir, paste0(run_name, ".pheno"))
  covariate_file <- file.path(gwas_dir, paste0(run_name, ".covar"))
  fwrite(participants[, .(`#FID` = IID, IID, PD)], phenotype_file, sep = "\t")
  fwrite(participants[, .(`#FID` = IID, IID, MALE, AGE, PC1, PC2, PC3, PC4, PC5)], covariate_file, sep = "\t")

  plink_output_prefix <- file.path(gwas_dir, run_name)
  plink_command <- sprintf(paste(
    "%s --pfile %s --keep %s --pheno %s --pheno-name PD --covar %s --covar-variance-standardize",
    "--extract-if-info 'R2 >= 0.3' --maf 0.01 --glm firth hide-covar cols=+a1freq",
    "--threads 4 --memory 8000 --out %s > %s.plink.log 2>&1"),
    config$clump$plink2, gwas_run$pfile, phenotype_file, phenotype_file, covariate_file,
    plink_output_prefix, plink_output_prefix)

  # plink2 names its output after the model it used. If a finished run is already there
  # (the raw file is deleted below once converted), reuse it instead of refitting.
  plink_result_pattern <- paste0("^", run_name, "\\.PD\\.glm\\.(logistic|logistic\\.hybrid|firth)$")
  if (!length(list.files(gwas_dir, pattern = plink_result_pattern))) {
    start_time <- Sys.time()
    stopifnot(system(plink_command) == 0)
    logmsg("  plink2 done in %.1f min", as.numeric(difftime(Sys.time(), start_time, units = "mins")))
  }
  plink_result_file <- list.files(gwas_dir, pattern = plink_result_pattern, full.names = TRUE)
  stopifnot(length(plink_result_file) == 1)

  # Read plink's results; failed fits are "NA" text in numeric columns.
  results <- fread(plink_result_file, colClasses = list(character = "#CHROM"))
  setnames(results, "#CHROM", "CHROM")
  for (column in c("OR", "LOG(OR)_SE", "P", "A1_FREQ")) {
    set(results, j = column, value = suppressWarnings(as.numeric(results[[column]])))
  }
  n_failed_fits <- results[TEST == "ADD" & !is.finite(`LOG(OR)_SE`), .N]
  results <- results[TEST == "ADD" & is.finite(`LOG(OR)_SE`) & is.finite(OR) & OR > 0]
  logmsg("  dropped %s variants with failed fits (NA)", format(n_failed_fits, big.mark = ","))

  # A1 is the tested (effect) allele; the other allele is whichever of REF/ALT is not A1.
  results[, other := fifelse(A1 == ALT, REF, ALT)]
  nalls_format <- results[, .(chromosome              = CHROM,
                              base_pair_location      = POS,
                              effect_allele           = A1,
                              other_allele            = other,
                              beta                    = log(OR),
                              standard_error          = `LOG(OR)_SE`,
                              effect_allele_frequency = A1_FREQ,
                              p_value                 = P,
                              n_cases                 = n_cases,
                              n_controls              = n_controls)]
  fwrite(nalls_format, file.path(gwas_dir, paste0(run_name, ".tsv.gz")), sep = "\t")
  unlink(plink_result_file)

  # genomic-control lambda: median chi-square over its expected value (1 = no inflation)
  lambda_gc <- median(qchisq(nalls_format$p_value, 1, lower.tail = FALSE), na.rm = TRUE) / qchisq(0.5, 1)
  logmsg("  %s variants written; lambda_GC = %.3f", format(nrow(nalls_format), big.mark = ","), lambda_gc)
}
