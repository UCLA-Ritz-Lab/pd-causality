#!/usr/bin/env Rscript
# =============================================================================
# Phase 1, step 20: the step 17-18 probe checks repeated in PEG's raw 450K arrays
# =============================================================================
#
# Why this step exists
# --------------------
# Steps 17-18 used only PPMI IDATs. They found that the FDFT1 TSS probe behaves like a
# hybridisation artefact, and that the FDFT1 gene-body CpG that carried the signal in PEG1
# controls (-0.022 per allele, processed minfi beta) shows a much smaller effect in PPMI
# raw intensities (-0.001 in controls, -0.005 in everyone). Step 19 put the PEG cases
# in between (-0.013). With PEG's own IDATs (shared by the PEG team, 2026-12-08) we can ask:
#   1. Does the TSS probe show the same artefact pattern in PEG (450K)?
#   2. Does the gene-body CpG's mQTL appear in PEG's RAW intensities at the size seen in
#      the processed data? If raw and processed disagree, the PEG effect came from
#      processing (normalisation, batch), not the array signal.
#   3. Does it survive adjustment for technical variation (the PEG team's control-probe
#      PCs) on top of the mQTL covariates?
#   4. Does the raw-intensity pattern (methylated vs unmethylated signal) look like
#      methylation?
#
# Probes: step 17's targets (probe-SNP-flagged hits) and its clean neighbours, where they
# are on the 450K array.
# Samples: participants in the PEG mQTL datasets (peg1_controls, peg1_cases, peg2_cases),
# linked Pegid -> ExternalDNACode -> array (SampleSheetBig.csv). PEG2 is reported but
# flagged: that dataset hasn't been verified (CLAUDE.md).
# Dosages: read directly from the imputed PEG pfile (not the local genotype matrices,
# which may be stale; see CLAUDE.md), recoded to ALT.
#
# Intensities are handled as in steps 17-18: per-array median normalisation by probe type
# and colour; Type I A = unmethylated, B = methylated; Type II red = unmethylated, green =
# methylated; detection p from negative controls (minfi-style).
#
# Models (per cohort, beta per ALT allele):
#   raw_beta            raw-intensity beta ~ g + mQTL covariates (sex, age, 6 cell types, 5 PCs)
#   raw_beta_ctrl_pcs   the same + control-probe PC1, PC2 (technical variation)
#   processed_beta      processed beta (PD-QTLs mQTL input) ~ g + mQTL covariates, same people
# and, pooling all PEG arrays with genotypes (unadjusted, as step 17):
#   intensity_*         log2 total / methylated / unmethylated signal and beta
# For the targets, the step 17 call is repeated with the probe SNP.
#
# Output (results/phase1/probe_artefact/):
#   peg_probe_qc.tsv         one row per probe: design, detection rate, bead count,
#                            correlation of raw and processed beta
#   peg_first_stage.tsv      one row per (probe, SNP, cohort, model) or pooled intensity measure
#   peg_intensity_calls.tsv  intensity-pattern call per probe and SNP (targets: probe SNP;
#                            clean neighbours: both instruments), from PEG arrays
# Summary statistics only. Individual-level data are read locally and never written.
# Usage:   Rscript scripts/R/20_peg_idat_check.R
# =============================================================================

source("scripts/R/phase1_lib.R")
suppressPackageStartupMessages({
  library(illuminaio)
  library(minfi)
  library(IlluminaHumanMethylation450kmanifest)
  library(parallel)
})
config <- load_config()

PEG_RAW_DIR <- "data/raw/PEG_450K/PEG_Methylation/PEG_blood_raw/idat"
SAMPLE_SHEET <- file.path(PEG_RAW_DIR, "SampleSheetBig.csv")
CONTROL_PCS <- "data/raw/PEG_450K/PEG_Methylation/control_probes/covariates.pca.Rdata"
PEG_PFILE <- "data/pdqtl/PEG_WGS/post_imputed/peg_imputed"
PEG_COHORTS <- c("peg1_controls", "peg1_cases", "peg2_cases")
DETECTION_P <- 0.01
# Forked workers copy whatever of the parent's memory R touches: keep the parent small
N_CORES <- 4

output_dir <- out_path(config, "probe_artefact")


# -----------------------------------------------------------------------------
# Probes and SNPs: step 17 targets (probe SNP, instrument) and clean neighbours
# (target's instrument, neighbour's own lead SNP)
# -----------------------------------------------------------------------------
step17 <- fread(out_path(config, "probe_artefact", "intensity.tsv"), colClasses = list(character = "snp_id"))
target_snps <- unique(step17[, .(gene, cpg_id, snp_role, snp_id)])
clean <- unique(fread(out_path(config, "probe_artefact", "clean_neighbours.tsv"), colClasses = list(character = "lead_snp"))[
  , .(gene, target_cpg, neighbour_cpg, lead_snp)])
neighbour_snps <- rbind(
  merge(clean, target_snps[snp_role == "iv_snp", .(target_cpg = cpg_id, snp_id)], by = "target_cpg")[
    , .(gene, cpg_id = neighbour_cpg, snp_role = "iv_snp", snp_id)],
  clean[, .(gene, cpg_id = neighbour_cpg, snp_role = "lead_snp", snp_id = lead_snp)])
probe_snp_pairs <- unique(rbind(target_snps[, role := "target"], neighbour_snps[, role := "clean_neighbour"]))
logmsg("probes: %d targets, %d clean neighbours", uniqueN(target_snps$cpg_id), uniqueN(neighbour_snps$cpg_id))


# -----------------------------------------------------------------------------
# 450K manifest: addresses, normalisation sets, negative controls
# -----------------------------------------------------------------------------
type_one <- as.data.frame(getProbeInfo(IlluminaHumanMethylation450kmanifest, type = "I"))
type_two <- as.data.frame(getProbeInfo(IlluminaHumanMethylation450kmanifest, type = "II"))
wanted <- unique(probe_snp_pairs$cpg_id)
probe_addresses <- rbind(
  data.table(type_one[type_one$Name %in% wanted, c("Name", "AddressA", "AddressB", "Color")], type = "I"),
  data.table(type_two[type_two$Name %in% wanted, c("Name", "AddressA")], AddressB = NA_character_, Color = NA_character_, type = "II"))
setnames(probe_addresses, "Name", "cpg_id")
if (length(setdiff(wanted, probe_addresses$cpg_id)))
  logmsg("not on 450K (skipped): %s", paste(setdiff(wanted, probe_addresses$cpg_id), collapse = ", "))
type_one_red <- c(type_one$AddressA[type_one$Color == "Red"], type_one$AddressB[type_one$Color == "Red"])
type_one_green <- c(type_one$AddressA[type_one$Color == "Grn"], type_one$AddressB[type_one$Color == "Grn"])
type_two_all <- type_two$AddressA
controls <- as.data.frame(getProbeInfo(IlluminaHumanMethylation450kmanifest, type = "Control"))
negative_addresses <- controls$Address[controls$Type == "NEGATIVE"]
rm(type_one, type_two, controls)


# -----------------------------------------------------------------------------
# Samples: mQTL participants -> arrays; covariates; control-probe PCs
# -----------------------------------------------------------------------------
# Basename holds the original lab's Windows paths; SampleName is the plain "<slide>_<array>"
sample_sheet <- fread(SAMPLE_SHEET, colClasses = "character", select = c("ExternalDNACode", "SampleName", "Slide"))
setnames(sample_sheet, "SampleName", "Basename")
sample_sheet[, idat_prefix := file.path(PEG_RAW_DIR, Slide, Basename)]
sample_sheet <- sample_sheet[file.exists(paste0(idat_prefix, "_Red.idat")) & file.exists(paste0(idat_prefix, "_Grn.idat"))]

control_pc_env <- new.env()
load(CONTROL_PCS, envir = control_pc_env)
control_pcs <- as.data.table(control_pc_env$covariates.pca)[, .(Basename = SampleName, ctrl_PC1 = PC1, ctrl_PC2 = PC2)]

read_cohort_samples <- function(cohort_name) {
  dataset_dir <- pdqtl_path(config, "PEG_MQTL", "datasets", cohort_name)
  id_map <- fread(file.path(dataset_dir, "id_map.csv"), colClasses = "character")
  covariates <- read.csv(file.path(dataset_dir, "covariates.csv"), row.names = 1, check.names = FALSE)
  colnames(covariates) <- sub("^X", "", trimws(colnames(covariates)))
  stopifnot(nrow(covariates) == config$cohorts[[cohort_name]]$n_cov)
  covariates <- data.table(Pegid = colnames(covariates), t(as.matrix(covariates)))
  samples <- merge(id_map, covariates, by = "Pegid")
  samples[, cohort := cohort_name]
  samples
}
cohort_samples <- rbindlist(lapply(PEG_COHORTS, read_cohort_samples), fill = TRUE)
covariate_names <- setdiff(names(cohort_samples), c("Pegid", "GWAS_ID", "cohort"))

# One array per participant: duplicates (re-run arrays) keep the first listed
arrays <- sample_sheet[ExternalDNACode %in% cohort_samples$Pegid]
logmsg("participants with more than one array (first kept): %d", sum(duplicated(arrays$ExternalDNACode)))
arrays <- arrays[!duplicated(ExternalDNACode)]
cohort_samples <- merge(cohort_samples, arrays[, .(Pegid = ExternalDNACode, Basename, idat_prefix)], by = "Pegid")
cohort_samples <- merge(cohort_samples, control_pcs, by = "Basename", all.x = TRUE)
logmsg("mQTL participants with an array: %s",
       paste(sprintf("%s %d", names(table(cohort_samples$cohort)), table(cohort_samples$cohort)), collapse = ", "))


# -----------------------------------------------------------------------------
# ALT dosages from the imputed pfile
# -----------------------------------------------------------------------------
snp_list_file <- tempfile()
writeLines(unique(probe_snp_pairs$snp_id), snp_list_file)
plink_prefix <- tempfile()
stopifnot(system(sprintf("%s --pfile %s --extract %s --export A --out %s --threads 2 > /dev/null 2>&1",
                         config$clump$plink2, PEG_PFILE, snp_list_file, plink_prefix)) == 0)
raw <- fread(paste0(plink_prefix, ".raw"))
peg_variants <- fread(cmd = sprintf("awk -F'\\t' 'NR==FNR{k[$1]=1; next} ($3 in k)' %s %s.pvar | cut -f1-5", snp_list_file, PEG_PFILE),
                      header = FALSE, colClasses = list(character = c("V1", "V3")))
setnames(peg_variants, c("chr", "pos", "snp_id", "ref", "alt"))
stopifnot(!anyDuplicated(peg_variants$snp_id))
# plink2 --export A names each column after the counted allele, which may be REF: recode to ALT
dosage <- data.table(GWAS_ID = raw$IID)
for (dosage_column in grep(":", names(raw), value = TRUE)) {
  this_snp <- sub("_[ACGT]+$", "", dosage_column)
  counted_allele <- sub(".*_", "", dosage_column)
  alt_allele <- peg_variants$alt[peg_variants$snp_id == this_snp]
  dosage[, (this_snp) := if (counted_allele == alt_allele) raw[[dosage_column]] else 2 - raw[[dosage_column]]]
}
rm(raw)
cohort_samples <- merge(cohort_samples, dosage, by = "GWAS_ID")
logmsg("with genotypes: %s",
       paste(sprintf("%s %d", names(table(cohort_samples$cohort)), table(cohort_samples$cohort)), collapse = ", "))


# -----------------------------------------------------------------------------
# Processed beta (the PD-QTLs mQTL input) for the same probes
# -----------------------------------------------------------------------------
read_processed <- function(cohort_name) {
  methylation_file <- pdqtl_path(config, "PEG_MQTL", "datasets", cohort_name, "methylation.csv.gz")
  key_file <- tempfile()
  writeLines(probe_addresses$cpg_id, key_file)
  rows <- fread(cmd = sprintf("zcat %s | awk -F',' 'NR==FNR{k[$1]=1; next} FNR==1 || ($1 in k)' %s -", shQuote(methylation_file), key_file),
                header = TRUE)
  setnames(rows, 1, "cpg_id")
  long <- melt(rows, id.vars = "cpg_id", variable.name = "Pegid", value.name = "processed_beta", variable.factor = FALSE)
  long[, Pegid := sub("^X", "", trimws(Pegid))]
  long
}
processed <- rbindlist(lapply(PEG_COHORTS, read_processed))


# -----------------------------------------------------------------------------
# Intensities, detection p and bead counts from each array
# -----------------------------------------------------------------------------
read_array <- function(idat_prefix) {
  red <- readIDAT(paste0(idat_prefix, "_Red.idat"))$Quants
  green <- readIDAT(paste0(idat_prefix, "_Grn.idat"))$Quants
  red_mean <- setNames(red[, "Mean"], rownames(red))
  green_mean <- setNames(green[, "Mean"], rownames(green))
  beads <- setNames(red[, "NBeads"], rownames(red))
  medians <- c(I_Red = median(red_mean[type_one_red], na.rm = TRUE),
               I_Grn = median(green_mean[type_one_green], na.rm = TRUE),
               II_Red = median(red_mean[type_two_all], na.rm = TRUE),
               II_Grn = median(green_mean[type_two_all], na.rm = TRUE))
  red_background <- c(mu = median(red_mean[negative_addresses], na.rm = TRUE), sd = mad(red_mean[negative_addresses], na.rm = TRUE))
  green_background <- c(mu = median(green_mean[negative_addresses], na.rm = TRUE), sd = mad(green_mean[negative_addresses], na.rm = TRUE))
  rbindlist(lapply(seq_len(nrow(probe_addresses)), function(i) {
    probe <- probe_addresses[i]
    if (probe$type == "I") {
      # Type I: two probes read in one colour; A = unmethylated, B = methylated
      channel <- if (probe$Color == "Red") red_mean else green_mean
      background <- if (probe$Color == "Red") red_background else green_background
      raw_u <- channel[[probe$AddressA]]
      raw_m <- channel[[probe$AddressB]]
      detection <- pnorm(raw_u + raw_m, 2 * background[["mu"]], sqrt(2) * background[["sd"]], lower.tail = FALSE)
      normaliser <- medians[[paste0("I_", probe$Color)]]
      unmethylated <- raw_u / normaliser
      methylated <- raw_m / normaliser
      bead_count <- min(beads[[probe$AddressA]], beads[[probe$AddressB]])
    } else {
      # Type II: one probe; green = methylated, red = unmethylated
      raw_u <- red_mean[[probe$AddressA]]
      raw_m <- green_mean[[probe$AddressA]]
      detection <- pnorm(raw_u + raw_m, red_background[["mu"]] + green_background[["mu"]],
                         sqrt(red_background[["sd"]]^2 + green_background[["sd"]]^2), lower.tail = FALSE)
      unmethylated <- raw_u / medians[["II_Red"]]
      methylated <- raw_m / medians[["II_Grn"]]
      bead_count <- beads[[probe$AddressA]]
    }
    data.table(cpg_id = probe$cpg_id, methylated = methylated, unmethylated = unmethylated,
               detection_p = detection, bead_count = bead_count)
  }))
}

array_prefixes <- cohort_samples$idat_prefix
invisible(gc())
intensities <- rbindlist(mclapply(seq_along(array_prefixes), function(i)
  read_array(array_prefixes[i])[, idat_prefix := array_prefixes[i]], mc.cores = N_CORES))
intensities[, `:=`(total = methylated + unmethylated, beta = methylated / (methylated + unmethylated))]
intensities <- merge(intensities, cohort_samples, by = "idat_prefix")
intensities <- merge(intensities, processed, by = c("cpg_id", "Pegid"), all.x = TRUE)
unusable <- intensities[!(methylated > 0 & unmethylated > 0), .N, by = cpg_id]
if (nrow(unusable)) logmsg("arrays with a zero intensity (dropped): %s", paste(sprintf("%s %d", unusable$cpg_id, unusable$N), collapse = ", "))
intensities <- intensities[methylated > 0 & unmethylated > 0]


# -----------------------------------------------------------------------------
# QC: design, detection, and agreement of raw and processed beta
# -----------------------------------------------------------------------------
probe_qc <- intensities[, .(n_arrays = .N, detection_rate = mean(detection_p < DETECTION_P),
                            median_bead_count = median(bead_count), median_raw_beta = median(beta),
                            median_processed_beta = median(processed_beta, na.rm = TRUE),
                            cor_raw_processed = if (sum(!is.na(processed_beta)) > 10) cor(beta, processed_beta, use = "complete.obs") else NA_real_),
                        by = cpg_id]
probe_qc <- merge(unique(probe_snp_pairs[, .(cpg_id, gene, role)]), merge(probe_addresses[, .(cpg_id, type)], probe_qc, by = "cpg_id"), by = "cpg_id")
fwrite(probe_qc, file.path(output_dir, "peg_probe_qc.tsv"), sep = "\t")
print(probe_qc)


# -----------------------------------------------------------------------------
# First stage per cohort (raw, raw + control PCs, processed) and pooled intensity pattern
# -----------------------------------------------------------------------------
fit_row <- function(formula, data, ...) {
  fit <- lm(formula, data = data)
  coefficients <- summary(fit)$coefficients
  data.table(..., n = nobs(fit), effect_per_alt = coefficients["g", "Estimate"],
             se = coefficients["g", "Std. Error"], p = coefficients["g", "Pr(>|t|)"])
}
adjust <- paste(sprintf("`%s`", covariate_names), collapse = " + ")

first_stage_rows <- list()
for (i in seq_len(nrow(probe_snp_pairs))) {
  this <- probe_snp_pairs[i]
  if (!this$cpg_id %in% intensities$cpg_id || !this$snp_id %in% names(intensities)) next
  probe_data <- intensities[cpg_id == this$cpg_id]
  probe_data[, g := get(this$snp_id)]
  label <- list(gene = this$gene, cpg_id = this$cpg_id, role = this$role, snp_role = this$snp_role, snp_id = this$snp_id)
  for (cohort_name in PEG_COHORTS) {
    cohort_data <- probe_data[cohort == cohort_name]
    cohort_adjust <- paste(sprintf("`%s`", covariate_names[sapply(covariate_names, function(v) uniqueN(cohort_data[[v]]) > 1)]), collapse = " + ")
    first_stage_rows[[length(first_stage_rows) + 1]] <- do.call(fit_row, c(list(as.formula(paste("beta ~ g +", cohort_adjust)), cohort_data),
                                                                          label, list(cohort = cohort_name, analysis = "raw_beta")))
    first_stage_rows[[length(first_stage_rows) + 1]] <- do.call(fit_row, c(list(as.formula(paste("beta ~ g + ctrl_PC1 + ctrl_PC2 +", cohort_adjust)), cohort_data),
                                                                          label, list(cohort = cohort_name, analysis = "raw_beta_ctrl_pcs")))
    if (any(!is.na(cohort_data$processed_beta)))
      first_stage_rows[[length(first_stage_rows) + 1]] <- do.call(fit_row, c(list(as.formula(paste("processed_beta ~ g +", cohort_adjust)), cohort_data),
                                                                            label, list(cohort = cohort_name, analysis = "processed_beta")))
  }
  for (measure in c("beta", "log2_total", "log2_methylated", "log2_unmethylated")) {
    probe_data[, y := switch(measure, beta = beta, log2_total = log2(total),
                             log2_methylated = log2(methylated), log2_unmethylated = log2(unmethylated))]
    first_stage_rows[[length(first_stage_rows) + 1]] <- do.call(fit_row, c(list(y ~ g, probe_data), label,
                                                                          list(cohort = "all_peg", analysis = paste0("intensity_", measure))))
  }
}
first_stage <- rbindlist(first_stage_rows)
first_stage[grepl("^intensity_log2", analysis), fold_change_per_alt := 2^effect_per_alt]
fwrite(first_stage, file.path(output_dir, "peg_first_stage.tsv"), sep = "\t")


# -----------------------------------------------------------------------------
# Intensity-pattern call (call_intensity_pattern, phase1_lib.R) for every probe: targets
# with their probe SNP, clean neighbours with each instrument. Bonferroni over targets.
# -----------------------------------------------------------------------------
mean_beta <- intensities[, .(mean_beta = mean(beta)), by = cpg_id]
call_rows <- first_stage[cohort == "all_peg" & ((role == "target" & snp_role == "probe_snp") | role == "clean_neighbour")]
bonferroni_alpha <- 0.05 / uniqueN(call_rows[role == "target", cpg_id])
intensity_calls <- call_rows[, {
  total <- .SD[analysis == "intensity_log2_total"]
  m <- .SD[analysis == "intensity_log2_methylated"]
  u <- .SD[analysis == "intensity_log2_unmethylated"]
  b <- .SD[analysis == "intensity_beta"]
  .(n = total$n, beta_per_alt = b$effect_per_alt, beta_p = b$p,
    total_fold_change = total$fold_change_per_alt, total_p = total$p,
    methylated_fold_change = m$fold_change_per_alt, methylated_p = m$p,
    unmethylated_fold_change = u$fold_change_per_alt, unmethylated_p = u$p)
}, by = .(gene, cpg_id, role, snp_role, snp_id)]
intensity_calls <- merge(intensity_calls, mean_beta, by = "cpg_id")
intensity_calls <- cbind(intensity_calls, intensity_calls[, call_intensity_pattern(
  mean_beta, beta_per_alt, beta_p, total_fold_change, total_p,
  methylated_fold_change, methylated_p, unmethylated_fold_change, unmethylated_p, bonferroni_alpha)])
fwrite(intensity_calls, file.path(output_dir, "peg_intensity_calls.tsv"), sep = "\t")
print(intensity_calls[, .(gene, cpg_id, role, snp_role, n, beta = signif(beta_per_alt, 2), total = round(total_fold_change, 3),
                          m = round(methylated_fold_change, 3), m_exp = round(expected_methylated_fold, 3),
                          u = round(unmethylated_fold_change, 3), u_exp = round(expected_unmethylated_fold, 3), call)])
print(first_stage[role == "clean_neighbour", .(gene, cpg_id, snp_role, cohort, analysis, n,
                                               effect = signif(effect_per_alt, 3), se = signif(se, 2), p = signif(p, 3),
                                               fold = round(fold_change_per_alt, 3))], nrows = 200)
logmsg("done")
