#!/usr/bin/env Rscript
# =============================================================================
# Phase 1, step 18: do the clean neighbouring CpGs from step 17 replicate in PPMI?
# =============================================================================
#
# Why this step exists
# --------------------
# Step 17 called the FDFT1 TSS probe an artefact using PPMI intensities, then rescued
# FDFT1 through a probe-clean CpG in the gene body whose mQTL was seen only in PEG1
# controls. PPMI's processed beta matrix doesn't contain that CpG, so it had no PPMI
# result. The probe is still on every PPMI EPIC array, though: the raw IDATs hold all
# probes, whatever the downstream QC removed. This step reads it from the IDATs.
#
# For every clean neighbour in step 17's clean_neighbours.tsv it reports:
#   1. Why PPMI's QC removed it. The PPMI pipeline drops probes in SeSAMe's EPIC mask
#      (Zhou et al. 2017) and probes failing detection in > 10% of samples. We list the
#      mask categories, the European (PPMI imputed) frequency of every SNP within
#      SNP_WINDOW_BP of the CpG, and the detection rate (minfi-style detection p from
#      negative-control probes, p < 0.01) and median bead count across arrays.
#   2. Whether the probe sequence and design are the same on 450K (PEG) and EPIC (PPMI),
#      for the neighbour and its target, so that results carry across platforms.
#   3. The first stage in PPMI: beta from raw intensities (median-normalised as in step
#      17) regressed on ALT dosage of (a) the target's instrument and (b) the neighbour's
#      own lead mQTL SNP from step 17. Models:
#        controls              beta ~ g + mQTL covariates (age, 5 cell types, 5 PCs)
#        controls_and_cases    beta ~ g + case + mQTL covariates
#        case_interaction      beta ~ g * case + covariates (does the first stage differ
#                              by case status? CLAUDE.md IV assumption 6)
#      Only participants in the PPMI mQTL datasets (baseline methylation, covariates and
#      genotypes) are used, so the samples match the PPMI mQTL analysis.
#   4. The intensity pattern (as step 17): log2 total, methylated and unmethylated signal
#      per ALT allele, all baseline arrays with genotypes. Real methylation moves M and U
#      in opposite directions with a flat total.
#
# Caveat: raw-intensity beta is not SeSAMe-normalised (no dye-bias or background
# correction), so effect sizes are close to, but not identical with, the PEG beta scale.
#
# Output (results/phase1/probe_artefact/):
#   ppmi_neighbour_qc.tsv          one row per probe: mask categories, nearby SNPs,
#                                  detection rate, bead count, 450K/EPIC design match
#   ppmi_neighbour_first_stage.tsv one row per (neighbour, SNP, model or measure)
#   ppmi_neighbour_intensity_calls.tsv  intensity-pattern call per (neighbour, SNP)
# Summary statistics only. Individual-level data are read locally and never written.
# Usage:   Rscript scripts/R/18_clean_neighbour_ppmi.R
# =============================================================================

source("scripts/R/phase1_lib.R")
suppressPackageStartupMessages({
  library(illuminaio)
  library(minfi)
  library(IlluminaHumanMethylationEPICmanifest)
  library(IlluminaHumanMethylation450kmanifest)
  library(sesameData)
  library(parallel)
})
config <- load_config()

IDAT_DIR <- "data/raw/PPMI_GCP/idats"
PPMI_PFILE <- "data/pdqtl/PPMI_WGS/post_imputed/ppmi_imputed"
SNP_WINDOW_BP <- 10          # SeSAMe's snp5 mask looks 5 bp from the probe's 3' end
DETECTION_P <- 0.01
# Forked workers copy whatever of the parent's memory R touches, so keep the parent small
# before reading arrays (8 workers with the full .pvar loaded hit 25 GB and were OOM-killed)
N_CORES <- 4

output_dir <- out_path(config, "probe_artefact")


# -----------------------------------------------------------------------------
# Probes to read: step 17's clean neighbours and their targets
# -----------------------------------------------------------------------------
clean <- unique(fread(out_path(config, "probe_artefact", "clean_neighbours.tsv"),
                      colClasses = list(character = "lead_snp"))[
  , .(gene, target_cpg, neighbour_cpg, distance_bp, peg_iv_beta = iv_beta, peg_iv_p = iv_p, cohort, lead_snp)])
target_instruments <- unique(fread(out_path(config, "probe_artefact", "intensity.tsv"),
                                   colClasses = list(character = "snp_id"))[snp_role == "iv_snp", .(target_cpg = cpg_id, iv_snp = snp_id)])
clean <- merge(clean, target_instruments, by = "target_cpg")
target_positions <- fread(out_path(config, "tables", "primary_hits.tsv"), select = c("cpg_id", "cpg_chr", "cpg_pos"),
                          colClasses = list(character = "cpg_chr"))
clean <- merge(clean, target_positions[, .(target_cpg = cpg_id, chr = cpg_chr, target_pos = cpg_pos)], by = "target_cpg")
clean[, neighbour_pos := target_pos + distance_bp]
logmsg("clean neighbours: %s", paste(clean$neighbour_cpg, collapse = ", "))
probes_to_read <- unique(c(clean$neighbour_cpg, clean$target_cpg))


# -----------------------------------------------------------------------------
# 1-2. Manifest: addresses, and 450K vs EPIC design
# -----------------------------------------------------------------------------
probe_table <- function(manifest, platform) {
  type_one <- as.data.frame(getProbeInfo(manifest, type = "I"))
  type_two <- as.data.frame(getProbeInfo(manifest, type = "II"))
  rbind(
    data.table(type_one[type_one$Name %in% probes_to_read, c("Name", "AddressA", "AddressB", "Color", "ProbeSeqA", "ProbeSeqB")], type = "I"),
    data.table(type_two[type_two$Name %in% probes_to_read, c("Name", "AddressA", "ProbeSeqA")],
               AddressB = NA_character_, Color = NA_character_, ProbeSeqB = NA_character_, type = "II"))[, platform := platform]
}
epic_probes <- probe_table(IlluminaHumanMethylationEPICmanifest, "EPIC")
hm450_probes <- probe_table(IlluminaHumanMethylation450kmanifest, "450K")
design_match <- merge(epic_probes[, .(cpg_id = Name, epic_type = type, epic_seq = ProbeSeqA)],
                      hm450_probes[, .(cpg_id = Name, hm450_type = type, hm450_seq = ProbeSeqA)], by = "cpg_id", all = TRUE)
design_match[, same_design := epic_type == hm450_type & epic_seq == hm450_seq]
probe_addresses <- epic_probes[, .(cpg_id = Name, AddressA, AddressB, Color, type)]

# Normalisation sets (as step 17) and negative controls for detection p
epic_type_one <- as.data.frame(getProbeInfo(IlluminaHumanMethylationEPICmanifest, type = "I"))
epic_type_two <- as.data.frame(getProbeInfo(IlluminaHumanMethylationEPICmanifest, type = "II"))
type_one_red <- c(epic_type_one$AddressA[epic_type_one$Color == "Red"], epic_type_one$AddressB[epic_type_one$Color == "Red"])
type_one_green <- c(epic_type_one$AddressA[epic_type_one$Color == "Grn"], epic_type_one$AddressB[epic_type_one$Color == "Grn"])
type_two_all <- epic_type_two$AddressA
controls <- as.data.frame(getProbeInfo(IlluminaHumanMethylationEPICmanifest, type = "Control"))
negative_addresses <- controls$Address[controls$Type == "NEGATIVE"]


# -----------------------------------------------------------------------------
# 1. SeSAMe mask categories
# -----------------------------------------------------------------------------
mask_lists <- sesameDataGet("KYCG.EPIC.Mask.20220123")
mask_categories <- rbindlist(lapply(probes_to_read, function(cpg) {
  categories <- names(mask_lists)[vapply(mask_lists, function(ids) cpg %in% ids, logical(1))]
  data.table(cpg_id = cpg, sesame_mask = if (length(categories)) paste(categories, collapse = ";") else "none")
}))


# -----------------------------------------------------------------------------
# 1. European frequency of SNPs near each CpG (PPMI imputed)
# -----------------------------------------------------------------------------
probe_positions <- unique(rbind(clean[, .(cpg_id = neighbour_cpg, chr, pos = neighbour_pos)],
                                clean[, .(cpg_id = target_cpg, chr, pos = target_pos)]))
nearby_snps <- rbindlist(lapply(seq_len(nrow(probe_positions)), function(i) {
  this <- probe_positions[i]
  prefix <- tempfile()
  system(sprintf("%s --pfile %s --chr %s --from-bp %d --to-bp %d --freq --out %s --threads 2 > /dev/null 2>&1",
                 config$clump$plink2, PPMI_PFILE, this$chr, this$pos - SNP_WINDOW_BP, this$pos + SNP_WINDOW_BP, prefix))
  frequency_file <- paste0(prefix, ".afreq")
  if (!file.exists(frequency_file)) return(data.table(cpg_id = this$cpg_id, snps_within_window = "none"))
  frequencies <- fread(frequency_file, colClasses = list(character = "ID"))
  if (nrow(frequencies) == 0) return(data.table(cpg_id = this$cpg_id, snps_within_window = "none"))
  data.table(cpg_id = this$cpg_id,
             snps_within_window = paste(sprintf("%s (%+d bp, MAF %.4f)", frequencies$ID,
                                                as.integer(sub(".*:", "", frequencies$ID)) - this$pos,
                                                pmin(frequencies$ALT_FREQS, 1 - frequencies$ALT_FREQS)), collapse = "; "))
}))


# -----------------------------------------------------------------------------
# Samples: baseline arrays, ALT dosages, mQTL covariates and case status
# -----------------------------------------------------------------------------
sample_sheets <- rbindlist(lapply(list.files(IDAT_DIR, pattern = "^sample_sheet\\.csv$", recursive = TRUE, full.names = TRUE),
                                  fread, colClasses = "character"))
baseline_arrays <- sample_sheets[grepl("_BL$", Sample_Group)][!duplicated(Sample_Name)]
baseline_arrays[, idat_prefix := file.path(IDAT_DIR, Sentrix_ID, paste0(Sentrix_ID, "_", Sentrix_Position))]
baseline_arrays <- baseline_arrays[file.exists(paste0(idat_prefix, "_Red.idat")) & file.exists(paste0(idat_prefix, "_Grn.idat"))]

snps <- unique(c(clean$iv_snp, clean$lead_snp))
snp_list_file <- tempfile()
writeLines(snps, snp_list_file)
plink_prefix <- tempfile()
stopifnot(system(sprintf("%s --pfile %s --extract %s --export A --out %s --threads 2 > /dev/null 2>&1",
                         config$clump$plink2, PPMI_PFILE, snp_list_file, plink_prefix)) == 0)
raw <- fread(paste0(plink_prefix, ".raw"))
# Only the .pvar rows for our SNPs (the full file has tens of millions of variants)
ppmi_variants <- fread(cmd = sprintf("awk -F'\\t' 'NR==FNR{k[$1]=1; next} ($3 in k)' %s %s.pvar | cut -f1-5", snp_list_file, PPMI_PFILE),
                       header = FALSE, colClasses = list(character = c("V1", "V3")))
setnames(ppmi_variants, c("chr", "pos", "snp_id", "ref", "alt"))
# plink2 --export A names each column after the counted allele, which may be REF: recode to ALT
dosage <- data.table(PATNO = sub("^PPMISI", "", raw$IID))
for (dosage_column in grep(":", names(raw), value = TRUE)) {
  this_snp <- sub("_[ACGT]+$", "", dosage_column)
  counted_allele <- sub(".*_", "", dosage_column)
  alt_allele <- ppmi_variants$alt[ppmi_variants$snp_id == this_snp]
  dosage[, (this_snp) := if (counted_allele == alt_allele) raw[[dosage_column]] else 2 - raw[[dosage_column]]]
}

# mQTL covariates (rows = covariates, columns = PATNO), from the PPMI mQTL datasets
read_covariates <- function(cohort_name) {
  covariates <- read.csv(pdqtl_path(config, "PPMI_MQTL", "datasets", cohort_name, "covariates.csv"),
                         row.names = 1, check.names = FALSE)
  colnames(covariates) <- sub("^X", "", trimws(colnames(covariates)))
  stopifnot(nrow(covariates) == config$cohorts[[cohort_name]]$n_cov)
  data.table(PATNO = colnames(covariates), t(as.matrix(covariates)), case = as.numeric(cohort_name == "ppmi_cases"))
}
mqtl_covariates <- rbind(read_covariates("ppmi_controls"), read_covariates("ppmi_cases"))
covariate_names <- setdiff(names(mqtl_covariates), c("PATNO", "case"))

analysis_samples <- merge(baseline_arrays[, .(PATNO = Sample_Name, idat_prefix)], dosage, by = "PATNO")
logmsg("baseline arrays with genotypes: %d (in the mQTL datasets: %d controls, %d cases)", nrow(analysis_samples),
       sum(analysis_samples$PATNO %in% mqtl_covariates[case == 0, PATNO]),
       sum(analysis_samples$PATNO %in% mqtl_covariates[case == 1, PATNO]))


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
  # Background from negative controls, robust (median, MAD), as in minfi::detectionP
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

rm(epic_type_one, epic_type_two, controls, raw, mask_lists)
invisible(gc())
intensities <- rbindlist(mclapply(seq_len(nrow(analysis_samples)), function(i)
  read_array(analysis_samples$idat_prefix[i])[, PATNO := analysis_samples$PATNO[i]], mc.cores = N_CORES))
intensities[, `:=`(total = methylated + unmethylated, beta = methylated / (methylated + unmethylated))]
intensities <- merge(intensities, analysis_samples[, -"idat_prefix"], by = "PATNO")
# A zero intensity (bead read failure) has no log and no beta: drop it, and say how many
unusable <- intensities[!(methylated > 0 & unmethylated > 0), .N, by = cpg_id]
if (nrow(unusable)) logmsg("arrays with a zero intensity (dropped from the fits): %s",
                           paste(sprintf("%s %d", unusable$cpg_id, unusable$N), collapse = ", "))


# -----------------------------------------------------------------------------
# QC table
# -----------------------------------------------------------------------------
detection_summary <- intensities[, .(n_arrays = .N, detection_rate = mean(detection_p < DETECTION_P),
                                     median_bead_count = median(bead_count), median_beta = median(beta)), by = cpg_id]
probe_qc <- Reduce(function(a, b) merge(a, b, by = "cpg_id", all.x = TRUE),
                   list(data.table(cpg_id = probes_to_read,
                                   role = fifelse(probes_to_read %in% clean$target_cpg, "target", "clean_neighbour")),
                        design_match[, .(cpg_id, epic_type, hm450_type, same_design)],
                        mask_categories, nearby_snps, detection_summary))
fwrite(probe_qc, file.path(output_dir, "ppmi_neighbour_qc.tsv"), sep = "\t")
print(probe_qc)


# -----------------------------------------------------------------------------
# First stage and intensity pattern for each clean neighbour
# -----------------------------------------------------------------------------
fit_row <- function(fit, term, ...) {
  coefficients <- summary(fit)$coefficients
  data.table(..., n = nobs(fit), effect_per_alt = coefficients[term, "Estimate"],
             se = coefficients[term, "Std. Error"], p = coefficients[term, "Pr(>|t|)"])
}

first_stage_rows <- list()
for (i in seq_len(nrow(clean))) {
  this <- clean[i]
  neighbour_data <- intensities[cpg_id == this$neighbour_cpg & methylated > 0 & unmethylated > 0]
  with_covariates <- merge(neighbour_data, mqtl_covariates, by = "PATNO")
  for (snp_role in c("iv_snp", "lead_snp")) {
    snp_id <- this[[snp_role]]
    if (!snp_id %in% names(neighbour_data)) { logmsg("%s not in PPMI genotypes", snp_id); next }
    label <- list(gene = this$gene, target_cpg = this$target_cpg, neighbour_cpg = this$neighbour_cpg,
                  peg_iv_beta = this$peg_iv_beta, snp_role = snp_role, snp_id = snp_id)
    with_covariates[, g := get(snp_id)]
    adjust <- paste(sprintf("`%s`", covariate_names), collapse = " + ")
    models <- list(
      controls           = list(formula = paste("beta ~ g +", adjust), data = with_covariates[case == 0], term = "g"),
      controls_and_cases = list(formula = paste("beta ~ g + case +", adjust), data = with_covariates, term = "g"),
      case_interaction   = list(formula = paste("beta ~ g * case +", adjust), data = with_covariates, term = "g:case"))
    for (model_name in names(models)) {
      model <- models[[model_name]]
      first_stage_rows[[length(first_stage_rows) + 1]] <-
        do.call(fit_row, c(list(lm(as.formula(model$formula), data = model$data), model$term), label,
                           list(analysis = model_name)))
    }
    # Intensity pattern, all baseline arrays with genotypes (unadjusted, as step 17)
    neighbour_data[, g := get(snp_id)]
    for (measure in c("beta", "log2_total", "log2_methylated", "log2_unmethylated")) {
      neighbour_data[, y := switch(measure, beta = beta, log2_total = log2(total),
                                   log2_methylated = log2(methylated), log2_unmethylated = log2(unmethylated))]
      first_stage_rows[[length(first_stage_rows) + 1]] <-
        do.call(fit_row, c(list(lm(y ~ g, data = neighbour_data), "g"), label, list(analysis = paste0("intensity_", measure))))
    }
  }
}
first_stage <- rbindlist(first_stage_rows)
first_stage[grepl("^intensity_log2", analysis), fold_change_per_alt := 2^effect_per_alt]
fwrite(first_stage, file.path(output_dir, "ppmi_neighbour_first_stage.tsv"), sep = "\t")

# Intensity-pattern call (call_intensity_pattern, phase1_lib.R) for each neighbour and
# instrument; Bonferroni over neighbours.
mean_beta <- intensities[methylated > 0 & unmethylated > 0, .(mean_beta = mean(beta)), by = .(neighbour_cpg = cpg_id)]
bonferroni_alpha <- 0.05 / uniqueN(first_stage$neighbour_cpg)
intensity_calls <- first_stage[grepl("^intensity_", analysis), {
  total <- .SD[analysis == "intensity_log2_total"]
  m <- .SD[analysis == "intensity_log2_methylated"]
  u <- .SD[analysis == "intensity_log2_unmethylated"]
  b <- .SD[analysis == "intensity_beta"]
  .(n = total$n, beta_per_alt = b$effect_per_alt, beta_p = b$p,
    total_fold_change = total$fold_change_per_alt, total_p = total$p,
    methylated_fold_change = m$fold_change_per_alt, methylated_p = m$p,
    unmethylated_fold_change = u$fold_change_per_alt, unmethylated_p = u$p)
}, by = .(gene, target_cpg, neighbour_cpg, snp_role, snp_id)]
intensity_calls <- merge(intensity_calls, mean_beta, by = "neighbour_cpg")
intensity_calls <- cbind(intensity_calls, intensity_calls[, call_intensity_pattern(
  mean_beta, beta_per_alt, beta_p, total_fold_change, total_p,
  methylated_fold_change, methylated_p, unmethylated_fold_change, unmethylated_p, bonferroni_alpha)])
fwrite(intensity_calls, file.path(output_dir, "ppmi_neighbour_intensity_calls.tsv"), sep = "\t")
print(intensity_calls[, .(gene, neighbour_cpg, snp_role, mean_beta = round(mean_beta, 3), total = round(total_fold_change, 3),
                          m = round(methylated_fold_change, 3), m_exp = round(expected_methylated_fold, 3),
                          u = round(unmethylated_fold_change, 3), u_exp = round(expected_unmethylated_fold, 3), call)])
print(first_stage[, .(gene, neighbour_cpg, snp_role, analysis, n, effect = signif(effect_per_alt, 3),
                      p = signif(p, 3), fold = round(fold_change_per_alt, 3), peg = signif(peg_iv_beta, 3))])
logmsg("done")
