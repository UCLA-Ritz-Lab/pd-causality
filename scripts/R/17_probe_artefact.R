#!/usr/bin/env Rscript
# =============================================================================
# Phase 1, step 17: is the mQTL at a probe-SNP-flagged hit real methylation, or an
# array artefact? And is there a clean neighbouring CpG carrying the same signal?
# =============================================================================
#
# Why this step exists
# --------------------
# Step 12 flags hits whose instrument is in LD (r2 >= 0.8) with a SNP inside the array
# probe body. A SNP in the 50-mer mismatches the probe in carriers. That can change the
# measured beta-value without any change in methylation (a hybridisation artefact). Because
# the instrument and the probe SNP are in LD, beta-values alone can't tell the two apart,
# and the MR and coloc results would look the same: the SNP's own effects on expression and
# PD would simply be attributed to "methylation". Replication in GoDMC doesn't help either,
# since GoDMC measures the same probe. So this step looks below the beta-value.
#
# Targets: every primary hit with the step 12 flag (probe_snp_ld = TRUE). For each, the
# probe-body SNP with the highest r2 with an instrument, and that instrument.
#
# Test 1: probe intensities in the PPMI raw arrays (IDATs)
# --------------------------------------------------------
# beta = M / (M + U), from the methylated (M) and unmethylated (U) signals.
# - Real methylation change: M and U move in opposite directions; the total M + U stays
#   about the same.
# - Hybridisation artefact: a mismatch weakens binding, so carriers lose signal. The total
#   falls (or rises), and M and U don't move in opposite directions.
# For each target, regress per ALT allele: log2 total, log2 M, log2 U, and beta.
# Intensities are divided by the array's median for probes of the same type and colour
# channel first, so array-to-array brightness drops out. One baseline array (Sample_Group
# "*_BL") per genotyped participant, any cohort: the SNP's effect on hybridisation doesn't
# depend on disease status. Call with call_intensity_pattern() (phase1_lib.R), alpha
# Bonferroni-corrected over targets:
#   artefact_like    : total significant (mixed if M and U also move in opposite directions)
#   methylation_like : total not significant, beta significant
#   unclear          : neither
# (Revised 2026-12-08: the first version required M and U to move significantly in
# opposite directions, which a real change at a low- or high-beta CpG can't show.)
#
# Test 2: neighbouring CpGs
# -------------------------
# A real cis-mQTL often moves several nearby CpGs; an artefact moves only the probe that
# contains the SNP. For every array CpG within NEIGHBOUR_WINDOW_BP of the target, from the
# full PD-QTLs cis files of the control cohorts: its association with the instrument, its
# co-methylation with the target, and whether it has a common SNP (PPMI imputed MAF >= 1%)
# within PROBE_LENGTH_BP of its CpG (a conservative stand-in for "in its probe").
#
# Test 3: clean neighbours carrying the signal
# --------------------------------------------
# A neighbour is "clean" if it has no common SNP near its CpG and its instrument association
# reaches p < CLEAN_NEIGHBOUR_P. For each clean neighbour: its MR and coloc (steps 4 and 6,
# any exposure dataset in which it was tested), and, where step 5 regional statistics
# exist, a three-trait coloc (methylation, eQTLGen expression, PD) for the gene whose
# expression best colocalised with the target in step 16. Priors as step 6.
#
# Output (results/phase1/probe_artefact/):
#   intensity.tsv           one row per (target, SNP role, measure)
#   intensity_calls.tsv     one row per target: the call
#   neighbours.tsv          one row per (target, cohort, neighbour CpG)
#   clean_neighbours.tsv    one row per (target, clean neighbour): MR, coloc, eQTL coloc
# Summary statistics only. Individual-level data are read locally and never written.
# Usage:   Rscript scripts/R/17_probe_artefact.R
# =============================================================================

source("scripts/R/phase1_lib.R")
suppressPackageStartupMessages({
  library(illuminaio)
  library(minfi)
  library(IlluminaHumanMethylationEPICmanifest)
  library(coloc)
})
config <- load_config()

IDAT_DIR <- "data/raw/PPMI_GCP/idats"
PPMI_PFILE <- "data/pdqtl/PPMI_WGS/post_imputed/ppmi_imputed"
EQTLGEN_FREQUENCY_FILE <- "data/external/eQTLGen/2018-07-18_SNP_AF_for_AlleleB_combined_allele_counts_and_MAF_pos_added.txt.gz"
NEIGHBOUR_WINDOW_BP <- 5000
PROBE_LENGTH_BP <- 50
COMMON_SNP_MAF <- 0.01
CLEAN_NEIGHBOUR_P <- 5e-8
CONTROL_COHORTS <- c("peg1_controls", "ppmi_controls")
EXPOSURES_FOR_LOOKUP <- c("meta_controls", "peg1_controls", "ppmi_controls")
PRIOR_P1 <- 1e-4
PRIOR_P2 <- 1e-4
PRIOR_P12 <- 5e-6

output_dir <- out_path(config, "probe_artefact")
dir.create(output_dir, showWarnings = FALSE)


# -----------------------------------------------------------------------------
# Targets: hits flagged by step 12
# -----------------------------------------------------------------------------
flagged <- fread(out_path(config, "probe_snps", "cpgs.tsv"))[probe_snp_ld == TRUE, cpg_id]
probe_snp_rows <- fread(out_path(config, "probe_snps", "snps.tsv"), colClasses = list(character = c("snp_id", "iv_best")))
best_probe_snp <- probe_snp_rows[cpg_id %in% flagged][order(cpg_id, -max_r2_iv)][!duplicated(cpg_id)]
primary_hits <- fread(out_path(config, "tables", "primary_hits.tsv"),
                      select = c("cpg_id", "gene", "tier", "cpg_chr", "cpg_pos"), colClasses = list(character = "cpg_chr"))
TARGETS <- merge(primary_hits, best_probe_snp[, .(cpg_id, probe_snp = snp_id, probe_snp_r2_iv = max_r2_iv, iv_snp = iv_best)],
                 by = "cpg_id")
setnames(TARGETS, c("cpg_chr"), c("chr"))
logmsg("targets (probe-SNP-flagged hits): %d", nrow(TARGETS))


# -----------------------------------------------------------------------------
# Test 1a: probe addresses (EPIC v1 manifest)
# -----------------------------------------------------------------------------
type_one <- as.data.frame(getProbeInfo(IlluminaHumanMethylationEPICmanifest, type = "I"))
type_two <- as.data.frame(getProbeInfo(IlluminaHumanMethylationEPICmanifest, type = "II"))
probe_addresses <- rbind(
  data.table(type_one[type_one$Name %in% TARGETS$cpg_id, c("Name", "AddressA", "AddressB", "Color")], type = "I"),
  data.table(type_two[type_two$Name %in% TARGETS$cpg_id, c("Name", "AddressA")], AddressB = NA_character_,
             Color = NA_character_, type = "II"))
setnames(probe_addresses, "Name", "cpg_id")
if (any(!TARGETS$cpg_id %in% probe_addresses$cpg_id))
  logmsg("not on EPIC v1 (no intensity test): %s", paste(setdiff(TARGETS$cpg_id, probe_addresses$cpg_id), collapse = ", "))
# For array-median normalisation
type_one_red <- c(type_one$AddressA[type_one$Color == "Red"], type_one$AddressB[type_one$Color == "Red"])
type_one_green <- c(type_one$AddressA[type_one$Color == "Grn"], type_one$AddressB[type_one$Color == "Grn"])
type_two_all <- type_two$AddressA


# -----------------------------------------------------------------------------
# Test 1b: baseline arrays of genotyped participants, with ALT dosages
# -----------------------------------------------------------------------------
sample_sheets <- rbindlist(lapply(list.files(IDAT_DIR, pattern = "^sample_sheet\\.csv$", recursive = TRUE, full.names = TRUE),
                                  fread, colClasses = "character"))
baseline_arrays <- sample_sheets[grepl("_BL$", Sample_Group)][!duplicated(Sample_Name)]
baseline_arrays[, idat_prefix := file.path(IDAT_DIR, Sentrix_ID, paste0(Sentrix_ID, "_", Sentrix_Position))]
baseline_arrays <- baseline_arrays[file.exists(paste0(idat_prefix, "_Red.idat")) & file.exists(paste0(idat_prefix, "_Grn.idat"))]

target_snps <- unique(c(TARGETS$probe_snp, TARGETS$iv_snp))
snp_list_file <- tempfile()
writeLines(target_snps, snp_list_file)
plink_prefix <- tempfile()
stopifnot(system(sprintf("%s --pfile %s --extract %s --export A --out %s --threads 2 > /dev/null 2>&1",
                         config$clump$plink2, PPMI_PFILE, snp_list_file, plink_prefix)) == 0)
raw <- fread(paste0(plink_prefix, ".raw"))
ppmi_variants <- fread(cmd = sprintf("grep -v '^##' %s.pvar | cut -f1-5", PPMI_PFILE), colClasses = list(character = c("#CHROM", "ID")))
setnames(ppmi_variants, c("chr", "pos", "snp_id", "ref", "alt"))
# plink2 --export A names each column after the counted allele, which may be REF: recode to ALT
dosage <- data.table(PATNO = sub("^PPMISI", "", raw$IID))
for (dosage_column in grep(":", names(raw), value = TRUE)) {
  this_snp <- sub("_[ACGT]+$", "", dosage_column)
  counted_allele <- sub(".*_", "", dosage_column)
  alt_allele <- ppmi_variants$alt[ppmi_variants$snp_id == this_snp]
  dosage[, (this_snp) := if (counted_allele == alt_allele) raw[[dosage_column]] else 2 - raw[[dosage_column]]]
}
analysis_samples <- merge(baseline_arrays[, .(PATNO = Sample_Name, idat_prefix)], dosage, by = "PATNO")
logmsg("baseline arrays with genotypes: %d", nrow(analysis_samples))


# -----------------------------------------------------------------------------
# Test 1c: target intensities from each array, and the per-allele regressions
# -----------------------------------------------------------------------------
read_array <- function(idat_prefix) {
  red <- readIDAT(paste0(idat_prefix, "_Red.idat"))$Quants
  green <- readIDAT(paste0(idat_prefix, "_Grn.idat"))$Quants
  red_mean <- setNames(red[, "Mean"], rownames(red))
  green_mean <- setNames(green[, "Mean"], rownames(green))
  medians <- c(I_Red = median(red_mean[type_one_red], na.rm = TRUE),
               I_Grn = median(green_mean[type_one_green], na.rm = TRUE),
               II_Red = median(red_mean[type_two_all], na.rm = TRUE),
               II_Grn = median(green_mean[type_two_all], na.rm = TRUE))
  rbindlist(lapply(seq_len(nrow(probe_addresses)), function(i) {
    probe <- probe_addresses[i]
    if (probe$type == "I") {
      # Type I: two probes read in one colour; A = unmethylated, B = methylated
      channel <- if (probe$Color == "Red") red_mean else green_mean
      normaliser <- medians[[paste0("I_", probe$Color)]]
      unmethylated <- channel[[probe$AddressA]] / normaliser
      methylated <- channel[[probe$AddressB]] / normaliser
    } else {
      # Type II: one probe; green = methylated, red = unmethylated
      unmethylated <- red_mean[[probe$AddressA]] / medians[["II_Red"]]
      methylated <- green_mean[[probe$AddressA]] / medians[["II_Grn"]]
    }
    data.table(cpg_id = probe$cpg_id, methylated = methylated, unmethylated = unmethylated)
  }))
}

intensities <- rbindlist(lapply(seq_len(nrow(analysis_samples)), function(i)
  read_array(analysis_samples$idat_prefix[i])[, PATNO := analysis_samples$PATNO[i]]))
intensities[, `:=`(total = methylated + unmethylated, beta = methylated / (methylated + unmethylated))]
intensities <- merge(intensities, analysis_samples[, -"idat_prefix"], by = "PATNO")

intensity_rows <- list()
for (target in which(TARGETS$cpg_id %in% probe_addresses$cpg_id)) {
  this <- TARGETS[target]
  target_data <- intensities[cpg_id == this$cpg_id]
  for (snp_role in c("probe_snp", "iv_snp")) {
    snp_id <- this[[snp_role]]
    if (!snp_id %in% names(target_data)) next
    g <- target_data[[snp_id]]
    for (measure in c("beta", "log2_total", "log2_methylated", "log2_unmethylated")) {
      y <- switch(measure,
                  beta              = target_data$beta,
                  log2_total        = log2(target_data$total),
                  log2_methylated   = log2(target_data$methylated),
                  log2_unmethylated = log2(target_data$unmethylated))
      fit <- summary(lm(y ~ g))$coefficients
      intensity_rows[[length(intensity_rows) + 1]] <- data.table(
        gene = this$gene, tier = this$tier, cpg_id = this$cpg_id,
        probe_type = probe_addresses[cpg_id == this$cpg_id, type],
        snp_role = snp_role, snp_id = snp_id, measure = measure, n = sum(!is.na(g)),
        effect_per_alt = fit["g", "Estimate"], se = fit["g", "Std. Error"], p = fit["g", "Pr(>|t|)"],
        fold_change_per_alt = if (measure == "beta") NA_real_ else 2^fit["g", "Estimate"])
    }
  }
}
intensity_results <- rbindlist(intensity_rows)
fwrite(intensity_results, file.path(output_dir, "intensity.tsv"), sep = "\t")

# Call per target, from the probe SNP's regressions
bonferroni_alpha <- 0.05 / uniqueN(intensity_results$cpg_id)
mean_beta <- intensities[, .(mean_beta = mean(beta)), by = cpg_id]
intensity_calls <- intensity_results[snp_role == "probe_snp", {
  total <- .SD[measure == "log2_total"]
  m <- .SD[measure == "log2_methylated"]
  u <- .SD[measure == "log2_unmethylated"]
  b <- .SD[measure == "beta"]
  .(probe_type = probe_type[1], n = n[1],
    beta_per_alt = b$effect_per_alt, beta_p = b$p,
    total_fold_change = total$fold_change_per_alt, total_p = total$p,
    methylated_fold_change = m$fold_change_per_alt, methylated_p = m$p,
    unmethylated_fold_change = u$fold_change_per_alt, unmethylated_p = u$p)
}, by = .(gene, tier, cpg_id)]
intensity_calls <- merge(intensity_calls, mean_beta, by = "cpg_id")
intensity_calls <- cbind(intensity_calls, intensity_calls[, call_intensity_pattern(
  mean_beta, beta_per_alt, beta_p, total_fold_change, total_p,
  methylated_fold_change, methylated_p, unmethylated_fold_change, unmethylated_p, bonferroni_alpha)])
fwrite(intensity_calls, file.path(output_dir, "intensity_calls.tsv"), sep = "\t")


# -----------------------------------------------------------------------------
# Test 2: neighbouring CpGs in the control cohorts
# -----------------------------------------------------------------------------
read_header <- function(table_file, separator) {
  connection <- gzcon(file(table_file, "rb"))
  on.exit(close(connection))
  trimws(strsplit(readLines(connection, n = 1), separator)[[1]])
}

# Common SNP positions (PPMI imputed, MAF >= COMMON_SNP_MAF) around each target
common_snp_positions <- function(chromosome, from_bp, to_bp) {
  frequency_prefix <- tempfile()
  system(sprintf("%s --pfile %s --chr %s --from-bp %d --to-bp %d --freq --out %s --threads 2 > /dev/null 2>&1",
                 config$clump$plink2, PPMI_PFILE, chromosome, from_bp, to_bp, frequency_prefix))
  frequency_file <- paste0(frequency_prefix, ".afreq")
  if (!file.exists(frequency_file)) return(integer(0))
  # plink2's --maf doesn't filter what --freq reports, so apply the threshold here
  frequencies <- fread(frequency_file, colClasses = list(character = "ID"))
  frequencies <- frequencies[pmin(ALT_FREQS, 1 - ALT_FREQS) >= COMMON_SNP_MAF]
  as.integer(sub(".*:", "", frequencies$ID))
}

neighbour_rows <- list()
for (cohort_name in CONTROL_COHORTS) {
  cohort <- config$cohorts[[cohort_name]]
  pipeline <- cohort$pipeline
  cpg_positions <- fread(pdqtl_path(config, cohort$probes), colClasses = list(character = c("cpg_id", "chr")))
  cis_file <- pdqtl_path(config, pipeline, "mqtl", cohort_name, "cis_mqtls.txt.gz")
  methylation_file <- pdqtl_path(config, pipeline, "datasets", cohort_name, "methylation.csv.gz")
  methylation_ids <- read_header(methylation_file, ",")[-1]

  for (target in seq_len(nrow(TARGETS))) {
    this <- TARGETS[target]
    neighbours <- cpg_positions[chr == this$chr & abs(pos - this$cpg_pos) <= NEIGHBOUR_WINDOW_BP]
    if (!nrow(neighbours)) next
    snp_positions <- common_snp_positions(this$chr, this$cpg_pos - NEIGHBOUR_WINDOW_BP - PROBE_LENGTH_BP,
                                          this$cpg_pos + NEIGHBOUR_WINDOW_BP + PROBE_LENGTH_BP)
    key_file <- tempfile()
    writeLines(neighbours$cpg_id, key_file)
    cis <- fread(cmd = sprintf("zcat %s | awk -F'\\t' 'NR==FNR{k[$1]=1; next} FNR==1 || ($2 in k)' %s -",
                               shQuote(cis_file), key_file), colClasses = list(character = 1:2))
    setnames(cis, c("snp", "cpg_id", "beta", "t", "p", "fdr"))
    cis[, snp := sub(":[ACGT]+:[ACGT]+$", "", snp)]
    cis <- cis[snp == this$iv_snp]

    methylation_rows <- fread(cmd = sprintf("zcat %s | awk -F',' 'NR==FNR{k[$1]=1; next} FNR==1 || ($1 in k)' %s -",
                                            shQuote(methylation_file), key_file), header = TRUE)
    setnames(methylation_rows, c("cpg_id", methylation_ids))
    methylation_matrix <- t(as.matrix(methylation_rows[, -1]))
    colnames(methylation_matrix) <- methylation_rows$cpg_id
    target_present <- this$cpg_id %in% colnames(methylation_matrix)

    for (neighbour in seq_len(nrow(neighbours))) {
      neighbour_id <- neighbours$cpg_id[neighbour]
      neighbour_pos <- neighbours$pos[neighbour]
      at_instrument <- cis[cpg_id == neighbour_id]
      neighbour_rows[[length(neighbour_rows) + 1]] <- data.table(
        gene = this$gene, tier = this$tier, target_cpg = this$cpg_id, cohort = cohort_name,
        neighbour_cpg = neighbour_id, distance_bp = neighbour_pos - this$cpg_pos,
        is_target = neighbour_id == this$cpg_id,
        common_snp_near_cpg = any(abs(snp_positions - neighbour_pos) <= PROBE_LENGTH_BP),
        iv_beta = if (nrow(at_instrument)) at_instrument$beta[1] else NA_real_,
        iv_p = if (nrow(at_instrument)) at_instrument$p[1] else NA_real_,
        cor_with_target = if (target_present && neighbour_id %in% colnames(methylation_matrix))
          cor(methylation_matrix[, this$cpg_id], methylation_matrix[, neighbour_id], use = "complete.obs") else NA_real_)
    }
  }
}
neighbour_results <- rbindlist(neighbour_rows)
setorder(neighbour_results, gene, target_cpg, cohort, distance_bp)
fwrite(neighbour_results, file.path(output_dir, "neighbours.tsv"), sep = "\t")


# -----------------------------------------------------------------------------
# Test 3: clean neighbours carrying the instrument's signal
# -----------------------------------------------------------------------------
clean <- neighbour_results[!is_target & !common_snp_near_cpg & !is.na(iv_p) & iv_p < CLEAN_NEIGHBOUR_P,
                           .(gene, tier, target_cpg, neighbour_cpg, distance_bp, cohort, iv_beta, iv_p, cor_with_target)]
logmsg("clean neighbours with the instrument's mQTL (p < %g): %d", CLEAN_NEIGHBOUR_P, nrow(clean))

# MR (step 4) and coloc (step 6) wherever the neighbour was tested
lookup <- rbindlist(lapply(EXPOSURES_FOR_LOOKUP, function(exposure) {
  mr_file <- out_path(config, "mr", paste0(exposure, "__nalls2019.tsv.gz"))
  coloc_file <- out_path(config, "coloc", paste0(exposure, "__nalls2019.tsv.gz"))
  mr <- fread(mr_file, select = c("cpg_id", "or_per_0.1", "p", "fdr"))[cpg_id %in% clean$neighbour_cpg]
  if (!nrow(mr)) return(NULL)
  colocalisation <- fread(coloc_file, select = c("cpg_id", "PP.H4"))[cpg_id %in% clean$neighbour_cpg]
  merge(mr, colocalisation, by = "cpg_id", all.x = TRUE)[, mr_exposure := exposure]
}))
setnames(lookup, c("cpg_id", "p", "fdr", "PP.H4"), c("neighbour_cpg", "mr_p", "mr_fdr", "coloc_abf_H4"))

# Three-trait coloc for clean neighbours with step 5 regional statistics
eqtl_coloc <- fread(out_path(config, "eqtl", "eqtlgen_coloc.tsv"))
best_gene <- eqtl_coloc[order(-H4_methylation_expression)][!duplicated(cpg_id), .(target_cpg = cpg_id, gene_id, gene_symbol,
                                                                                  target_H4_me = H4_methylation_expression)]
eqtlgen_regions <- fread(out_path(config, "eqtl", "eqtlgen_regions.tsv.gz"), colClasses = list(character = "SNPChr"))
frequencies <- fread(cmd = sprintf("zcat %s | cut -f1,4,5,9", shQuote(EQTLGEN_FREQUENCY_FILE)))
setnames(frequencies, c("rsid", "allele_a", "allele_b", "freq_b"))
frequencies <- frequencies[rsid %in% eqtlgen_regions$SNP]

regional_with_alleles <- function(cohort_name, cpg) {
  pipeline <- config$cohorts[[cohort_name]]$pipeline
  regional <- fread(out_path(config, "regional_mqtl", paste0(cohort_name, ".tsv.gz")),
                    colClasses = list(character = c("cpg_id", "snp_id")))[cpg_id == cpg]
  if (!nrow(regional)) return(NULL)
  exported <- fread(pdqtl_path(config, pipeline, "positions/export_allele.txt"), header = FALSE, col.names = c("id", "counted"))
  exported[, snp_id := sub(":[ACGT]+:[ACGT]+$", "", id)]
  exported <- exported[snp_id %in% regional$snp_id]
  exported[, c("chr", "pos", "ref", "alt") := tstrsplit(id, ":", fixed = TRUE)]
  exported[, pos := as.integer(pos)]
  merge(regional, unique(exported[, .(snp_id, chr, pos, ref, alt)], by = "snp_id"), by = "snp_id")
}
run_coloc <- function(dataset1, dataset2) {
  capture.output(result <- suppressWarnings(suppressMessages(
    coloc.abf(dataset1, dataset2, p1 = PRIOR_P1, p2 = PRIOR_P2, p12 = PRIOR_P12))))
  result$summary[["PP.H4.abf"]]
}
outcome <- config$outcomes$nalls2019
gwas <- read_gwas(outcome$file)

three_trait_rows <- list()
for (row in seq_len(nrow(clean))) {
  this <- clean[row]
  gene_row <- best_gene[target_cpg == this$target_cpg]
  if (!nrow(gene_row) || gene_row$target_H4_me < 0.5) next
  regional <- regional_with_alleles(this$cohort, this$neighbour_cpg)
  if (is.null(regional)) next

  # eQTLGen for that gene, effects from z (as step 16), oriented to our ALT allele
  expression <- eqtlgen_regions[Gene == gene_row$gene_id]
  expression <- merge(expression, frequencies, by.x = "SNP", by.y = "rsid")
  expression[, assessed_frequency := fcase(AssessedAllele == allele_b, freq_b, AssessedAllele == allele_a, 1 - freq_b)]
  expression <- expression[!is.na(assessed_frequency) & assessed_frequency > 0 & assessed_frequency < 1]
  expression[, se_e := 1 / sqrt(2 * assessed_frequency * (1 - assessed_frequency) * (NrSamples + Zscore^2))]
  expression[, `:=`(chr = SNPChr, pos = as.integer(SNPPos), beta_assessed = Zscore * se_e)]
  shared <- merge(regional, expression[, .(chr, pos, AssessedAllele, OtherAllele, beta_assessed, se_e, NrSamples)], by = c("chr", "pos"))
  shared <- shared[(AssessedAllele == alt & OtherAllele == ref) | (AssessedAllele == ref & OtherAllele == alt)][!duplicated(snp_id)]
  shared[, beta_e := fifelse(AssessedAllele == alt, beta_assessed, -beta_assessed)]

  # PD GWAS harmonised to ALT
  chromosome <- regional$chr[1]
  gwas_rows <- gwas[chr == chromosome & pos %in% shared$pos]
  harmonised <- harmonise_gwas(unique(shared[, .(snp_id, chr, pos, ref, alt, eaf)]), gwas_rows, config$instruments)[is.na(drop)]
  shared <- merge(shared, harmonised[, .(snp_id, beta_y, se_y)], by = "snp_id")
  minor_frequency <- pmin(shared$eaf, 1 - shared$eaf)

  methylation <- list(beta = shared$beta, varbeta = shared$se^2, snp = shared$snp_id, type = "quant", N = shared$n[1], MAF = minor_frequency)
  expression_data <- list(beta = shared$beta_e, varbeta = shared$se_e^2, snp = shared$snp_id, type = "quant",
                          N = median(shared$NrSamples), MAF = minor_frequency)
  pd <- list(beta = shared$beta_y, varbeta = shared$se_y^2, snp = shared$snp_id, type = "cc",
             s = outcome$n_cases / (outcome$n_cases + outcome$n_controls), N = outcome$n_cases + outcome$n_controls,
             MAF = minor_frequency)

  # direction chain at the neighbour's strongest regional mQTL SNP
  lead <- shared[which.max(abs(beta / se))]
  three_trait_rows[[length(three_trait_rows) + 1]] <- data.table(
    target_cpg = this$target_cpg, neighbour_cpg = this$neighbour_cpg, cohort = this$cohort,
    eqtl_gene = gene_row$gene_symbol, n_snps = nrow(shared),
    H4_methylation_expression = run_coloc(methylation, expression_data),
    H4_expression_pd = run_coloc(expression_data, pd),
    H4_methylation_pd = run_coloc(methylation, pd),
    lead_snp = lead$snp_id, lead_beta_x = lead$beta, lead_beta_e = lead$beta_e, lead_beta_y = lead$beta_y,
    expression_sd_per_0.1_methylation = 0.1 * lead$beta_e / lead$beta,
    logor_per_sd_expression = lead$beta_y / lead$beta_e)
}
rm(gwas)
clean_results <- merge(clean, lookup, by = "neighbour_cpg", all.x = TRUE, allow.cartesian = TRUE)
if (length(three_trait_rows))
  clean_results <- merge(clean_results, rbindlist(three_trait_rows), by = c("target_cpg", "neighbour_cpg", "cohort"), all.x = TRUE)
fwrite(clean_results, file.path(output_dir, "clean_neighbours.tsv"), sep = "\t")


# -----------------------------------------------------------------------------
# Console summary
# -----------------------------------------------------------------------------
print(intensity_calls[, .(gene, tier, probe_type, beta = signif(beta_per_alt, 2),
                          total_fc = round(total_fold_change, 2), total_p = signif(total_p, 2),
                          M_fc = round(methylated_fold_change, 2), U_fc = round(unmethylated_fold_change, 2),
                          M_expected = round(expected_methylated_fold, 2), U_expected = round(expected_unmethylated_fold, 2), call)])
logmsg("neighbours with the instrument's mQTL (p < 1e-3), by whether a common SNP is near their CpG:")
print(neighbour_results[is_target == FALSE, .(neighbours = .N, with_mqtl = sum(!is.na(iv_p) & iv_p < 1e-3)),
                        by = .(gene, cohort, common_snp_near_cpg)])
print(clean_results)
