#!/usr/bin/env Rscript
# =============================================================================
# Phase 1, step 11: primary-hit CpGs that share one instrument
# =============================================================================
#
# The problem
# -----------
# With one cis instrument per CpG, neighbouring CpGs whose instruments are the same SNP (or
# SNPs in strong LD) get Wald ratios that are the same PD signal, just rescaled by each
# CpG's mQTL effect. MR cannot say which CpG, if any, mediates: for CpG A, the path through
# CpG B violates the exclusion restriction. Multivariable MR (MVMR) could separate them, but
# it needs at least as many independent instruments as CpGs, which these groups don't have.
#
# What this step does, for primary hits (meta_controls x nalls2019, FDR < config$fdr)
# ------------------------------------------------------------------------------------
#   1. Group CpGs (on the same chromosome) whose lead instruments are identical or in LD
#      r^2 >= R2_GROUP (1000G EUR), by single linkage: A-B and B-C linked puts A, B, C in
#      one group.
#   2. For each multi-CpG group:
#      - co-methylation: the correlation of covariate-residualised methylation (same
#        covariates as the mQTL model) in PEG1 and PPMI controls, summarised per group;
#      - mQTL-mQTL coloc.abf for each pair of CpGs (controls-meta regional statistics from
#        step 5, p12 = 5e-6): do the two CpGs share one causal variant?
#      - MVMR feasibility: the number of mutually independent (r^2 < 0.01) instruments in
#        the group, compared with the group size.
#   3. Annotation from the Illumina 450K manifest (hg19): gene, gene feature, CpG island.
#   4. A representative CpG per group, used only for reporting order: best coloc with PD
#      (SuSiE H4, else abf H4), then the strongest mQTL at the instrument. This is NOT
#      evidence that this CpG is the causal one: the group is the unit of nomination.
#
# Summary-level output only:
#   results/phase1/shared_iv/cpgs.tsv     one row per primary-hit CpG
#   results/phase1/shared_iv/groups.tsv   one row per multi-CpG group
#   results/phase1/shared_iv/pairs.tsv    one row per CpG pair within a group
# Usage:  Rscript scripts/R/11_shared_instruments.R   (run before step 9)
# =============================================================================

source("scripts/R/phase1_lib.R")
suppressPackageStartupMessages(library(coloc))
config <- load_config()

R2_GROUP <- 0.8                 # instruments this correlated count as "the same signal"
R2_INDEPENDENT <- 0.01          # below this, two instruments count as independent (MVMR)
CONTROL_COHORTS <- c("peg1_controls", "ppmi_controls")
MIN_SNPS_FOR_COLOC <- 50


# -----------------------------------------------------------------------------
# Primary hits, their instruments, and each CpG's lead instrument
# -----------------------------------------------------------------------------
primary_hits <- fread(out_path(config, "mr", "meta_controls__nalls2019.tsv.gz"),
                      colClasses = list(character = "cpg_chr"))[fdr < config$fdr]
instruments <- fread(out_path(config, "instruments", "meta_controls__nalls2019.tsv.gz"),
                     colClasses = list(character = c("snp_id", "chr", "cpg_chr")))[cpg_id %in% primary_hits$cpg_id]
lead <- instruments[order(-neglog10p)][!duplicated(cpg_id),
  .(cpg_id, cpg_chr, cpg_pos, iv_snp = snp_id, iv_pos = pos, iv_z = beta / se)]
logmsg("primary hits: %d CpGs, %d distinct lead instruments", nrow(lead), uniqueN(lead$iv_snp))


# -----------------------------------------------------------------------------
# 1. LD among instruments (1000G EUR), then grouping
# -----------------------------------------------------------------------------
reference_panel <- fread(config$clump$panel)
eur_keep_file <- tempfile()
writeLines(c("#IID", reference_panel[super_pop == config$clump$super_pop, sample]), eur_keep_file)
instrument_alleles <- unique(instruments[, .(snp_id, chr, pos, ref, alt)])

# r^2 for every pair of instruments on the same chromosome (all instruments, not only the
# leads, because MVMR feasibility needs them). One row per pair, snp1 < snp2.
ld_by_chromosome <- list()
for (chromosome in unique(lead$cpg_chr)) {
  chromosome_snps <- instrument_alleles[snp_id %in% instruments[cpg_chr == chromosome, snp_id]]
  if (nrow(chromosome_snps) < 2) next
  reference_prefix <- sub("\\{chrom\\}", chromosome, config$clump$ref_prefix)
  reference_variants <- fread(cmd = sprintf("grep -v '^##' %s.pvar | cut -f1-5", reference_prefix),
                              colClasses = list(character = c("#CHROM", "ID")))
  setnames(reference_variants, c("chr", "pos", "kid", "kref", "kalt"))
  matched <- merge(chromosome_snps, reference_variants[, !"chr"], by = "pos")[
    (ref == kref & alt == kalt) | (ref == kalt & alt == kref)][!duplicated(snp_id)]
  if (nrow(matched) < 2) next

  variant_id_file <- tempfile()
  writeLines(matched$kid, variant_id_file)
  plink_output_prefix <- tempfile()
  stopifnot(system(sprintf(
    "%s --pfile %s --keep %s --extract %s --export Av --out %s --threads 4 --memory 8000 > /dev/null 2>&1",
    config$clump$plink2, reference_prefix, eur_keep_file, variant_id_file, plink_output_prefix)) == 0)
  traw <- fread(paste0(plink_output_prefix, ".traw"))
  eur_dosage <- as.matrix(traw[, -(1:6)])
  rownames(eur_dosage) <- matched$snp_id[match(traw$SNP, matched$kid)]
  eur_dosage <- eur_dosage[apply(eur_dosage, 1, sd) > 0, , drop = FALSE]
  if (nrow(eur_dosage) < 2) next

  r2_matrix <- cor(t(eur_dosage))^2       # r^2 doesn't depend on which allele is counted
  ld_by_chromosome[[chromosome]] <- as.data.table(as.table(r2_matrix))[,
    .(snp1 = as.character(V1), snp2 = as.character(V2), r2 = N)][snp1 < snp2]
}
instrument_ld <- rbindlist(ld_by_chromosome)

# Single-linkage grouping with a union-find structure: each CpG points to a parent, and the
# root of its chain identifies its group.
parent <- setNames(lead$cpg_id, lead$cpg_id)
find_root <- function(cpg) {
  while (parent[[cpg]] != cpg) cpg <- parent[[cpg]]
  cpg
}
join_groups <- function(cpg_a, cpg_b) {
  root_a <- find_root(cpg_a)
  root_b <- find_root(cpg_b)
  if (root_a != root_b) parent[[root_b]] <<- root_a
}

for (i in seq_len(nrow(lead))) {
  for (j in seq_len(nrow(lead))) {
    if (j <= i || lead$cpg_chr[i] != lead$cpg_chr[j]) next
    snp_a <- lead$iv_snp[i]
    snp_b <- lead$iv_snp[j]
    pair_r2 <- if (snp_a == snp_b) 1 else instrument_ld[(snp1 == min(snp_a, snp_b) & snp2 == max(snp_a, snp_b)), r2]
    if (length(pair_r2) && isTRUE(pair_r2 >= R2_GROUP)) join_groups(lead$cpg_id[i], lead$cpg_id[j])
  }
}
lead[, root := vapply(cpg_id, find_root, "")]
lead[, group_size := .N, by = root]
setorder(lead, cpg_chr, cpg_pos)
# groups numbered in genome order
lead[, group_id := sprintf("G%02d", match(root, unique(root)))]
logmsg("groups: %d; multi-CpG groups: %d covering %d CpGs", uniqueN(lead$group_id),
       uniqueN(lead[group_size > 1, group_id]), lead[group_size > 1, .N])


# -----------------------------------------------------------------------------
# 3. Annotation (450K manifest)
# -----------------------------------------------------------------------------
suppressPackageStartupMessages(library(IlluminaHumanMethylation450kanno.ilmn12.hg19))
annotation <- as.data.frame(getAnnotation(IlluminaHumanMethylation450kanno.ilmn12.hg19)[
  lead$cpg_id, c("UCSC_RefGene_Name", "UCSC_RefGene_Group", "Relation_to_Island")])
# the manifest lists one entry per transcript ("A;A;B"); keep each value once ("A;B")
unique_entries <- function(semicolon_lists) {
  vapply(strsplit(semicolon_lists, ";"), function(entries) paste(unique(entries[nzchar(entries)]), collapse = ";"), "")
}
lead[, `:=`(gene         = unique_entries(annotation$UCSC_RefGene_Name),
            gene_feature = unique_entries(annotation$UCSC_RefGene_Group),
            island       = annotation$Relation_to_Island)]


# -----------------------------------------------------------------------------
# 2a. Co-methylation in controls: correlation of covariate-residualised methylation.
# Individual-level data stay in memory; only correlations are kept.
# -----------------------------------------------------------------------------
read_header <- function(table_file, separator) {
  connection <- gzcon(file(table_file, "rb"))
  on.exit(close(connection))
  trimws(strsplit(readLines(connection, n = 1), separator)[[1]])
}

multi_cpg_groups <- lead[group_size > 1]
comethylation <- list()          # one correlation matrix per cohort
for (cohort_name in CONTROL_COHORTS) {
  cohort <- config$cohorts[[cohort_name]]
  dataset_dir <- pdqtl_path(config, cohort$pipeline, "datasets", cohort_name)
  methylation_file <- file.path(dataset_dir, "methylation.csv.gz")
  genotype_file <- pdqtl_path(config, cohort$pipeline, "genotypes", paste0(cohort_name, ".geno.tsv.gz"))

  covariates <- read.csv(file.path(dataset_dir, "covariates.csv"), row.names = 1, check.names = FALSE)
  colnames(covariates) <- sub("^X", "", trimws(colnames(covariates)))
  id_map <- read.csv(file.path(dataset_dir, "id_map.csv"), colClasses = "character")
  aligned <- id_map[id_map[[1]] %in% read_header(methylation_file, ",")[-1] & id_map[[1]] %in% colnames(covariates) &
                    id_map[[2]] %in% read_header(genotype_file, "\t")[-1], ]
  stopifnot(nrow(aligned) == cohort$n_samples)

  cpg_key_file <- tempfile()
  writeLines(multi_cpg_groups$cpg_id, cpg_key_file)
  methylation_rows <- fread(cmd = sprintf("zcat %s | awk -F, 'NR==FNR{k[$1]=1; next} FNR==1 || ($1 in k)' %s -",
                                          shQuote(methylation_file), cpg_key_file),
                            header = TRUE, colClasses = list(character = 1))
  setnames(methylation_rows, read_header(methylation_file, ","))
  methylation <- t(as.matrix(methylation_rows[, aligned[[1]], with = FALSE]))
  colnames(methylation) <- methylation_rows[[1]]

  covariate_design <- cbind(1, t(as.matrix(covariates[, aligned[[1]], drop = FALSE])))
  storage.mode(covariate_design) <- "double"
  covariate_basis <- qr.Q(qr(covariate_design))
  methylation_residual <- methylation - covariate_basis %*% crossprod(covariate_basis, methylation)
  comethylation[[cohort_name]] <- cor(methylation_residual)
}

comethylation_of_pair <- function(cpg_a, cpg_b, cohort_name) {
  correlation <- comethylation[[cohort_name]]
  if (cpg_a %in% rownames(correlation) && cpg_b %in% rownames(correlation)) correlation[cpg_a, cpg_b] else NA_real_
}


# -----------------------------------------------------------------------------
# 2b. mQTL-mQTL coloc on controls-meta regional statistics
# -----------------------------------------------------------------------------
regional <- rbindlist(lapply(CONTROL_COHORTS, function(cohort_name)
  fread(out_path(config, "regional_mqtl", paste0(cohort_name, ".tsv.gz")),
        colClasses = list(character = c("cpg_id", "snp_id")))[cpg_id %in% multi_cpg_groups$cpg_id]))

# alleles ("REF:ALT") per pipeline, so the meta only combines SNPs with identical alleles
control_pipelines <- unique(vapply(config$cohorts[CONTROL_COHORTS], `[[`, "", "pipeline"))
pipeline_alleles <- rbindlist(lapply(control_pipelines, function(pipeline) {
  exported <- fread(pdqtl_path(config, pipeline, "positions/export_allele.txt"), header = FALSE, col.names = c("id", "counted"))
  exported[, snp_id := sub(":[ACGT]+:[ACGT]+$", "", id)][snp_id %in% regional$snp_id][,
    .(pipe = pipeline, snp_id, alle = sub("^[^:]+:[^:]+:", "", id))]
}))
regional[, pipe := vapply(config$cohorts[cohort], `[[`, "", "pipeline")]
regional <- merge(regional, pipeline_alleles, by = c("pipe", "snp_id"))
regional[, ok := .N == length(CONTROL_COHORTS) & uniqueN(alle) == 1, by = .(cpg_id, snp_id)]
regional_meta <- regional[ok == TRUE][, w := 1 / se^2][,
  .(beta = sum(w * beta) / sum(w),
    se   = sqrt(1 / sum(w)),
    eaf  = sum(n * eaf) / sum(n),
    n    = sum(n)),
  by = .(cpg_id, snp_id)]

# Returns c(PP.H3, PP.H4) for two CpGs' mQTL signals, or NA if too few shared SNPs.
mqtl_mqtl_coloc <- function(cpg_a, cpg_b) {
  shared <- merge(regional_meta[cpg_id == cpg_a], regional_meta[cpg_id == cpg_b], by = "snp_id", suffixes = c("1", "2"))
  if (nrow(shared) < MIN_SNPS_FOR_COLOC) return(c(NA_real_, NA_real_))
  minor_allele_frequency <- pmin(shared$eaf1, 1 - shared$eaf1)
  capture.output(coloc_result <- suppressWarnings(suppressMessages(coloc.abf(
    list(beta = shared$beta1, varbeta = shared$se1^2, snp = shared$snp_id, type = "quant",
         N = shared$n1[1], MAF = minor_allele_frequency),
    list(beta = shared$beta2, varbeta = shared$se2^2, snp = shared$snp_id, type = "quant",
         N = shared$n2[1], MAF = minor_allele_frequency),
    p1 = 1e-4, p2 = 1e-4, p12 = 5e-6))))
  c(coloc_result$summary[["PP.H3.abf"]], coloc_result$summary[["PP.H4.abf"]])
}

pair_rows <- list()
for (group_name in unique(multi_cpg_groups$group_id)) {
  group_cpgs <- multi_cpg_groups[group_id == group_name, cpg_id]
  for (i in seq_along(group_cpgs)) {
    for (j in seq_along(group_cpgs)) {
      if (j <= i) next
      cpg_a <- group_cpgs[i]
      cpg_b <- group_cpgs[j]
      coloc_h3_h4 <- mqtl_mqtl_coloc(cpg_a, cpg_b)
      pair_rows[[length(pair_rows) + 1]] <- data.table(
        group_id = group_name,
        cpg1     = cpg_a,
        cpg2     = cpg_b,
        dist_bp  = abs(lead[cpg_id == cpg_a, cpg_pos] - lead[cpg_id == cpg_b, cpg_pos]),
        same_iv  = lead[cpg_id == cpg_a, iv_snp] == lead[cpg_id == cpg_b, iv_snp],
        cor_peg1 = comethylation_of_pair(cpg_a, cpg_b, "peg1_controls"),
        cor_ppmi = comethylation_of_pair(cpg_a, cpg_b, "ppmi_controls"),
        mqtl_H3  = coloc_h3_h4[1],
        mqtl_H4  = coloc_h3_h4[2])
    }
  }
}
cpg_pairs <- rbindlist(pair_rows)


# -----------------------------------------------------------------------------
# 4. Group summaries and the representative CpG
# -----------------------------------------------------------------------------
coloc_abf <- fread(out_path(config, "coloc", "meta_controls__nalls2019.tsv.gz"))[, .(cpg_id, abf_H4 = PP.H4)]
coloc_susie <- fread(out_path(config, "coloc_susie", "meta_controls__nalls2019.tsv.gz"))[, .(cpg_id, susie_H4 = best_H4)]
lead <- merge(merge(lead, coloc_abf, by = "cpg_id", all.x = TRUE), coloc_susie, by = "cpg_id", all.x = TRUE)
lead[, pd_H4 := fifelse(is.na(susie_H4), abf_H4, susie_H4)]
# rank 1 = best PD coloc (missing counts as -1), then the strongest instrument
lead[, rank_in_group := frank(list(-fifelse(is.na(pd_H4), -1, pd_H4), -abs(iv_z)), ties.method = "first"), by = group_id]
lead[, n_instruments_cpg := instruments[, .N, by = cpg_id][match(lead$cpg_id, cpg_id), N]]

# Number of independent instruments across a group: greedy over the group's clumped
# instruments (strongest first), keeping a SNP only if its r^2 with every SNP already kept
# is < 0.01. SNPs without LD data count once.
count_independent_instruments <- function(snp_ids) {
  snp_ids <- unique(snp_ids)
  kept <- character(0)
  for (snp in snp_ids) {
    r2_with_kept <- instrument_ld[(snp1 == snp & snp2 %in% kept) | (snp2 == snp & snp1 %in% kept), r2]
    if (!any(r2_with_kept >= R2_INDEPENDENT) && !snp %in% kept) kept <- c(kept, snp)
  }
  length(kept)
}

groups <- lead[group_size > 1, .(
  chr              = cpg_chr[1],
  start            = min(cpg_pos),
  end              = max(cpg_pos),
  n_cpg            = .N,
  n_distinct_iv    = uniqueN(instruments[cpg_id %in% .SD$cpg_id, snp_id]),
  n_independent_iv = count_independent_instruments(instruments[cpg_id %in% .SD$cpg_id][order(-neglog10p), snp_id]),
  genes            = paste(unique(unlist(strsplit(gene[nzchar(gene)], ";"))), collapse = ";"),
  representative   = cpg_id[rank_in_group == 1]),
  by = group_id]
groups <- merge(groups,
                cpg_pairs[, .(n_pairs         = .N,
                              min_mqtl_H4     = min(mqtl_H4, na.rm = TRUE),
                              median_mqtl_H4  = median(mqtl_H4, na.rm = TRUE),
                              median_cor_peg1 = median(cor_peg1, na.rm = TRUE),
                              median_cor_ppmi = median(cor_ppmi, na.rm = TRUE)),
                          by = group_id],
                by = "group_id")
groups[, mvmr_feasible := n_independent_iv >= n_cpg]
groups[, flag_region := flag_region(chr, start)]

fwrite(lead[, .(cpg_id, cpg_chr, cpg_pos, group_id, group_size, rank_in_group, iv_snp, iv_z, n_instruments_cpg,
                gene, gene_feature, island, pd_H4)][order(cpg_chr, cpg_pos)],
       out_path(config, "shared_iv", "cpgs.tsv"), sep = "\t")
fwrite(groups, out_path(config, "shared_iv", "groups.tsv"), sep = "\t")
fwrite(cpg_pairs, out_path(config, "shared_iv", "pairs.tsv"), sep = "\t")
print(groups)
print(cpg_pairs[, .(group_id, dist_bp, same_iv, cor_peg1 = round(cor_peg1, 2), cor_ppmi = round(cor_ppmi, 2),
                    mqtl_H4 = round(mqtl_H4, 2))])
