#!/usr/bin/env Rscript
# =============================================================================
# Phase 1, step 12: SNPs inside the array probe body, for the primary MR hits
# =============================================================================
#
# Why this step exists
# --------------------
# Step 1 drops instruments within 50 bp of the CpG, so no instrument lies inside a probe.
# But an instrument can be in LD with a SNP that does. A SNP in the probe body mismatches
# the 50-mer probe in carriers, and can change the measured beta-value without any change
# in methylation (a hybridisation artefact). The mQTL is then partly an array artefact,
# and because the two SNPs are in LD, nothing in the array data can separate the two.
#
# Where is the probe body?
# ------------------------
# The 50-mer (ProbeSeqA from minfi's 450K manifest; the EPIC manifest for EPIC-only
# probes) is matched against the bisulfite-converted hg19 reference: +-80 bp around the CpG,
# both strands, methylated and unmethylated conversion, up to 3 mismatches. Every probe must
# match exactly once. For Type I probes, the single-base-extension (SBE) base just past the
# probe's 3' end is reported too.
#
# Which SNPs?
# -----------
# Candidate SNPs inside the probe body: any SNP in the step-5 regional mQTL files (all
# cohorts) or in the 1000G EUR reference. For each, report its EUR r^2 with every
# instrument of the CpG (1000G phase 3 EUR; SNPs absent from the reference get NA) and its
# strongest regional mQTL p in the primary-exposure cohorts.
#
# Flag (reported, does not change the tier): probe_snp_ld = TRUE if any probe-body SNP has
# r^2 >= 0.8 with an instrument of the CpG.
#
# Output:  results/phase1/probe_snps/cpgs.tsv   one row per primary hit
#          results/phase1/probe_snps/snps.tsv   one row per CpG x probe-body SNP
# Summary-level only.
# Usage:   Rscript scripts/R/12_probe_snps.R
# =============================================================================

source("scripts/R/phase1_lib.R")
suppressPackageStartupMessages({
  library(Biostrings)
  library(Rsamtools)
  library(GenomicRanges)
  library(minfi)
  library(IlluminaHumanMethylation450kmanifest)
  library(IlluminaHumanMethylation450kanno.ilmn12.hg19)
  library(IlluminaHumanMethylationEPICmanifest)
  library(IlluminaHumanMethylationEPICanno.ilm10b4.hg19)
})
config <- load_config()

R2_FLAG <- 0.8                 # probe-body SNP in LD with an instrument at r^2 >= this
SEARCH_WINDOW_BP <- 80         # reference sequence searched on each side of the CpG
MAX_PROBE_MISMATCHES <- 3
REGIONAL_SNP_WINDOW_BP <- 60   # regional SNPs this close to the CpG are probe candidates

reference_fasta <- FaFile(config$probe_check$fasta)
reference_sequence_names <- seqlevels(scanFaIndex(reference_fasta))

primary_hits <- fread(out_path(config, "mr", "meta_controls__nalls2019.tsv.gz"),
                      colClasses = list(character = "cpg_chr"))[fdr < config$fdr]
instruments <- fread(out_path(config, "instruments", "meta_controls__nalls2019.tsv.gz"),
                     colClasses = list(character = c("snp_id", "chr", "cpg_chr")))[cpg_id %in% primary_hits$cpg_id]
logmsg("primary hits: %d CpGs, %d instruments", nrow(primary_hits), nrow(instruments))


# -----------------------------------------------------------------------------
# Probe sequences and CpG positions (450K manifest first, EPIC for EPIC-only probes)
# -----------------------------------------------------------------------------
probe_table <- function(manifest, annotation) {
  probe_sequences <- rbind(
    as.data.table(as.data.frame(getProbeInfo(manifest, type = "I")))[, .(cpg_id = Name, type = "I", seq = ProbeSeqA)],
    as.data.table(as.data.frame(getProbeInfo(manifest, type = "II")))[, .(cpg_id = Name, type = "II", seq = ProbeSeqA)])
  locations <- as.data.table(as.data.frame(getLocations(annotation)), keep.rownames = "cpg_id")[,
    .(cpg_id, chr = as.character(seqnames), pos = start)]
  merge(probe_sequences, locations, by = "cpg_id")
}
probes <- probe_table(IlluminaHumanMethylation450kmanifest, IlluminaHumanMethylation450kanno.ilmn12.hg19)[
  cpg_id %in% primary_hits$cpg_id][, array := "450K"]
epic_only <- setdiff(primary_hits$cpg_id, probes$cpg_id)
if (length(epic_only)) {
  probes <- rbind(probes,
                  probe_table(IlluminaHumanMethylationEPICmanifest, IlluminaHumanMethylationEPICanno.ilm10b4.hg19)[
                    cpg_id %in% epic_only][, array := "EPIC"])
}
stopifnot(all(primary_hits$cpg_id %in% probes$cpg_id))


# -----------------------------------------------------------------------------
# Mapping each probe to the reference
# -----------------------------------------------------------------------------

# In-silico bisulfite conversion. Unmethylated C reads as T. With methylated = TRUE, the C
# of each CpG is protected (it stays C); all other C become T.
bisulfite_convert <- function(sequence, methylated) {
  sequence <- as.character(sequence)
  if (methylated) {
    sequence <- gsub("CG", "XG", sequence)
    sequence <- gsub("C", "T", sequence)
    gsub("X", "C", sequence)
  } else {
    gsub("C", "T", sequence)
  }
}

# Genomic start and end of the probe's single match near the CpG. Tries both strands, both
# conversions, and the probe in both orientations; stops if there isn't exactly one match.
map_probe <- function(chr, pos, probe_sequence) {
  sequence_name <- if (chr %in% reference_sequence_names) chr else sub("^chr", "", chr)
  window_start <- pos - SEARCH_WINDOW_BP
  window_sequence <- getSeq(reference_fasta, GRanges(sequence_name, IRanges(window_start, pos + SEARCH_WINDOW_BP)))[[1]]
  window_length <- length(window_sequence)
  probe <- DNAString(probe_sequence)
  matches <- NULL

  for (strand in c("+", "-")) {
    for (methylated in c(TRUE, FALSE)) {
      strand_sequence <- if (strand == "+") window_sequence else reverseComplement(window_sequence)
      converted <- DNAString(bisulfite_convert(strand_sequence, methylated))
      for (probe_orientation in list(probe, reverseComplement(probe))) {
        found <- matchPattern(probe_orientation, converted, max.mismatch = MAX_PROBE_MISMATCHES, fixed = FALSE)
        for (k in seq_along(found)) {
          match_start <- start(found)[k]
          match_end <- end(found)[k]
          # coordinates on the reverse strand run backwards: convert to forward-strand positions
          if (strand == "-") {
            forward_start <- window_length - match_end + 1
            match_end <- window_length - match_start + 1
            match_start <- forward_start
          }
          matches <- rbind(matches, data.table(st = window_start + match_start - 1, en = window_start + match_end - 1))
        }
      }
    }
  }

  matches <- unique(matches)
  if (is.null(matches) || nrow(matches) != 1) {
    stop("probe at ", chr, ":", pos, " matched ", if (is.null(matches)) 0 else nrow(matches), " times")
  }
  matches
}

probes[, c("probe_start", "probe_end") := {
  probe_match <- map_probe(chr, pos, seq)
  list(probe_match$st, probe_match$en)
}, by = cpg_id]
# Type I: the SBE base is the one just beyond the probe's 3' end, which sits at the CpG
probes[, sbe_pos := fifelse(type == "I", fifelse(probe_start >= pos - 1, probe_start - 1L, probe_end + 1L), NA_integer_)]
probes[, cpg_chr := sub("^chr", "", chr)]
logmsg("probes mapped: %d (450K %d, EPIC %d)", nrow(probes), probes[array == "450K", .N], probes[array == "EPIC", .N])


# -----------------------------------------------------------------------------
# Candidate SNPs inside the probe body
# -----------------------------------------------------------------------------
regional_near_cpg <- rbindlist(lapply(names(config$cohorts), function(cohort_name) {
  regional_file <- out_path(config, "regional_mqtl", paste0(cohort_name, ".tsv.gz"))
  if (!file.exists(regional_file)) return(NULL)
  fread(regional_file, colClasses = list(character = c("cpg_id", "snp_id")))[
    cpg_id %in% primary_hits$cpg_id & abs(dist_bp) <= REGIONAL_SNP_WINDOW_BP, .(cpg_id, snp_id, dist_bp, p, cohort)]
}))
primary_cohorts <- unlist(config$exposures$meta_controls$cohorts)
strongest_mqtl_p <- regional_near_cpg[cohort %in% primary_cohorts, .(mqtl_p_min = min(p)), by = .(cpg_id, snp_id)]

reference_panel <- fread(config$clump$panel)
eur_keep_file <- tempfile()
writeLines(c("#IID", reference_panel[super_pop == config$clump$super_pop, sample]), eur_keep_file)

probe_snps_by_chromosome <- list()
for (chromosome in unique(probes$cpg_chr)) {
  reference_prefix <- sub("\\{chrom\\}", chromosome, config$clump$ref_prefix)
  reference_variants <- fread(cmd = sprintf("grep -v '^##' %s.pvar | cut -f1-5", reference_prefix),
                              colClasses = list(character = c("#CHROM", "ID")))
  setnames(reference_variants, c("chr", "pos", "kid", "kref", "kalt"))
  chromosome_probes <- probes[cpg_chr == chromosome]

  # SNPs inside each probe body: from the regional mQTL files or the EUR reference
  candidates <- rbindlist(lapply(seq_len(nrow(chromosome_probes)), function(i) {
    probe <- chromosome_probes[i]
    from_regional <- regional_near_cpg[cpg_id == probe$cpg_id, .(snp_id, pos = as.integer(sub(".*:", "", snp_id)))]
    from_reference <- reference_variants[pos >= probe$probe_start & pos <= probe$probe_end,
                                         .(snp_id = paste0(chromosome, ":", pos), pos)]
    in_probe <- unique(rbind(from_regional, from_reference))[pos >= probe$probe_start & pos <= probe$probe_end]
    if (!nrow(in_probe)) return(NULL)
    in_probe[, `:=`(cpg_id = probe$cpg_id, cpg_pos = probe$pos, sbe_pos = probe$sbe_pos, probe_type = probe$type)]
  }))
  if (!nrow(candidates)) next

  # where in the probe: the CpG itself, the SBE base (Type I), or elsewhere in the body
  candidates[, position := fcase(pos %in% c(cpg_pos, cpg_pos + 1L), "CpG",
                                 !is.na(sbe_pos) & pos == sbe_pos, "SBE",
                                 default = "body")]

  # EUR dosages for the probe-body SNPs and the CpGs' instruments, keyed by position
  cpg_instruments <- instruments[cpg_id %in% candidates$cpg_id, .(cpg_id, iv_snp = snp_id, iv_pos = pos)]
  reference_ids <- unique(reference_variants[pos %in% unique(c(candidates$pos, cpg_instruments$iv_pos))][!duplicated(pos)])
  reference_dosage <- NULL
  if (nrow(reference_ids) >= 2) {
    variant_id_file <- tempfile()
    writeLines(reference_ids$kid, variant_id_file)
    plink_output_prefix <- tempfile()
    stopifnot(system(sprintf(
      "%s --pfile %s --keep %s --extract %s --export Av --out %s --threads 4 --memory 8000 > /dev/null 2>&1",
      config$clump$plink2, reference_prefix, eur_keep_file, variant_id_file, plink_output_prefix)) == 0)
    traw <- fread(paste0(plink_output_prefix, ".traw"))
    reference_dosage <- as.matrix(traw[, -(1:6)])
    rownames(reference_dosage) <- traw$POS
  }

  # EUR r^2 between two positions; NA if either is missing or monomorphic
  r2_between_positions <- function(position_a, position_b) {
    position_a <- as.character(position_a)
    position_b <- as.character(position_b)
    if (is.null(reference_dosage) || !position_a %in% rownames(reference_dosage) ||
        !position_b %in% rownames(reference_dosage)) return(NA_real_)
    if (position_a == position_b) return(1)
    dosage_a <- reference_dosage[position_a, ]
    dosage_b <- reference_dosage[position_b, ]
    if (sd(dosage_a) == 0 || sd(dosage_b) == 0) return(NA_real_)
    cor(dosage_a, dosage_b)^2
  }

  # one row per (CpG, probe SNP): the strongest LD with any of the CpG's instruments
  candidates <- merge(candidates, cpg_instruments, by = "cpg_id", allow.cartesian = TRUE)
  candidates[, r2_iv := mapply(r2_between_positions, pos, iv_pos)]
  candidates <- candidates[order(-r2_iv)][, .(
    dist_bp    = pos[1] - cpg_pos[1],
    position   = position[1],
    probe_type = probe_type[1],
    max_r2_iv  = suppressWarnings(max(r2_iv, na.rm = TRUE)),
    iv_best    = iv_snp[1],
    in_1000g   = pos[1] %in% reference_ids$pos),
    by = .(cpg_id, snp_id)]
  candidates[!is.finite(max_r2_iv), max_r2_iv := NA_real_]
  probe_snps_by_chromosome[[chromosome]] <- candidates
}
probe_snps <- rbindlist(probe_snps_by_chromosome)
probe_snps <- merge(probe_snps, strongest_mqtl_p, by = c("cpg_id", "snp_id"), all.x = TRUE)

# Is the probe SNP the regional lead (strongest p in the primary-exposure cohorts)?
regional_lead <- rbindlist(lapply(primary_cohorts, function(cohort_name)
  fread(out_path(config, "regional_mqtl", paste0(cohort_name, ".tsv.gz")),
        colClasses = list(character = c("cpg_id", "snp_id")))[cpg_id %in% primary_hits$cpg_id]))
regional_lead <- regional_lead[order(p)][!duplicated(cpg_id), .(cpg_id, regional_lead = snp_id)]
probe_snps <- merge(probe_snps, regional_lead, by = "cpg_id", all.x = TRUE)
probe_snps[, is_regional_lead := snp_id == regional_lead][, regional_lead := NULL]
setorder(probe_snps, cpg_id, dist_bp)
fwrite(probe_snps, out_path(config, "probe_snps", "snps.tsv"), sep = "\t")


# -----------------------------------------------------------------------------
# Per-CpG summary
# -----------------------------------------------------------------------------
per_cpg <- probe_snps[, .(
  n_probe_snps               = .N,
  probe_snps                 = paste(snp_id, collapse = ";"),
  probe_snp_positions        = paste(unique(position), collapse = ";"),
  probe_snp_max_r2_iv        = suppressWarnings(max(max_r2_iv, na.rm = TRUE)),
  probe_snp_min_mqtl_p       = suppressWarnings(min(mqtl_p_min, na.rm = TRUE)),
  probe_snp_is_regional_lead = any(is_regional_lead)),
  by = cpg_id]
per_cpg[!is.finite(probe_snp_max_r2_iv), probe_snp_max_r2_iv := NA_real_]
per_cpg[!is.finite(probe_snp_min_mqtl_p), probe_snp_min_mqtl_p := NA_real_]

probe_summary <- merge(probes[, .(cpg_id, array, probe_type = type, probe_start, probe_end, sbe_pos)], per_cpg,
                       by = "cpg_id", all.x = TRUE)
probe_summary[is.na(n_probe_snps), `:=`(n_probe_snps = 0L, probe_snp_is_regional_lead = FALSE)]
probe_summary[, probe_snp_ld := !is.na(probe_snp_max_r2_iv) & probe_snp_max_r2_iv >= R2_FLAG]
fwrite(probe_summary, out_path(config, "probe_snps", "cpgs.tsv"), sep = "\t")
logmsg("CpGs with >= 1 probe-body SNP: %d; probe_snp_ld (r2 >= %.1f with an instrument): %d; probe SNP is regional lead: %d",
       probe_summary[n_probe_snps > 0, .N], R2_FLAG, probe_summary[probe_snp_ld == TRUE, .N],
       probe_summary[probe_snp_is_regional_lead == TRUE, .N])
