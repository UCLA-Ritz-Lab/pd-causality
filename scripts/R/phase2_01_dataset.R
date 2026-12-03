#!/usr/bin/env Rscript
# Phase 2, step 1: individual-level base data for the semi-synthetic benchmark.
#
# Real Z (instrument dosage), real X (methylation beta-value) and real covariates W for
# PEG1 cases + controls pooled (450K, one platform; decided 2026-11-28). Y is simulated
# later, so real PD status is not used; cases are included only to enlarge the sample.
# Their methylation is post-diagnosis, so Z -> X may differ by group (CLAUDE.md IV
# assumption 6); the per-group first-stage F is reported in pairs.tsv.
#
# Instrument-CpG pairs:
#   shortlist : one pair per Phase 1 tier A/B instrument group (rank-1 CpG and its lead
#               instrument): the real strong instruments of the application.
#   weak      : n_weak_candidates random CpGs whose PEG1-controls lead cis-mQTL has p in
#               weak_p (SNP > 50 bp from the CpG); of those, n_weak with pooled first-stage
#               F in weak_F are kept: real weak instruments. Candidates are not chosen on
#               controls p alone, because controls-only leads at p ~ 1e-3 mostly fail to
#               replicate in cases (winner's curse), leaving F ~ 1 instead of a weak instrument.
# The strength used in the benchmark is the first-stage F in the pooled sample (and
# smaller in subsamples), reported per pair.
#
# Output (individual-level, git-ignored, local only; row number only, no participant IDs):
#   results/phase2/data/peg1.tsv.gz  : group, W (sex, age, 6 cell types, 5 PCs), X_<cpg>, Z_<snp>
#   results/phase2/data/pairs.tsv    : pair_id, set, cpg_id, snp_id, eaf, first-stage stats
# Usage:  Rscript scripts/R/phase2_01_dataset.R

source("scripts/R/phase1_lib.R")
cfg <- load_config()
p2 <- cfg$phase2
odir <- file.path(p2$out_dir, "data"); dir.create(odir, recursive = TRUE, showWarnings = FALSE)
set.seed(p2$seed)

read_header <- function(f, sep) { con <- gzcon(file(f, "rb")); on.exit(close(con)); trimws(strsplit(readLines(con, n = 1), sep)[[1]]) }
read_rows <- function(f, keys, sep) {
  kf <- tempfile(); writeLines(keys, kf); on.exit(unlink(kf))
  d <- fread(cmd = sprintf("zcat %s | awk -F'%s' 'NR==FNR{k[$1]=1; next} FNR==1 || ($1 in k)' %s -", shQuote(f), sep, kf),
             header = TRUE, sep = sep, colClasses = list(character = 1))
  setnames(d, read_header(f, sep))
  d
}

# ── pairs ────────────────────────────────────────────────────────────────────
ph <- fread(file.path(cfg$out_dir, "tables", "primary_hits.tsv"))
short <- ph[tier %in% c("A", "B") & iv_group_rank == 1, .(cpg_id, snp_id = iv_snp, set = "shortlist", tier, iv_group)]
pipe <- cfg$cohorts$peg1_controls$pipeline
cpos <- fread(pdqtl_path(cfg, cfg$cohorts$peg1_controls$probes), colClasses = list(character = c("cpg_id", "chr")))
cis_f <- pdqtl_path(cfg, pipe, "mqtl", "peg1_controls", "cis_mqtls.txt.gz")
# file is sorted by p, so the first row per CpG is its lead
lead <- fread(cmd = sprintf("zcat %s | awk -F'\\t' 'NR>1 && !s[$2]++ {print $1\"\\t\"$2\"\\t\"$5}'", shQuote(cis_f)),
              header = FALSE, col.names = c("snp_id", "cpg_id", "p"), colClasses = list(character = 1:2))
lead[, snp_id := sub(":[ACGT]+:[ACGT]+$", "", snp_id)]
lead <- merge(lead, cpos, by = "cpg_id")
lead[, `:=`(snp_chr = sub(":.*", "", snp_id), snp_pos = as.integer(sub(".*:", "", snp_id)))]
cand <- lead[p >= p2$weak_p[1] & p <= p2$weak_p[2] & snp_chr == chr & abs(snp_pos - pos) > 50 &
             !chr %in% c("X", "Y") & !cpg_id %in% short$cpg_id]
logmsg("CpGs with a modest PEG1-controls lead mQTL: %s; sampling %d candidates", format(nrow(cand), big.mark = ","), p2$n_weak_candidates)
weak <- cand[sample(.N, p2$n_weak_candidates), .(cpg_id, snp_id, set = "weak", tier = NA_character_, iv_group = NA_character_)]
pairs <- rbind(short, weak)
pairs[, pair_id := sprintf("P%02d", .I)]

# ── per-cohort extraction (aligned as in step 5) ─────────────────────────────
parts <- list()
for (co in p2$cohorts) {
  cc <- cfg$cohorts[[co]]
  ddir <- pdqtl_path(cfg, cc$pipeline, "datasets", co)
  meth_f <- file.path(ddir, "methylation.csv.gz")
  geno_f <- pdqtl_path(cfg, cc$pipeline, "genotypes", paste0(co, ".geno.tsv.gz"))
  cv <- read.csv(file.path(ddir, "covariates.csv"), row.names = 1, check.names = FALSE)
  colnames(cv) <- sub("^X", "", trimws(colnames(cv)))
  idm <- read.csv(file.path(ddir, "id_map.csv"), colClasses = "character")
  mh <- read_header(meth_f, ",")[-1]; gh <- read_header(geno_f, "\t")[-1]
  al <- idm[idm[[1]] %in% mh & idm[[1]] %in% colnames(cv) & idm[[2]] %in% gh, ]
  stopifnot(nrow(al) == cc$n_samples, !anyDuplicated(al[[1]]), !anyDuplicated(al[[2]]))
  W <- t(as.matrix(cv[, al[[1]], drop = FALSE])); storage.mode(W) <- "double"
  m <- read_rows(meth_f, unique(pairs$cpg_id), ",")
  X <- t(as.matrix(m[, al[[1]], with = FALSE])); colnames(X) <- m[[1]]
  g <- read_rows(geno_f, unique(pairs$snp_id), "\t")
  G <- t(as.matrix(g[, al[[2]], with = FALSE])); colnames(G) <- g[[1]]
  stopifnot(!anyNA(X), !anyNA(W), all(pairs$cpg_id %in% colnames(X)), all(pairs$snp_id %in% colnames(G)))
  if (anyNA(G)) { mu <- colMeans(G, na.rm = TRUE); idx <- which(is.na(G), arr.ind = TRUE); G[idx] <- mu[idx[, 2]] }
  parts[[co]] <- list(W = W, X = X[, pairs$cpg_id, drop = FALSE], G = G[, unique(pairs$snp_id), drop = FALSE])
  logmsg("%s: %d samples, %d covariates", co, nrow(W), ncol(W))
}
stopifnot(identical(colnames(parts[[1]]$W), colnames(parts[[2]]$W)))

# ── first stage per pair: pooled and per group; sign check against the cis file ──
first_stage <- function(x, z, W) {
  f <- lm(x ~ z + W); s <- summary(f)$coefficients["z", ]
  c(beta = unname(s[1]), t = unname(s[3]), F = unname(s[3]^2), n = length(x))
}
grp <- rep(names(parts), vapply(parts, function(p) nrow(p$W), 0L))
Wa <- do.call(rbind, lapply(parts, `[[`, "W"))
Xa <- do.call(rbind, lapply(parts, `[[`, "X"))
Ga <- do.call(rbind, lapply(parts, `[[`, "G"))
cis_beta <- fread(cmd = sprintf("zcat %s | awk -F'\\t' 'NR==FNR{k[$1]=1; next} FNR==1 || ($2 in k)' %s -", shQuote(cis_f),
                                { kf <- tempfile(); writeLines(pairs$cpg_id, kf); kf }),
                  colClasses = list(character = 1:2))
cis_beta[, SNP := sub(":[ACGT]+:[ACGT]+$", "", SNP)]
fs <- rbindlist(lapply(seq_len(nrow(pairs)), function(i) {
  cp <- pairs$cpg_id[i]; sn <- pairs$snp_id[i]
  a <- first_stage(Xa[, cp], Ga[, sn], Wa)
  r <- lapply(names(parts), function(co) first_stage(parts[[co]]$X[, cp], parts[[co]]$G[, sn], parts[[co]]$W))
  cb <- cis_beta[gene == cp & SNP == sn, beta]
  data.table(pair_id = pairs$pair_id[i], eaf = mean(Ga[, sn]) / 2, sd_x = sd(Xa[, cp]),
             beta_zx = a[["beta"]], F_pooled = a[["F"]], n_pooled = a[["n"]],
             F_controls = r[[1]][["F"]], F_cases = r[[2]][["F"]],
             beta_controls = r[[1]][["beta"]], beta_cases = r[[2]][["beta"]],
             cis_beta_controls = if (length(cb)) cb[1] else NA_real_)
}))
pairs <- merge(pairs, fs, by = "pair_id")
# also require the same direction in cases and controls with some signal in each
# (F >= 1), so a weak pair is a weak shared first stage, not a controls-only fluke
wk <- pairs[set == "weak" & F_pooled >= p2$weak_F[1] & F_pooled <= p2$weak_F[2] &
            sign(beta_controls) == sign(beta_cases) & F_controls >= 1 & F_cases >= 1]
logmsg("weak candidates with pooled F in [%g, %g]: %d of %d; keeping %d", p2$weak_F[1], p2$weak_F[2], nrow(wk),
       pairs[set == "weak", .N], min(nrow(wk), p2$n_weak))
stopifnot(nrow(wk) >= p2$n_weak)
wk <- wk[sample(.N, p2$n_weak)]
pairs <- rbind(pairs[set == "shortlist"], wk)
pairs[, pair_id := sprintf("P%02d", .I)]
# sign check: refit in controls must reproduce the PD-QTLs cis sign (stale-genotype guard)
bad <- pairs[!is.na(cis_beta_controls) & sign(beta_controls) != sign(cis_beta_controls)]
if (nrow(bad)) { print(bad); stop("first-stage sign differs from the PD-QTLs cis file: check genotype files") }
logmsg("sign check vs cis file: %d of %d pairs present, all concordant; max |beta diff| %.2g",
       pairs[!is.na(cis_beta_controls), .N], nrow(pairs), pairs[, max(abs(beta_controls - cis_beta_controls), na.rm = TRUE)])

# ── write ────────────────────────────────────────────────────────────────────
Xa <- Xa[, unique(pairs$cpg_id), drop = FALSE]; Ga <- Ga[, unique(pairs$snp_id), drop = FALSE]
colnames(Xa) <- paste0("X_", colnames(Xa)); colnames(Ga) <- paste0("Z_", colnames(Ga))
colnames(Wa) <- make.names(colnames(Wa))
d <- data.table(group = sub("^peg1_", "", grp), Wa, Xa, Ga)
fwrite(d, file.path(odir, "peg1.tsv.gz"), sep = "\t")
fwrite(pairs, file.path(odir, "pairs.tsv"), sep = "\t")
logmsg("wrote %d samples x %d pairs", nrow(d), nrow(pairs))
print(pairs[, .(pair_id, set, tier, eaf = round(eaf, 2), sd_x = round(sd_x, 3), beta_zx = round(beta_zx, 4),
                F_pooled = round(F_pooled, 1), F_controls = round(F_controls, 1), F_cases = round(F_cases, 1))])
