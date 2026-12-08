# pd-causality

Does DNA methylation at specific CpGs causally affect Parkinson's disease (PD) risk
and progression? This project uses **Mendelian randomization (MR)**, with germline
cis-mQTL SNPs as instruments for blood methylation, and asks whether tabular
foundation models (TabPFN and CausalFM) add anything over classical IV estimators.

```
Z (cis-mQTL SNP) ──► X (CpG methylation) ──► Y (PD)
                            ▲                   ▲
                            └── U (unmeasured) ─┘
```

PD and its treatment (especially levodopa) change blood methylation, so ordinary
methylation–PD associations can't be interpreted causally. Germline genotype is
fixed at conception and is not changed by disease or treatment.

> **Data access.** The cohort data (PPMI, PEG) are individual-level and under data
> use agreements. None of it is in this repository: no genotypes, methylation,
> phenotypes, identifiers or per-sample results. Only code, configuration templates
> and documentation are committed. Paths are set in a local, git-ignored
> `config/config.yaml`.

## Data

| Source | Role | Notes |
|---|---|---|
| PPMI (EPIC v1 methylation, WGS → HRC r1.1 imputation) | cis-mQTL exposure; later one-sample analyses | baseline methylation: 69 controls, 213 cases (as analysed) |
| PEG (450K methylation, array → HRC r1.1 imputation) | cis-mQTL exposure; later one-sample analyses | PEG1: 231 controls, 312 cases (as analysed); PEG2: 209 cases |
| Nalls et al. 2019 PD GWAS, GWAS Catalog GCST009325 | primary outcome | 15,056 cases + 18,618 UKB proxy cases vs 449,056 controls; GRCh37 |
| Nalls et al. 2019, GCST009324 | sensitivity outcome | no proxy cases (15,056 vs 12,637) |
| 1000 Genomes phase 3 EUR (n = 503) | LD reference for clumping | GRCh37 |

All coordinates are GRCh37/hg19. The upstream mQTL, meta-analysis and longitudinal
mQTL pipelines live in the companion PD-QTLs project.

## Status

### Phase 0: toolkit recon (done)

See [`docs/toolkit_capabilities.md`](docs/toolkit_capabilities.md). CausalFM's only
working IV checkpoint is binary-instrument / binary-treatment, and no
continuous-treatment model exists. The plan is therefore:
- **Primary PFN approach:** TabPFN as the nuisance learner inside a continuous-exposure
  IV estimator (DML-IV / control function).
- **Comparator:** CausalFM-IV on dichotomised Z and X. Its estimand differs, so it is
  not compared like-for-like.

### Upstream QTL fixes (PD-QTLs, done 2026-11)

Before Phase 1 we found and fixed two bugs in the PEG mQTL pipeline:
1. **Sample misalignment.** Genotype columns were in a different order from the
   methylation and covariate columns, so the regression paired different people.
2. **Allele coding.** PEG counted the REF allele, PPMI the ALT allele, so PEG and
   PPMI effects had opposite signs (correlation −0.97).

After the fixes and re-runs, lead mQTL signs agree 100% across cohorts. The PEG/PPMI
meta-analysis, the PPMI longitudinal mQTL analysis and the mQTL×metQTL overlap were
then re-run.

### Phase 1: nominate CpGs by two-sample MR (done 2026-11-17)

Pipeline in `scripts/R/` (run from the repo root with `conda activate pd-qtl`):

| Step | Script | What it does |
|---|---|---|
| 1 | `01_exposure_candidates.R` | cis-mQTL pairs at p < 5×10⁻⁸ per exposure dataset; drops SNPs within 50 bp of the CpG (probe artefacts); attaches REF/ALT and allele frequency; requires identical alleles across meta-analysed cohorts |
| 2 | `02_harmonise_outcome.R` | matches each SNP to the GWAS on chr:pos + alleles (swaps, strand, palindromic SNPs resolved by frequency or dropped, allele-frequency discordance filter) |
| 3 | `03_clump.R` | greedy LD clumping **separately for each CpG** (r² < 0.001, 1000G EUR) |
| 4 | `04_mr.R` | Wald ratio (1 instrument), IVW with multiplicative random effects (≥ 2), weighted median and MR-Egger (≥ 3), Steiger direction check, Benjamini–Hochberg FDR across CpGs |
| 4a | `04a_methylation_sd.R` | (run before step 4) SD of each CpG's methylation in the people analysed in each cohort's mQTL run (and the SD after the mQTL covariates, for comparison with GoDMC), so step 4 can report ORs per SD |
| 5 | `05_regional_mqtl.R` | refits **untruncated** regional cis-mQTL statistics (±1 Mb) for the MR hits, for colocalization. Same model as PD-QTLs; reproduces its output to machine precision |
| 6 | `06_coloc.R` | coloc.abf (single causal variant) per hit CpG; p12 = 5×10⁻⁶ (1×10⁻⁵ as sensitivity) |
| 7 | `07_coloc_susie.R` | coloc-SuSiE (several causal variants): PEG1-controls mQTL with in-sample LD, GWAS with 1000G EUR LD; `07_coloc_susie.R nalls2019_noproxy nalls2019` runs the no-proxy GWAS on the primary hits |
| 8 | `08_inhouse_gwas.R` | in-house PD GWAS (PLINK2 Firth logistic, European ancestry; sex, age, 5 PCs): PPMI 487 vs 182 (395 vs 182 without genetic-cohort cases), PEG 428 vs 217 |
| 9 | `09_results_table.R` | consolidated table of primary hits: MR, sensitivity, crossed replication, coloc, evidence tier, and the required metadata (sample, timepoint, covariates, instrument strength, IV assumptions) |
| 10 | `10_mapt.R` | (run before step 9) MAPT H1/H2: instrument LD with the H2 tag (rs8070723), H2-conditional mQTL (exact, in-sample) and GWAS (approximate, 1000G EUR LD), conditional MR and coloc |
| 11 | `11_shared_instruments.R` | (run before step 9) groups hits whose instruments are the same SNP or in LD r² ≥ 0.8; co-methylation in controls, mQTL–mQTL coloc, independent-instrument count (MVMR feasibility), 450K gene annotation |
| 12 | `12_probe_snps.R` | (run before step 9) maps each hit's 50-mer probe onto hg19 and lists SNPs inside the probe body; flags hits whose instrument is in LD (r² ≥ 0.8, 1000G EUR) with a probe-body SNP, where the mQTL may be partly a hybridisation artefact |
| 13 | `13_cis_mr_regional.R` | (sensitivity, after step 9) cis-MR with **correlated regional instruments**: all SNPs in the ±1 Mb window with controls-meta mQTL p < 1e-4, light LD prune (r² < 0.9), LD from 1000G EUR. PCA-IVW (Burgess et al. 2017) with a heterogeneity Q test, and PC-GMM (`MendelianRandomization::mr_pcgmm`) |
| 14 | `14_godmc.R` | (sensitivity, after step 9) GoDMC (27,750 Europeans, blood) as an external first stage, through its REST API (only public CpG/SNP IDs are sent): (1) instrument replication; (2) three-sample MR with our instruments and GoDMC βx; (3) for the hits, GoDMC's own strongest cis SNP as the instrument, with its 1000G EUR LD to ours |
| 15 | `15_sex_interaction.R` | (sensitivity, after step 9) SNP × sex interaction on methylation for every hit's instrument (controls meta; controls + cases as sensitivity). Tests the first stage only |
| 16 | `16_eqtl_coloc.R` | (interpretation, after step 9) does each hit's methylation signal share a causal variant with nearby gene expression, and that expression with PD? eQTLGen whole blood (n ≈ 31,700; full cis statistics) with coloc.abf for mQTL–eQTL, eQTL–PD and mQTL–PD on one SNP set, plus the direction chain at the instrument; OneK1K single-cell PBMC credible sets (eQTL Catalogue r7) for cell-type attribution |
| 17 | `17_probe_artefact.R` | (vetting, after step 12) for hits flagged by step 12 (probe-body SNP in LD with the instrument): per-allele effects on raw **probe intensities** from the PPMI IDATs (methylated vs unmethylated signal, total), compared with the change a pure methylation shift would produce, to separate real methylation from hybridisation artefacts; neighbouring CpGs' mQTLs and co-methylation; for clean neighbours (no common SNP near the CpG) carrying the same mQTL, MR, coloc and a three-trait coloc with eQTLGen |
| 18 | `18_clean_neighbour_ppmi.R` | (vetting, after 17) the clean neighbouring CpGs read from the PPMI IDATs (probes PPMI's QC had masked): why the probe was masked, detection, 450K/EPIC design match, first stage in PPMI controls and cases, intensity pattern |
| 19 | `19_pooled_first_stage.R` | (sensitivity, after 4 and 17) first stage of every hit in cases as well as controls: case-vs-control test (IV assumption 6), cases/controls ratio as a winner's-curse check, Wald ratios with the cases-only and pooled first stage |
| 20 | `20_peg_idat_check.R` | (vetting, after 17–18) steps 17–18 repeated in PEG's raw 450K IDATs: intensity calls for the flagged hits and clean neighbours, raw vs processed beta, adjustment for control-probe PCs |
| 21 | `21_locus_coloc_by_cohort.R` | (vetting, after 4a, 9 and 17) at loci rescued by a clean neighbour in step 17: every CpG within 10 kb associated with the instrument (either array), refitted regionally in each cohort (PEG1 and PPMI, controls and cases) and colocalized with PD. Separates replication in people not used to select the CpG from the discovery sample |

Design choices:
- **Exposure.** The primary exposure is the PEG1 + PPMI **controls** mQTL meta-analysis.
  Case methylation is measured after diagnosis and treatment, so the first stage may
  differ in cases (CLAUDE.md, assumption 6). Sensitivity exposures: cases meta,
  PEG1 controls alone, PPMI controls alone.
- **Effect scale.** The raw estimate is the log-OR of PD per 1.0 change in methylation
  beta-value. The headline is the **OR per SD** of the CpG's methylation in the mQTL
  samples (step 4a; pooled within-cohort SD for the meta-analysis), which doesn't depend
  on array normalisation and makes CpGs comparable. The OR per 0.1 beta-value (10
  percentage points) is reported alongside.
- **Instrument availability.** Harmonising before clumping means clumping picks among
  SNPs present in the GWAS. That is an availability criterion, not an outcome-p-value
  one. About 2% of exposure SNPs are missing from or dropped by the GWAS
  harmonisation.

First results (primary: controls meta × GCST009325):
- 12,778 CpGs tested. After clumping, 99.6% have a single independent cis instrument,
  so estimates are almost all Wald ratios. Pleiotropy-robust MR methods need ≥ 3
  instruments and are mostly not applicable; colocalization has to carry that check.
- 44 CpGs pass FDR < 0.05 (27 Bonferroni), grouped into 14 loci.
  - Half of the loci are known Nalls 2019 PD risk loci, including the MAPT H1/H2
    region, which is flagged for special care.
  - All 44 keep their direction and p < 0.05 in the no-proxy GWAS.
  - They also keep their direction with case-derived and single-cohort mQTLs.
- Genomic inflation of the per-CpG MR statistics: λ ≈ 1.2.

Colocalization. A Wald ratio from one SNP can't tell a shared causal variant from
separate signals in LD, so each hit is tiered by coloc:

| Tier | Meaning | CpGs | Loci |
|---|---|---|---|
| A | shared variant: coloc-SuSiE H4 ≥ 0.8, or coloc.abf H4 ≥ 0.8 where SuSiE had no credible set | 5 | 5 |
| B | moderate shared-variant support (H4 0.5–0.8) | 11 | 4 |
| C | distinct signals (H3 favoured), i.e. likely LD confounding | 28 | 5 |

- The largest known PD loci among the hits (including MAPT and SNCA) fall in tier C,
  even with multi-signal SuSiE.
- Several tier A/B loci rest on sub-genome-wide PD signals, where SuSiE finds no
  GWAS credible set. They depend on coloc.abf and need replication (12 of the 16 tier
  A/B CpGs; `tier_basis` in `primary_hits.tsv`).
- Fragile SuSiE calls. coloc.susie's H4 for a credible-set pair is roughly
  500·S/(1 + 500·S), where S is the probability that both signals sit on the same SNP,
  so H4 ≥ 0.8 needs only S ≈ 0.01. Step 7 now reports each pair's credible-set size, span,
  purity and S, and step 9 flags tier A/B SuSiE calls as `coloc_fragile` when the sets
  share no SNP, S < 0.05, a set is diffuse (> 10 SNPs or > 100 kb), or coloc.abf favours
  distinct signals. 3 of the 4 SuSiE-based tier A/B CpGs are flagged:
  - the 16p11.2 tier A and tier B calls: S of 0.018 and 0.007, a diffuse mQTL credible set
    (PEG1 controls only), and coloc.abf on the controls meta favours distinct signals;
  - one tier B call where both credible sets cover the same ~130 kb LD block (S = 0.006),
    so the shared variant can't be localised.
  Only one tier A call has compact, overlapping credible sets (S = 0.135). The flag
  doesn't change the tier.
- Sensitivity, coloc-SuSiE with the no-proxy GWAS (GCST009324) on the same 44 hits.
  The tiers are not changed by it:
  - Where the primary run found a shared variant, the no-proxy run agrees: both tier A
    SuSiE calls stay H4 ≥ 0.9. Of the two tier B SuSiE calls, one stays moderate and
    the other loses its GWAS credible set.
  - 18 of the 25 SuSiE-distinct (H3) CpGs stay distinct. 3 lose their GWAS credible
    set. 1 single-CpG locus moves from H3 0.78 to H4 0.70, which is unstable, so it stays
    tier C.
  - The other 2 that move are the tier C partners in the 16p11.2 instrument group. With
    the no-proxy GWAS they colocalize (H4 0.93) like their tier A partner, because the
    GWAS credible-set lead moves about 9 kb. That supports treating the group as one
    nomination.
  - The tier A/B CpGs that rely on coloc.abf still have no GWAS credible set, as
    expected with fewer cases.

Probe-body SNPs (step 12). Instruments are always more than 50 bp from the CpG, so
none lies in a probe, but an instrument can be in LD with a SNP that does. 11 of the 44
hits have a SNP inside the probe body, and for 7 it is in LD (r² ≥ 0.8) with the
instrument: 2 tier A CpGs, 1 tier B and 4 tier C. For one tier A CpG the in-probe SNP is
the regional mQTL lead. The array data can't separate a hybridisation artefact from a
real methylation effect on the same haplotype, so these hits carry a `probe_snp_ld`
flag. The tier isn't changed. No probe-body SNP sits at the CpG or at the Type I
extension base, the positions most likely to distort the beta-value.

Regional cis-MR (step 13, added 2026-12-03). A Wald ratio uses one clumped SNP. Here each
hit is re-estimated from all of its associated regional SNPs, kept correlated and modelled
with an LD matrix (median 21 SNPs, 16 principal components per CpG). If one causal effect
explains the CpG–PD link, every component should imply the same ratio. The heterogeneity Q
test checks this, and it is evidence independent of colocalization:

| Tier | CpGs tested | Same direction as Wald ratio | PCA-IVW p < 0.05 | Heterogeneous (Q p < 0.05) |
|---|---|---|---|---|
| A | 4 of 5 (1 has only 2 SNPs) | 4 | 4 | 2 |
| B | 11 | 11 | 9 | 2 |
| C | 28 | 28 | 18 | 26 |

- Heterogeneity tracks the coloc tiers. Nearly every tier C CpG is heterogeneous, which
  fits the colocalization result that their PD and mQTL signals are distinct.
- The 7-CpG tier B regulatory unit is homogeneous across 18–36 SNPs per CpG (Q p
  0.24–0.91), with estimates matching the Wald ratios. That is more support than its
  moderate coloc H4 alone gives.
- Two tier A calls are heterogeneous:
  - the coloc.abf-based call at TMEM175, a locus with several known PD signals, where a
    single-variant coloc can be misled;
  - one of the fragile 16p11.2 SuSiE calls.
  These deserve more cautious wording.
- Caveat: one LD matrix (1000G EUR, n = 503) is used for statistics from other samples.
  At loci with very large GWAS z-scores, small LD errors can inflate Q. The test is most
  informative at moderate-signal loci, where the tier A/B hits are. A calibration on
  non-hit CpGs is pending.
- PC-GMM agrees in direction wherever it fits (37 of 43). Its over-dispersion estimate is
  unstable at these sample sizes and is not used.

GoDMC as an external first stage (step 14, added 2026-12-03). GoDMC effects are in SD
units of rank-transformed methylation, so GoDMC-based estimates are compared with ours by
direction and significance, and are never pooled with ours.
- **Instruments replicate almost perfectly.** 96% of our 12,826 instruments are in GoDMC's
  results; the missing 4% are spread evenly across instrument strength, so they are most
  likely SNPs absent from GoDMC's SNP set. Of those found, 99.98% have the same direction of
  effect on methylation, and all but 3 reach p < 5×10⁻⁸.
- **Instrument strength agrees too.** Our instruments all have |z| ≥ 5.45 (selected at
  p < 5×10⁻⁸), so a correlation of z across both signs mostly restates the sign agreement
  (Pearson 0.94). The informative measure is agreement in strength within each sign:

  | ours vs GoDMC | Pearson | Spearman |
  |---|---|---|
  | z, all instruments (mostly sign agreement) | 0.94 | 0.96 |
  | z, positive / negative instruments separately | 0.77 / 0.76 | 0.83 / 0.83 |
  | \|z\| | 0.77 | 0.83 |
  | \|z\| / √n (GoDMC n varies by SNP, 5,102–27,750) | 0.80 | 0.87 |

  Our z-scores come from ~300 people (sampling noise ±1 around a median of 9.4) and are
  inflated by selection, both of which attenuate these correlations.
- **Three-sample MR** (our instruments, GoDMC βx) keeps all 43 testable hits at FDR < 0.05.
  For a single-SNP Wald ratio, z = βY / se_Y whatever βx is used, so this corrects the
  effect size for first-stage winner's curse but is not an independent test of the
  association.
- **GoDMC's own lead SNP as the instrument** (primary hits). For 30 of 44 hits the GoDMC
  lead is in high LD (r² ≥ 0.8) with our instrument, so it confirms the same signal with a
  different tag. 39 of 42 testable hits replicate (same direction, p < 0.05). The 3 that
  don't are one tier A and two tier B CpGs. For each, GoDMC's lead is in low LD with
  our instrument (r² 0.04–0.08) and has no PD association (p 0.38–0.62). The CpG's main
  mQTL in a large sample doesn't track PD, which argues against a causal effect of that
  CpG. Two of these three also rested only on coloc.abf with a sub-genome-wide GWAS signal,
  and one was heterogeneous in step 13.
- Replication with a SNP in the same LD block can't separate a causal CpG from LD
  confounding, so tier C hits replicate too. Separating them is the job of coloc and step 13.

Sex as an effect modifier of the first stage (step 15, added 2026-12-03). For each hit's
instrument: methylation ~ dosage × female + mQTL covariates, per cohort, then
fixed-effect meta-analysis. PPMI's mQTL model had no sex covariate, so sex was added there.
- **No evidence of modification.** Controls (131 women, 169 men): 0 of 46 instrument–CpG
  pairs at interaction p < 0.05 (2.3 expected by chance; lowest p = 0.051). Controls +
  cases (341 / 484): also 0. The women/men first-stage ratio has median 0.88 (controls) and
  0.95 (all).
- **Low power.** With 80% power at a Bonferroni threshold the controls can only detect an
  interaction about 0.84 times the size of the mQTL effect itself (0.55 with cases), i.e. an
  instrument that barely works in one sex. This is a sensitivity analysis, not a finding.
- The outcome side wasn't pursued: the sex-stratified PD GWAS (Blauwendraat et al. 2021)
  found no sex-specific loci and a male–female genetic correlation of 0.88.

Expression as the route from methylation to PD (step 16, added 2026-12-03). Primary
resource eQTLGen (bulk whole blood, the tissue of our methylation); OneK1K single-cell
PBMC credible sets for cell types. Coloc priors as step 6 (p12 = 5×10⁻⁶). A CpG–gene pair is
"consistent with mediation" if methylation–expression, expression–PD and methylation–PD
all have H4 ≥ 0.8; moderate if the first two have H4 ≥ 0.5.
- 400 genes tested across the 44 hits (genes with eQTL p < 1e-5 in the CpG's region). 33
  of 44 hit CpGs share a causal variant with some gene's expression at H4 ≥ 0.5 (26 at ≥ 0.8).
- **FDFT1 (tier A): all three shared** (H4 0.91 / 0.81 / 0.99). Higher methylation goes
  with lower FDFT1 expression, and higher FDFT1 expression with higher PD risk (log-OR
  0.14 per SD), which matches the protective methylation effect (OR 0.64 per 0.1). In
  OneK1K the instrument tags FDFT1 credible sets in B (naive, memory), CD4 and CD8 effector
  memory T and NK cells, in line with Hong et al. 2025.
- **KRTCAP3 unit (tier B): moderate.** All 7 CpGs share a variant with KRTCAP3 expression
  (H4 0.62–0.94), and KRTCAP3 expression with PD (H4 0.76). Directions again chain up
  (methylation ↓ expression, expression ↑ risk, methylation protective). The dense 2p23
  locus also co-regulates SNX17 and EIF2B4, so the gene isn't uniquely identified. OneK1K:
  CD4 naive and central memory T cells, as in Hong et al.
- **TMEM175 (tier A) and LMBRD1 (tier B): moderate** (methylation–expression H4 0.64 and
  0.52, expression–PD 0.75). For TMEM175 the chain matches the risk-raising methylation
  effect. Neither gene has a OneK1K credible set, so no PBMC cell type can be named.
- **STX1B / ZNF668 (16p11.2):** methylation and PD each colocalise with a nearby lncRNA
  (RP11-146F11.1; H4 0.77–0.97 and 0.99), but coloc.abf for methylation–PD stays low
  (0.05–0.14), so the triangle doesn't close. These were the fragile SuSiE-only calls.
- **PTCH1 (tier B):** methylation shares a variant with PTCH1 expression (H4 0.94), but
  expression does not share with PD (H4 0.01). No support for an expression route; PTCH1
  also failed the GoDMC lead-SNP check.
- **Tier C behaves as expected.** At SNCA, DGKQ and 17q21 (MAPT) methylation often shares
  a variant with expression of the local gene (e.g. SNCA H4 1.00), but neither shares with
  PD (H4 ≈ 0). The methylation–expression signal is real; it's just not the PD signal.
- One instrument per CpG means this is consistent-with-mediation evidence, not a mediation
  estimate (multivariable MR isn't identifiable).

Probe artefacts (steps 17, 18 and 20, 2026-12-04 to 12-08). Seven hits have a probe-body
SNP in LD with their instrument (step 12). In carriers a mismatched probe can change the
measured beta-value with no change in methylation, and neither coloc nor GoDMC (same
probe) can detect it. Raw intensities can. A real methylation change leaves the total
(methylated + unmethylated) signal unchanged and moves the two signals by predictable
amounts: at a CpG with beta 0.1, a 0.01 drop changes the methylated signal by about −10%
and the unmethylated by only +1%. A mismatch changes the total. Per allele of the probe
SNP, in 358 PPMI (EPIC) and 605 PEG (450K) arrays:

| Hit (tier) | Total signal, PPMI / PEG | Call, both cohorts |
|---|---|---|
| FDFT1 TSS CpG (A) | −16% / −22% (unmethylated signal falls where a methylation change would raise it) | artefact-like |
| OR3A4 (A) | −23% / −21% | artefact-like |
| HSPA12A (B) | +16% / +14% | mixed (methylation shift plus probe effect) |
| SNCA (C) | unchanged | methylation-like |
| 17q21 CpGs (C) | 2 shifted 5–17%, 1 unchanged | 2 artefact-like, 1 methylation-like |

Every call agrees between the two cohorts and platforms. (The first version of the rule
required the unmethylated signal to move significantly, which a real change at a low-
or high-beta CpG can't show; revised 2026-12-08.)

- **FDFT1 survives through a CpG in its gene body.** The TSS CpG is an artefact. A CpG
  3.5 kb into the FDFT1 gene body, with no common SNP in its probe, carries the same mQTL.
  PPMI's QC dropped it only because SeSAMe masks it for a SNP that is common globally but
  0.1% in Europeans; it is detected on every array. In PEG1 controls it gives MR OR 0.68
  per 0.1 (FDR 0.024, PEG1-only analysis), coloc H4 0.89, and methylation, FDFT1
  expression and PD share one variant (H4 0.85 / 0.81 / 0.89), with the same direction
  chain as before.
- **Its mQTL replicates.** It appears in independent PEG1 cases and PEG2 cases, and in
  PPMI. The intensity pattern matches a methylation change in PEG and, with its lead SNP,
  in PPMI. With the hit's instrument, PPMI shows a 3% dip in total signal (p 0.01), a minor
  caveat.
- **Its effect size depends on the scale.** On raw intensities it is −0.009 to −0.012 per
  allele in PEG and −0.005 in PPMI (about 1.8 SE apart). PEG's processed beta-values are
  about 1.6× the raw ones for this probe (normalisation), and the PEG1 controls where it
  was found are larger than the cases (winner's curse). Control-probe PCs change nothing.
  GoDMC has no result for it.
- **OR3A4 leaves the robust core.** Its intensity pattern is an artefact in both cohorts,
  and no clean neighbour carries the signal (an open-sea CpG with no co-methylated
  neighbours).
- The PEG IDATs cover 605 of about 750 mQTL participants: 18 slides were missing from the
  shared copy, spread across PEG1 and PEG2.

First stage in cases (step 19). All 46 hit pairs replicate in cases (same direction, all
p < 0.05, 45 at p < 5×10⁻⁸). The median cases/controls ratio is 0.97, so the controls'
first stage isn't inflated on average. No pair differs between cases and controls after
Bonferroni correction (7 at p < 0.05, 2.3 expected; KRTCAP3 nominally stronger in
cases). Wald ratios with the pooled first stage barely move. The FDFT1 gene-body CpG is
the exception: its cases/controls ratio is 0.58, as expected for a CpG chosen because it
was strongest in PEG1 controls.

Colocalization at FDFT1 in every cohort (step 21). The locus has 10 CpGs within 10 kb
associated with the instrument (3 on the 450K, the rest EPIC-only, so measured only in
PPMI), refitted in each cohort:
- **The gene-body CpG's coloc replicates in people not used to select it:** PEG1 cases
  H4 0.90 (PEG1 controls 0.89). Its first stage there is −0.013 vs −0.022, so the Wald
  OR is stronger, not weaker: 0.70 per SD (0.80 in PEG1 controls). PPMI's processed data
  don't have it.
- **Two EPIC-only CpGs in the FDFT1 5′ UTR shore (~1.8 kb from the gene-body CpG) also
  colocalize, in PPMI cases** (H4 0.90 each, n = 213; 0.73 and 0.04 in PPMI controls,
  n = 69). This is independent support from another cohort and other probes, but in
  post-diagnosis methylation and not yet probe-checked (both are in SeSAMe's repeat mask,
  rmsk15).
- **The strongest methylation signal at the locus is a different variant.** CpGs at the
  second FDFT1 promoter, ~6.5 kb from the TSS, have the largest mQTLs in every cohort
  (up to −0.11 per allele) but H3 0.75–0.80 wherever n ≥ 213. In PPMI controls
  (n = 69) coloc can't tell them apart (H4 up to 0.93), so single-cohort coloc in
  69 people isn't evidence either way.

Crossed replication with in-house GWAS (independent of Nalls). The in-house GWAS have
fewer than 500 cases, so they test direction, not significance. They use Firth
logistic regression for every variant, since an ordinary fit gave quasi-separated rare
variants (e.g. LRRK2 G2019S in PPMI) absurd log-ORs; the common-SNP instruments are
unaffected: no tier or nominal replication changed, and only 3 estimates near zero
(p > 0.97) switched sign:
- **PPMI mQTL × PEG GWAS:** 96% of CpGs with Nalls-based MR p < 1e-5 (25 of 26) have
  the same direction (cor(z) = 0.78); 92% excluding MAPT.
- **PEG mQTL × PPMI GWAS:** 77–81% same direction (cor(z) ≈ 0.7) once the MAPT region
  is excluded. PPMI's GWAS shows essentially no MAPT effect (lead-SNP log-OR 0.006 vs
  0.24 in Nalls), which reverses the concordance when MAPT is included.

MAPT H1/H2 (17q21.31). 12 of the 44 primary hits lie in the inversion region. The
H2 tag SNP is itself a genome-wide cis-mQTL for 45 CpGs in PEG1 controls, so any
instrument that tags H2 instruments many CpGs (and genes) at once:
- 6 of the 12 CpGs have instruments in near-complete LD with H2 (r² 0.86–0.99), and no
  mQTL is left once H2 is conditioned on. Their MR estimates are the H2 haplotype effect
  on PD, rescaled per CpG, and can't be attributed to a CpG.
- 2 more have instruments that partly tag H2 (r² 0.74). An H2-independent mQTL remains,
  but it has no PD association after conditioning (coloc H3 ≥ 0.86).
- The remaining 4 have instruments in weak LD with H2 (r² 0.10–0.14). Their MR signal
  mostly disappears when the GWAS is conditioned on H2 (p 0.03–0.79). For 3 of them,
  coloc on the conditional statistics favours distinct signals (H3 ≈ 1). The fourth has
  no conditional mQTL at p < 5×10⁻⁸ left to test.
- So no MAPT CpG has evidence independent of the H1/H2 haplotype. All 12 stay tier C.
- In-house GWAS: the H2 log-OR is +0.12 (SE 0.21) in PPMI and −0.09 (SE 0.16) in PEG,
  vs −0.24 (SE 0.03) in Nalls. Both are compatible with Nalls given their size; the
  PPMI reversal is consistent with chance, not a data error.

Shared instruments. CpGs whose instruments are the same SNP, or SNPs in strong LD,
get Wald ratios that are one PD signal rescaled by each CpG's mQTL effect, so MR can't
say which CpG (if any) matters:
- The 44 primary hits form **22 instrument groups**: 16 single CpGs and 6 groups of
  2–8 CpGs (28 CpGs in all). The group, not the CpG, is the unit of nomination.
- Multivariable MR is not possible for any group: each has only 1–2 mutually
  independent instruments (r² < 0.01) for 2–8 CpGs.
- The groups look different:
  - One group is 7 CpGs within 1 kb that share their mQTL causal variant (mQTL–mQTL
    coloc H4 0.81–0.93) and are strongly co-methylated (residual r 0.58–0.98). It's one
    regulatory unit. It accounts for 7 of the 11 tier B CpGs.
  - One group is 3 CpGs spread over 116 kb. They share an mQTL variant (H4 0.94) but
    are not co-methylated (r ≈ 0), so one variant acts on each CpG separately. One of the
    three is tier A, the other two tier C. The tier A CpG can't be singled out from the
    other two.
  - The two groups at SNCA and TMEM175 share an mQTL variant within each group and are
    tier C.
  - The two MAPT groups are linked through H1/H2 LD (see above).
- By group, the tiers are: A 5 groups (7 CpGs), B 5 groups (11), C 12 groups (26).

These are **nominations, not causal claims**. Phase 1 checklist:
- [x] Colocalization (coloc.abf, coloc-SuSiE).
- [x] Crossed replication with in-house GWAS.
- [x] Results table with sample, cohort, methylation timepoint, covariates, instrument
      strength and the IV assumptions relied on (`results/phase1/tables/`).
- [x] CpGs sharing one instrument (`results/phase1/shared_iv/`, `tables/instrument_groups.tsv`).
- [x] MAPT H1/H2 handling (`results/phase1/mapt/`).
- [x] Coloc-SuSiE with the no-proxy GWAS (sensitivity). Not run for other exposures:
      in-sample LD from PPMI controls (n = 69) is too noisy for SuSiE.
- [x] Regional cis-MR with correlated instruments (step 13).
- [ ] Calibrate the step 13 heterogeneity test on non-hit CpGs.
- [x] GoDMC (n = 27,750, blood mQTL meta-analysis) as an external first stage (step 14).
- [x] Sex × instrument interaction on the first stage (step 15): null, low power.
- [x] Expression integration: eQTLGen coloc and OneK1K cell types (step 16).
- [x] Probe-intensity check of probe-SNP-flagged hits in PPMI and PEG IDATs (steps 17, 18, 20).
- [x] First stage in cases: replication and case-vs-control test (step 19).
- [ ] Optional, not blocking: a larger PEG GWAS. PD status, sex and age are currently
      available only for the 807 methylation-study participants (760 with ancestry PCs,
      645 European), not for all 1,840 genotyped. Data access was scoped to mQTL
      analyses; the full phenotypes could be requested.

Code readability (2026-12-01). All Phase 1 scripts were rewritten for readability: a
header for each step explaining why it exists, descriptive names, named constants, and
comments on the reasoning. Each was checked by running the old and new versions side by
side. Every output data file is byte-identical; only log files differ, by run paths and
timestamps.

Publication. Phase 1 is being written up as a standalone paper. Phases 2 and 3 will follow
separately.

### Phase 2: semi-synthetic benchmark (second pass done 2026-12-01)

Real genotypes, methylation and covariates (PEG1, n = 543), with simulated outcomes. The
simulations cover nonlinear and heterogeneous effects, unmeasured confounding, weak
instruments, pleiotropy and a control-function violation. Methods compared: 2SLS, DML-IV
(gradient boosting / TabPFN), a nonparametric control function (gradient boosting /
TabPFN), and CausalFM-IV on dichotomised data. Design and full results:
[`docs/phase2_design.md`](docs/phase2_design.md).

Second pass (9 scenarios × 200 replicates):
- **2SLS** is close to median-unbiased with about 95% coverage in every valid-IV scenario,
  including weak instruments.
- **CF-TabPFN** ties 2SLS in the base scenario (RMSE 0.137 vs 0.138) and has lower RMSE
  under the null, a threshold effect and sex heterogeneity. Under weak instruments it
  trades bias for variance and is pulled toward the confounded estimate (bias +0.26 with
  strong confounding). It has no interval yet.
- **DML** gives no gain over 2SLS. **CF-GBM** and **CausalFM-dichot** leave confounding
  in (bias +0.12 and +0.21 under the null).
- No method recovers the simulated sex difference at n ≈ 540.
- So far, the case for a PFN over 2SLS at these sample sizes is modest.

### Phase 3: one-sample application (planned)

Run the best methods on the Phase 1 shortlist in PPMI and PEG separately (status and
progression), then meta-analyse. To avoid winner's curse, discover in one cohort and
apply in the other.

## Layout

```
config/config.example.yaml   paths + thresholds (copy to config.yaml, git-ignored)
scripts/R/                   Phase 1 MR pipeline (phase1_lib.R + numbered steps)
scripts/py/                  PFN / CausalFM wrappers; Phase 2 simulation (phase2_lib.py, phase2_run.py, phase2_summary.py)
docs/                        toolkit capabilities, Phase 1 flowchart and output spec, Phase 2 design (phase2_design.md)
data/                        symlinks to raw + PD-QTLs outputs (git-ignored)
results/                     all outputs (git-ignored)
```

See [`CLAUDE.md`](CLAUDE.md) for the full analysis plan, the IV assumptions checked
at each step, and the known data gotchas.
