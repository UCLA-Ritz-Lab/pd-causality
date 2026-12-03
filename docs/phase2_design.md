# Phase 2 design: semi-synthetic benchmark

Started 2026-11-28. Status: pilot done (40 replicates × 7 scenarios). Second pass (`pass2`) done
2026-12-01: 200 replicates × 9 scenarios, 23 h as one local process, peak RAM 1.0 GB, no failed fits.
Results are below. Phase 2 is paused while Phase 1 is written up.

## Question

In samples the size of PPMI and PEG (hundreds of people), with one real cis-mQTL
instrument per CpG, do TabPFN-based IV estimators or the CausalFM IV checkpoint estimate the
causal effect of methylation on an outcome better than classical IV? "Better" means bias,
RMSE, 95% interval coverage and runtime. The benchmark also covers effect shapes and
heterogeneity that 2SLS cannot represent.

## Data (decided 2026-11-28)

- **Base sample:** PEG1 cases + controls pooled (n = 543, 450K array, one platform). The
  outcome is simulated, so real PD status is not used. Cases are included only to enlarge
  the sample. Their methylation is post-diagnosis, so the first stage may differ by group,
  and per-group F is reported for each pair.
- **PPMI-sized samples:** subsamples of n = 300 drawn without replacement (scenario
  `small_n`).
- **Covariates W:** sex, age, 6 cell types, ancestry PCs 1–5, as in the PEG mQTL model.
- **Instrument–CpG pairs** (`scripts/R/phase2_01_dataset.R`, all real):
  - 10 "shortlist" pairs: the lead instrument of each Phase 1 tier A/B instrument group.
    Pooled first-stage F is 53–1,196 (median about 100).
  - 8 "weak" pairs: random CpGs whose PEG1-controls lead mQTL has p of 1e-6 to 1e-3. They
    are kept only if pooled F is 5–20 and the direction matches in cases and controls
    (pooled F 7–17).
  - Pairs selected on controls p alone mostly failed to replicate in cases (F ≈ 1). They
    were winner's-curse flukes rather than weak instruments, so the selection uses pooled F.
  - The refit first stage reproduces the PD-QTLs cis-file sign for every pair, which guards
    against stale genotype files.
- The individual-level extract lives in `results/phase2/data/` (git-ignored, local only).
  It holds row numbers only, no participant IDs.

## Simulation

Real X and Z are kept as they are. Unmeasured confounding is built from the real
methylation residual (decided 2026-11-28; this is the CLAUDE.md option "U from a held-out
component of real X"):

- R = X − E_lin[X | Z, W], fitted once in the pooled sample. R is orthogonal to Z and W.
- U = ρ · std(R) + √(1 − ρ²) · ε. U is unmeasured, and corr(U, R) = ρ.
- Y = f(Xs) · (1 + het · sex) + h(W) + α · U + γ · Zs + noise, where Xs is X standardised.
  h(W) has age (with a quadratic term), sex and monocyte terms.
- **Estimand:** θ = average derivative of the structural function over the sample's X, in
  Y-SD units per SD of methylation. Per 0.1 beta-value = θ × 0.1 / sd(X).

- **Residual sign flip (from the second pass, `Scenario.flip`, default on).** Each replicate
  uses X* = X̂ + s·R with s_i = ±1 at random, and builds U from s·R. Without the flip, R is
  exactly orthogonal to Z in-sample, so Z'U has no confounded part and the first stage is the
  same in every replicate. The pilot ran without it: 2SLS then over-covered (100% in `weak`),
  and the chance first-stage error correlated with U, which drives weak-instrument problems,
  was missing. With the flip, Z'(s·R) varies like the first-stage sampling error of a fresh
  sample (keeping each person's |residual|, so heteroscedasticity by genotype is preserved),
  and F varies across replicates (weak pairs: 10th–90th percentile about 4–23). X is then a
  semi-real copy: real X̂ and real residual sizes, random residual signs.

Z is independent of U by construction, so the instrument is valid unless γ ≠ 0. The
control-function assumption (X = m(Z, W) + V with U depending on Z only through V) also
holds by construction.

| Scenario | Change from base | Tests |
|---|---|---|
| base | linear f, θ = 0.25, ρ = 0.6, α = 0.5, shortlist pairs, n = 543 | reference |
| null | θ = 0 | type I error, coverage |
| threshold | no effect below the median, slope 2θ above | nonlinearity (average derivative still θ) |
| weak | weak pairs (F ≈ 7–17) | weak-instrument bias, coverage |
| pleiotropy | γ = 0.05 per SD of Z, times the sign of the first-stage slope (from pass 2, so the bias doesn't cancel across pairs) | exclusion violation |
| small_n | n = 300 subsamples | PPMI-sized samples |
| het_sex | het = 0.5 (effect 1.5θ in women, 0.5θ in men) | effect heterogeneity |
| weak_strong_conf (pass 2) | weak pairs, ρ = 0.9, α = 1 | weak instruments under strong confounding |
| cf_misspec (pass 2) | X* += 0.75·π·(Z − Z̄)·η; U = 0.6·std(R*) + 0.6·η + √0.28·ε | control-function assumption violated, IV still valid |

Also defined, not in the pilot: `quadratic`, `no_confounding`, `strong_confounding`. Still
to add: a **binary outcome** (PD status). It needs the estimand fixed first: a marginal risk
difference per SD versus a log-OR, which are non-collapsible (CLAUDE.md IV assumption 7).

## Methods (`scripts/py/phase2_lib.py`)

| Method | What it estimates | Uncertainty |
|---|---|---|
| `2sls` | linear IV with linear W | HC1 sandwich |
| `dml_gbm`, `dml_tabpfn` | partially linear IV DML (Chernozhukov et al. 2018); E[Y\|W], E[X\|W], E[Z\|W] learned by gradient boosting / TabPFN; 2-fold cross-fitting | DML sandwich |
| `cf_gbm`, `cf_tabpfn` | nonparametric control function: V = X − E[X\|Z, W] (cross-fitted), Y ~ g(X, W, V); average derivative and sex-specific derivatives by finite differences (h = 0.25 SD) | none yet (bootstrap is costly with TabPFN) |
| `causalfm_dichot` | CausalFM-IV binary checkpoint with Z = minor-allele carrier, A = methylation above the median, first 10 W columns | none (GMM is predictive, not a CI) |

- `causalfm_dichot` is a **labelled comparator**. Its target is the difference in mean
  structural outcome between the high- and low-methylation halves (`true_dichot_contrast`),
  not θ.
- TabPFN: v2.0.9, CPU, `n_estimators = 1`. That takes about 4–5 s per fit + predict at
  n ≈ 300–400 on 4 cores. One replicate with all methods takes about 60–80 s.

## Metrics (`scripts/py/phase2_summary.py`)

- Per scenario × method: bias, relative bias, empirical SD, RMSE, mean SE, 95% coverage,
  rejection rate (power, or type I error under `null`), and seconds per fit.
- Median bias, median absolute error and the 10th/90th percentiles of F are also reported.
  With one instrument 2SLS has no finite mean or variance, so mean bias and RMSE are unstable
  under weak instruments.
- The naive OLS bias is reported for reference.
- `het_summary.tsv` has the sex-specific derivatives from the control-function arms.

## Second-pass results (2026-12-01; 200 replicates per scenario)

RMSE, with mean bias (median bias where the mean is unstable) and 95% coverage for methods
that report an SE:

| Scenario | 2SLS | DML-TabPFN | CF-TabPFN | CF-GBM | CausalFM-dichot* |
|---|---|---|---|---|---|
| base | 0.138 (+.002), 95% | 0.158 (+.002), 93% | 0.137 (−.013) | 0.111 (+.070) | 0.163 (+.117) |
| null | 0.125 (+.006), 98% | 0.130 (+.005), 97% | **0.103** (+.024) | 0.152 (+.122) | 0.233 (+.213) |
| threshold | 0.187 (−.035), 87% | 0.192 (−.034), 89% | **0.136** (+.011) | 0.123 (+.077) | 0.168 (+.122) |
| weak | 0.480 (median −.004), 96% | 0.594, 98% | **0.227** (+.045) | 0.170 (+.143) | 0.209 (+.165) |
| weak_strong_conf | 2.86 (median −.025), 95% | 1.18, 94% | 0.428 (**+.260**) | 0.605 (+.593) | 1.05 (+1.03) |
| pleiotropy | 0.200 (+.128), 83% | 0.207 (+.117), 82% | 0.164 (+.096) | 0.148 (+.117) | 0.188 (+.148) |
| small_n | 0.168 (−.002), 96% | 0.179 (−.001), 95% | 0.167 (−.024) | 0.120 (+.047) | 0.163 (+.080) |
| het_sex | 0.134 (.000), 97% | 0.146 (−.007), 94% | **0.114** (−.005) | 0.104 (+.068) | 0.155 (+.109) |
| cf_misspec | 0.153 (.000), 95% | 0.163 (.000), 94% | 0.139 (.000) | 0.133 (+.087) | 0.176 (+.127) |

\*Against its own dichotomised target. CF-GBM's low RMSE comes with large bias.

Reading:
- **The sign flip changed the picture.** In the pilot, CF-TabPFN had the lowest RMSE
  everywhere. With realistic first-stage sampling error it ties 2SLS in `base`, and keeps
  an advantage only under `null`, `threshold` and `het_sex`.
- **Weak instruments: CF-TabPFN trades bias for variance.** It halves RMSE in `weak`, but is
  pulled toward the confounded estimate, badly so with strong confounding (+0.26). 2SLS is
  near median-unbiased, with nominal coverage. Lower RMSE alone is not a reason to prefer
  CF-TabPFN there.
- **cf_misspec didn't bite.** CF-TabPFN is unbiased over 200 replicates; the earlier
  8-replicate check (−0.107) was noise. A stronger violation (larger κ) is needed to test it.
- **DML-TabPFN** gives no gain over 2SLS anywhere. **CF-GBM** and **CausalFM-dichot** leave
  confounding in.
- **Pleiotropy** biases every method by about the expected γ/π ≈ +0.12. None of them is
  robust to an exclusion violation with one instrument.
- **Sex heterogeneity** (true difference 0.25): CF-TabPFN estimates 0.05, CF-GBM 0.10.
  Neither recovers it at n ≈ 540.
- **Still missing for CF:** an interval (bootstrap or Bayesian), without which its coverage
  can't be judged.

## Running

```
Rscript scripts/R/phase2_01_dataset.R                  # base data (once)
python scripts/py/phase2_run.py --run pilot --reps 40  # resumable; one process at a time
python scripts/py/phase2_summary.py --run pilot
python scripts/py/phase2_run.py --run pass2 --reps 200 --scenarios pass2   # second pass
python scripts/py/phase2_summary.py --run pass2
```

Run one process at a time. TabPFN uses all 4 cores, and running Phase 1 jobs in parallel
on this machine ran out of memory.
