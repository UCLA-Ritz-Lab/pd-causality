"""Summarise a Phase 2 run: bias, RMSE, coverage, power / type I error, runtime per scenario x method.

  python scripts/py/phase2_summary.py --run pilot
Writes results/phase2/<run>/summary.tsv (and het_summary.tsv for subgroup effects).
The target is true_theta (average derivative per SD of X), except for causalfm_dichot, whose
target is true_dichot_contrast (difference in mean structural outcome, high vs low methylation
half); its row is a labelled comparator, not a like-for-like estimate.
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
ap = argparse.ArgumentParser()
ap.add_argument("--run", default="pilot")
a = ap.parse_args()
odir = ROOT / "results/phase2" / a.run
# keep_default_na=False: otherwise the scenario name "null" is read as missing
d = pd.concat([pd.read_csv(f, sep="\t", keep_default_na=False, na_values=["", "NaN", "nan"]) for f in sorted(odir.glob("*.tsv")) if f.stem not in ("summary", "het_summary")])
d["target"] = np.where(d.method == "causalfm_dichot", d.true_dichot_contrast, d.true_theta)
d["err"] = d.est - d.target
d["cover"] = np.where(d.se.notna(), (d.est - 1.96 * d.se <= d.target) & (d.target <= d.est + 1.96 * d.se), np.nan)
d["reject"] = np.where(d.se.notna(), np.abs(d.est / d.se) > 1.96, np.nan)


def summ(g):
    return pd.Series({
        "reps": g.est.notna().sum(), "fail": g.est.isna().sum(), "median_F": g.F.median(),
        "target": g.target.mean(), "mean_est": g.est.mean(), "bias": g.err.mean(), "median_bias": g.err.median(),
        "rel_bias": g.err.mean() / g.target.mean() if abs(g.target.mean()) > 1e-9 else np.nan,
        "emp_sd": g.est.std(), "F_q10": g.F.quantile(0.1), "F_q90": g.F.quantile(0.9), "rmse": np.sqrt(np.mean(g.err**2)), "mae_median": g.err.abs().median(),
        "mean_se": g.se.mean(), "coverage": g.cover.mean(), "reject": g.reject.mean(),
        "ols_bias": (g.ols - g.true_theta).mean(), "sec": g.sec.mean()})


order = ["2sls", "dml_gbm", "dml_tabpfn", "cf_gbm", "cf_tabpfn", "causalfm_dichot"]
s = d.groupby(["scenario", "method"]).apply(summ, include_groups=False).reset_index()
s["method"] = pd.Categorical(s.method, [m for m in order if m in set(s.method)] + sorted(set(s.method) - set(order)))
s = s.sort_values(["scenario", "method"])
s.to_csv(odir / "summary.tsv", sep="\t", index=False)
pd.set_option("display.width", 220)
print(s.round(3).to_string(index=False))

h = d[d.est_female.notna()] if "est_female" in d else d.iloc[:0]
if len(h):
    hs = h.groupby(["scenario", "method"]).apply(lambda g: pd.Series({
        "true_female": g.true_theta_female.mean(), "est_female": g.est_female.mean(),
        "rmse_female": np.sqrt(np.mean((g.est_female - g.true_theta_female) ** 2)),
        "true_male": g.true_theta_male.mean(), "est_male": g.est_male.mean(),
        "rmse_male": np.sqrt(np.mean((g.est_male - g.true_theta_male) ** 2)),
        "true_diff": (g.true_theta_female - g.true_theta_male).mean(),
        "est_diff": (g.est_female - g.est_male).mean(),
        "sd_diff": (g.est_female - g.est_male).std()}), include_groups=False).reset_index()
    hs.to_csv(odir / "het_summary.tsv", sep="\t", index=False)
    print("\nSubgroup (sex) average derivatives, control-function arms:")
    print(hs.round(3).to_string(index=False))
