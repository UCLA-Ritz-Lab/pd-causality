"""Phase 2 runner: simulate replicates for named scenarios and apply the estimators.

Run from the repo root (one process at a time; TabPFN uses all 4 cores):
  python scripts/py/phase2_run.py --run pilot --reps 40 [--scenarios base,weak] [--methods 2sls,dml_gbm]
  python scripts/py/phase2_run.py --run pass2 --reps 200 --scenarios pass2   # second pass, 9 scenarios
Appends one row per (replicate, method) to results/phase2/<run>/<scenario>.tsv and skips
replicates already there, so an interrupted run can be resumed. Individual-level inputs are
read from results/phase2/data/; outputs contain estimates and truths only.
"""
import argparse
import sys
from dataclasses import replace
from pathlib import Path

import pandas as pd
import torch

sys.path.insert(0, str(Path(__file__).resolve().parent))
from phase2_lib import ROOT, METHODS, Scenario, load_base, run_rep  # noqa: E402

BASE = Scenario("base")
SCENARIOS = {s.name: s for s in [
    BASE,
    replace(BASE, name="null", theta=0.0),
    replace(BASE, name="threshold", shape="threshold"),
    replace(BASE, name="quadratic", shape="quadratic"),
    replace(BASE, name="weak", pair_set="weak"),
    replace(BASE, name="pleiotropy", gamma=0.05),
    replace(BASE, name="small_n", n=300),
    replace(BASE, name="het_sex", het=0.5),
    replace(BASE, name="no_confounding", rho=0.0),
    replace(BASE, name="strong_confounding", rho=0.9, alpha=1.0),
    # second pass (2026-11-30): weak instruments with strong confounding, and a violated
    # control-function assumption with IV still valid (notes/phase2_methods_primer.md 3.4)
    replace(BASE, name="weak_strong_conf", pair_set="weak", rho=0.9, alpha=1.0),
    replace(BASE, name="cf_misspec", slope_het=0.75, slope_conf=0.6),
]}
PASS2_SCENARIOS = "base,null,threshold,weak,pleiotropy,small_n,het_sex,weak_strong_conf,cf_misspec"

ap = argparse.ArgumentParser()
ap.add_argument("--run", default="pilot")
ap.add_argument("--reps", type=int, default=40)
ap.add_argument("--scenarios", default="base,null,threshold,weak,pleiotropy,small_n,het_sex")
ap.add_argument("--methods", default=",".join(METHODS))
ap.add_argument("--seed", type=int, default=20261128)
a = ap.parse_args()
torch.set_num_threads(4)

d, pairs = load_base(ROOT / "results/phase2/data")
odir = ROOT / "results/phase2" / a.run
odir.mkdir(parents=True, exist_ok=True)
methods = a.methods.split(",")
scenario_names = PASS2_SCENARIOS if a.scenarios == "pass2" else a.scenarios
for name in scenario_names.split(","):
    sc = SCENARIOS[name]
    f = odir / f"{name}.tsv"
    done = set()
    if f.exists():
        prev = pd.read_csv(f, sep="\t", keep_default_na=False, na_values=["", "NaN", "nan"])
        done = set(prev.loc[prev.method.isin(methods), "rep"].unique()) if set(methods) <= set(prev.method) else set()
    for rep in range(a.reps):
        if rep in done:
            continue
        rows = run_rep(sc, d, pairs, rep, a.seed, methods)
        pd.DataFrame(rows).to_csv(f, sep="\t", mode="a", header=not f.exists(), index=False)
        tot = sum(r["sec"] for r in rows)
        print(f"{name} rep {rep}: {tot:.0f}s " + " ".join(f"{r['method']}={r['est']:.3f}" for r in rows)
              + f" | true {rows[0]['true_theta']:.3f} F {rows[0]['F']:.0f}", flush=True)
