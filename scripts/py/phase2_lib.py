"""Phase 2 semi-synthetic benchmark: simulator and estimators.

Design (decided 2026-11-28, see docs/phase2_design.md):
  * Real Z (instrument dosage), real X (methylation) and real covariates W from PEG1 cases +
    controls (results/phase2/data/, built by scripts/R/phase2_01_dataset.R).
  * Unmeasured confounding from the real X residual: R = X - E_lin[X | Z, W] (fitted once in the
    pooled sample), U = rho * std(R) + sqrt(1 - rho^2) * eps. U is unmeasured; Y depends on X and U,
    so X is endogenous while Z is independent of U (R is orthogonal to Z and W by construction).
  * Y = f(Xs) * (1 + het(W)) + h(W) + alpha * U + gamma * Zs + noise, with Xs = standardised X
    (effects are per SD of methylation; per 0.1 beta-value = per SD * 0.1 / sd_x).
  * Estimand: average derivative of the structural function, theta = mean_i d/dx [f(x)(1 + het(W_i))]
    at X_i, in SD units. For linear f without heterogeneity this is the constant effect.

Everything here is individual-level and runs locally; outputs are summary metrics only.
"""
from __future__ import annotations

import sys
import time
import warnings
import zlib
from dataclasses import dataclass, field, replace
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.model_selection import KFold

ROOT = Path(__file__).resolve().parents[2]
TOOLKIT = ROOT / "tools" / "CausalFM-toolkit"
W_COLS = ["Female", "Age", "PlasmaBlast", "CD8pCD28nCD45RAn", "CD4T", "NK", "Mono", "Gran", "PC1", "PC2", "PC3", "PC4", "PC5"]


# ── data ─────────────────────────────────────────────────────────────────────
def load_base(data_dir: Path):
    d = pd.read_csv(data_dir / "peg1.tsv.gz", sep="\t")
    pairs = pd.read_csv(data_dir / "pairs.tsv", sep="\t")
    return d, pairs


def pair_arrays(d: pd.DataFrame, pair: pd.Series):
    """Real (x, z, W) for one pair, plus the first-stage residual R and slope pi.

    The first stage is a pooled linear fit X = a + pi * Z + W b + R. R is used to build the
    unmeasured confounder U; pi (beta-value per allele) sets the direction of the pleiotropic
    path and the size of the person-specific slope in cf_misspec.
    """
    x = d[f"X_{pair.cpg_id}"].to_numpy(float)
    z = d[f"Z_{pair.snp_id}"].to_numpy(float)
    W = d[W_COLS].to_numpy(float)
    W = (W - W.mean(0)) / W.std(0)
    design = np.column_stack([np.ones(len(x)), z, W])
    coefficients = np.linalg.lstsq(design, x, rcond=None)[0]
    R = x - design @ coefficients
    first_stage_slope = float(coefficients[1])
    return x, z, W, R, first_stage_slope


# ── scenarios ────────────────────────────────────────────────────────────────
@dataclass(frozen=True)
class Scenario:
    name: str
    pair_set: str = "shortlist"   # which real pairs to rotate through
    n: int | None = None          # None = full pooled sample; else subsample without replacement
    shape: str = "linear"         # linear | threshold | quadratic
    theta: float = 0.25           # effect scale (Y SD units per X SD)
    rho: float = 0.6              # corr(U, X residual): confounding of X
    alpha: float = 0.5            # effect of U on Y
    gamma: float = 0.0            # direct Z -> Y (pleiotropy), per SD of Z
    het: float = 0.0              # effect modification by sex: f * (1 + het * (female - 0.5) * 2)
    noise: float = 1.0
    binary: bool = False
    flip: bool = True             # random sign flip of the first-stage residual per replicate (see simulate)
    slope_het: float = 0.0        # cf_misspec: SD of the person-specific first-stage slope, as a fraction of pi
    slope_conf: float = 0.6       # cf_misspec: weight of the person-specific slope factor in U


def f_and_deriv(xs: np.ndarray, shape: str, theta: float):
    if shape == "linear":
        return theta * xs, np.full_like(xs, theta)
    if shape == "threshold":           # no effect below the median, slope 2*theta above
        k = np.median(xs)
        return 2 * theta * np.maximum(xs - k, 0), 2 * theta * (xs > k)
    if shape == "quadratic":           # U-shaped component on top of a linear effect
        return theta * (xs + 0.5 * xs**2), theta * (1 + xs)
    raise ValueError(shape)


def h_of_w(W: np.ndarray):
    # covariate effects on Y (mildly nonlinear in age): W cols 0 = female, 1 = age, 6 = Mono
    return 0.3 * W[:, 1] + 0.1 * W[:, 1] ** 2 - 0.2 * W[:, 0] + 0.15 * W[:, 6]


def simulate(sc: Scenario, x, z, W, R, first_stage_slope, rng):
    """One replicate. Returns analysis data and the true estimand(s).

    flip: X* = Xhat + s * R with s_i = +/-1 at random, and U is built from s * R. Without it,
    R is the in-sample residual, exactly orthogonal to Z, so Z'U has no confounded part and the
    first stage is identical in every replicate: 2SLS then shows no weak-instrument bias toward
    OLS and over-covers (pilot 2026-11-28: weak scenario 2SLS coverage 100%). With the flip,
    Z'(sR) varies across replicates with the real (heteroscedastic) first-stage sampling
    spread, as in a fresh sample; |residual| per person and Xhat are real.

    slope_het > 0 (cf_misspec, notes/phase2_methods_primer.md section 3.4): the SNP's effect
    on methylation differs between people, X* += slope_het * pi * (Z - mean Z) * eta, and the
    same person-level factor eta is part of U:
        U = rho * std(R*) + slope_conf * eta + sqrt(1 - rho^2 - slope_conf^2) * eps.
    Z is still independent of U and affects Y only through X, so IV stays valid for linear f,
    but the spread of V = X - E[X | Z, W] now depends on Z, so E[U | V, Z] depends on Z and
    the control-function assumption fails.

    gamma (pleiotropy) is multiplied by sign(pi), so the direct path always biases the IV
    estimate in the same direction (upward). Without that, the bias gamma / pi_standardised
    changes sign between pairs with positive and negative first stages and averages out.
    """
    n_people = len(x)
    if sc.flip:
        random_signs = rng.choice([-1.0, 1.0], size=n_people)
        fitted_part = x - R
        R = random_signs * R
        x = fitted_part + R

    slope_factor = np.zeros(n_people)
    if sc.slope_het > 0:
        slope_factor = rng.standard_normal(n_people)
        x = x + sc.slope_het * first_stage_slope * (z - z.mean()) * slope_factor

    if sc.n is not None:
        idx = rng.choice(n_people, sc.n, replace=False)
        x, z, W, R, slope_factor = x[idx], z[idx], W[idx], R[idx], slope_factor[idx]
        n_people = sc.n

    xs = (x - x.mean()) / x.std()
    zs = (z - z.mean()) / z.std()

    weight_slope_factor = sc.slope_conf if sc.slope_het > 0 else 0.0
    weight_independent_noise = np.sqrt(1 - sc.rho**2 - weight_slope_factor**2)
    U = (sc.rho * R / R.std()
         + weight_slope_factor * slope_factor
         + weight_independent_noise * rng.standard_normal(n_people))

    female = (W[:, 0] > 0).astype(float)
    mod = 1 + sc.het * (2 * female - 1)
    fx, dfx = f_and_deriv(xs, sc.shape, sc.theta)
    pleiotropy_direction = np.sign(first_stage_slope)
    lin = fx * mod + h_of_w(W) + sc.alpha * U + sc.gamma * pleiotropy_direction * zs
    if sc.binary:
        raise NotImplementedError("binary outcome: estimand on the risk-difference scale not wired yet")
    y = lin + sc.noise * rng.standard_normal(n_people)
    truth = {"theta": float(np.mean(dfx * mod)),
             "theta_female": float(np.mean((dfx * mod)[female == 1])),
             "theta_male": float(np.mean((dfx * mod)[female == 0])),
             # comparator target for the dichotomised CausalFM arm: difference in mean structural
             # outcome between the high- and low-methylation halves (not a causal contrast of X)
             "dichot_contrast": float(np.mean((fx * mod)[xs > np.median(xs)]) - np.mean((fx * mod)[xs <= np.median(xs)]))}
    return dict(y=y, x=xs, z=z, W=W, female=female, truth=truth)


# ── learners ─────────────────────────────────────────────────────────────────
def make_learner(kind: str, seed: int):
    if kind == "gbm":
        return HistGradientBoostingRegressor(max_iter=200, learning_rate=0.05, max_leaf_nodes=15,
                                             min_samples_leaf=20, random_state=seed)
    if kind == "tabpfn":
        from tabpfn import TabPFNRegressor
        return TabPFNRegressor(device="cpu", n_estimators=1, random_state=seed)
    if kind == "linear":
        from sklearn.linear_model import LinearRegression
        return LinearRegression()
    raise ValueError(kind)


def crossfit(kind, F, t, folds, seed):
    """Out-of-fold predictions of t from F."""
    out = np.empty(len(t))
    for k, (tr, te) in enumerate(folds):
        m = make_learner(kind, seed + k)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            m.fit(F[tr], t[tr])
            out[te] = m.predict(F[te])
    return out


# ── estimators ───────────────────────────────────────────────────────────────
def est_2sls(s):
    """2SLS with linear covariates; HC1 sandwich SE."""
    y, x, z, W = s["y"], s["x"], s["z"], s["W"]
    n = len(y)
    Xm = np.column_stack([np.ones(n), x, W]); Zm = np.column_stack([np.ones(n), z, W])
    P = Zm @ np.linalg.solve(Zm.T @ Zm, Zm.T @ Xm)
    b = np.linalg.solve(P.T @ Xm, P.T @ y)
    e = y - Xm @ b
    bread = np.linalg.inv(P.T @ Xm)
    meat = (P * e[:, None] ** 2).T @ P
    V = bread @ meat @ bread.T * n / (n - Xm.shape[1])
    return {"est": b[1], "se": float(np.sqrt(V[1, 1]))}


def est_dml_pliv(s, kind, K=2, seed=0):
    """Partially linear IV DML (Chernozhukov et al. 2018), cross-fitted nuisances on W."""
    y, x, z, W = s["y"], s["x"], s["z"], s["W"]
    folds = list(KFold(K, shuffle=True, random_state=seed).split(W))
    ry = y - crossfit(kind, W, y, folds, seed)
    rx = x - crossfit(kind, W, x, folds, seed + 100)
    rz = z - crossfit(kind, W, z, folds, seed + 200)
    J = np.mean(rx * rz)
    th = np.mean(ry * rz) / J
    psi = (ry - th * rx) * rz
    return {"est": th, "se": float(np.sqrt(np.mean(psi**2) / J**2 / len(y)))}


def est_control_function(s, kind, K=2, seed=0, h=0.25):
    """Nonparametric control function: V = X - E[X | Z, W] (cross-fitted), Y ~ g(X, W, V).
    Average derivative = mean_i [g(X_i + h, W_i, V_i) - g(X_i - h, W_i, V_i)] / 2h, plus by sex.
    Valid when X = m(Z, W) + V with (U, V) independent of Z given W (holds in this simulator)."""
    y, x, z, W, fem = s["y"], s["x"], s["z"], s["W"], s["female"]
    folds = list(KFold(K, shuffle=True, random_state=seed).split(W))
    v = x - crossfit(kind, np.column_stack([z, W]), x, folds, seed)
    F = np.column_stack([x, W, v])
    m = make_learner(kind, seed + 300)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        m.fit(F, y)
        Fp, Fm = F.copy(), F.copy()
        Fp[:, 0] += h; Fm[:, 0] -= h
        g = m.predict(np.vstack([Fp, Fm]))
    d = (g[: len(y)] - g[len(y):]) / (2 * h)
    return {"est": float(d.mean()), "se": np.nan,
            "est_female": float(d[fem == 1].mean()), "est_male": float(d[fem == 0].mean())}


_CFM = None


def est_causalfm_dichot(s, seed=0, n_cov=10):
    """CausalFM-IV binary-Z / binary-A checkpoint (labelled comparator). Z = carrier of the minor
    allele, A = methylation above the median, covariates = first 10 standardised W columns (the
    checkpoint was trained on p = 10). Returns the mean CATE rescaled to Y units; its target is the
    dichotomised contrast, not theta."""
    global _CFM
    import torch
    if _CFM is None:
        sys.path.insert(0, str(TOOLKIT))
        from causalfm.models import IVModel
        _CFM = IVModel.from_pretrained(str(TOOLKIT / "checkpoints/checkpoints_IV_binary/best_model.pth"), device="cpu")
        _CFM.eval_mode()
    torch.manual_seed(seed)
    y, x, z, W = s["y"], s["x"], s["z"], s["W"]
    minor = z if z.mean() < 1 else 2 - z
    Zb = (minor >= 0.5).astype(float)
    Ab = (x > np.median(x)).astype(float)
    ym, ysd = y.mean(), y.std()
    T = lambda a: torch.FloatTensor(np.asarray(a, float)).reshape(len(y), -1)
    Xc = W[:, :n_cov]
    with torch.no_grad():
        r = _CFM.model.estimate_cate_iv(T(Xc), T(Ab), T((y - ym) / ysd), T(Zb), T(Xc), return_gmm=False)
    return {"est": float(r["cate"].cpu().numpy().mean() * ysd), "se": np.nan}


METHODS = {
    "2sls": lambda s, seed: est_2sls(s),
    "dml_gbm": lambda s, seed: est_dml_pliv(s, "gbm", seed=seed),
    "dml_tabpfn": lambda s, seed: est_dml_pliv(s, "tabpfn", seed=seed),
    "cf_gbm": lambda s, seed: est_control_function(s, "gbm", seed=seed),
    "cf_tabpfn": lambda s, seed: est_control_function(s, "tabpfn", seed=seed),
    "causalfm_dichot": lambda s, seed: est_causalfm_dichot(s, seed=seed),
}


def run_rep(sc: Scenario, d, pairs, rep: int, base_seed: int, methods):
    ps = pairs[pairs.set == sc.pair_set].reset_index(drop=True)
    pair = ps.iloc[rep % len(ps)]
    rng = np.random.default_rng([base_seed, rep, zlib.crc32(sc.name.encode())])
    x, z, W, R, first_stage_slope = pair_arrays(d, pair)
    s = simulate(sc, x, z, W, R, first_stage_slope, rng)
    # first-stage F in this replicate (linear, with covariates) and naive OLS for reference
    n = len(s["y"])
    A0 = np.column_stack([np.ones(n), s["W"]]); A1 = np.column_stack([A0, s["z"]])
    rss = lambda A, t: np.sum((t - A @ np.linalg.lstsq(A, t, rcond=None)[0]) ** 2)
    F = (rss(A0, s["x"]) - rss(A1, s["x"])) / (rss(A1, s["x"]) / (n - A1.shape[1]))
    ols = np.linalg.lstsq(np.column_stack([np.ones(n), s["x"], s["W"]]), s["y"], rcond=None)[0][1]
    rows = []
    for mname in methods:
        t0 = time.perf_counter()
        try:
            r = METHODS[mname](s, seed=base_seed + rep)
            err = ""
        except Exception as e:  # keep the benchmark running; record the failure
            r, err = {"est": np.nan, "se": np.nan}, f"{type(e).__name__}: {e}"[:200]
        rows.append({"scenario": sc.name, "rep": rep, "pair_id": pair.pair_id, "n": n, "flip": sc.flip, "F": F, "ols": ols,
                     "method": mname, **{f"true_{k}": v for k, v in s["truth"].items()},
                     **r, "sec": time.perf_counter() - t0, "error": err})
    return rows
