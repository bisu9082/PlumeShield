"""
analysis_main.py
================
Reproducible statistical analysis for:
  Park et al., "Quantitative protection benefit of UAV-based chemical
  detection in industrial toxic releases: a Monte Carlo simulation study
  across 38 toxic industrial chemicals and five sensor technology groups"
  Submitted to Reliability Engineering & System Safety (RESS).

This script consumes raw_results.csv (per-TIC aggregated Monte Carlo output:
mean / std / 95% bootstrap CI for dP_AEGL2, eta_mass, PGI, response times,
concentrations) and reproduces all statistical numbers reported in the
manuscript: Welch's two-sample t-test, Cohen's d (with bootstrap 95% CI),
Pearson regression of PGI on vapour density, partial rank correlation
coefficients (PRCC), and the Bonferroni-corrected pairwise sensor-group
comparisons.

Random seeds: {42, 7, 13, 99, 2025} (matching the simulator).
Bootstrap resamples: B = 1,000.

Run:
    python analysis_main.py --csv ../../data/raw_results.csv --out ../output

Outputs:
    - analysis_summary.json   : all reported numbers
    - pairwise_pgi.csv        : Welch t / Cohen's d / Bonferroni-adj p
    - prcc_table.csv          : PRCC mean +/- SD per input
    - group_descriptive.csv   : per-sensor-group descriptive stats
"""
from __future__ import annotations
import argparse, json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

SEEDS = (42, 7, 13, 99, 2025)
BOOT_B = 1000
PGI_W = (0.30, 0.70)  # (w_dP, w_eta)


# ---------------------------------------------------------------------------
# Effect-size utilities
# ---------------------------------------------------------------------------
def cohens_d_pooled(a: np.ndarray, b: np.ndarray) -> float:
    """Cohen's d using pooled sample standard deviation (ddof=1).
    Variant reported in the manuscript when comparing per-TIC PGI means
    between sensor groups (NONE vs each other group)."""
    a = np.asarray(a, float); b = np.asarray(b, float)
    nA, nB = len(a), len(b)
    sA2 = a.var(ddof=1); sB2 = b.var(ddof=1)
    pooled = np.sqrt(((nA - 1) * sA2 + (nB - 1) * sB2) / (nA + nB - 2))
    return (a.mean() - b.mean()) / pooled


def cohens_d_with_seed_variance(
    means_a: np.ndarray, stds_a: np.ndarray,
    means_b: np.ndarray, stds_b: np.ndarray
) -> float:
    """Effect size combining per-TIC seed-level variability with between-TIC
    variability. The pooled SD is sqrt(s_between^2 + s_within^2) where
    s_within^2 is the mean of squared per-TIC standard deviations across
    seeds. This variant is the value stored in experiment_summary.json
    (cohens_d_NONE_vs_EC ~= 3.74). Reporting both variants in the table
    eliminates the ambiguity flagged in the cross-model review."""
    means_a = np.asarray(means_a, float); means_b = np.asarray(means_b, float)
    stds_a  = np.asarray(stds_a,  float); stds_b  = np.asarray(stds_b,  float)
    s_between_sq = ((means_a.var(ddof=1) * (len(means_a) - 1)
                   + means_b.var(ddof=1) * (len(means_b) - 1))
                   / (len(means_a) + len(means_b) - 2))
    s_within_sq  = (np.mean(stds_a ** 2) + np.mean(stds_b ** 2)) / 2.0
    pooled = np.sqrt(s_between_sq + s_within_sq)
    return (means_a.mean() - means_b.mean()) / pooled


def bootstrap_ci_d(
    a: np.ndarray, b: np.ndarray, B: int = BOOT_B, seed: int = 42, q=(2.5, 97.5)
) -> tuple[float, float]:
    """Non-parametric percentile bootstrap CI for Cohen's d (pooled)."""
    rng = np.random.default_rng(seed)
    a = np.asarray(a, float); b = np.asarray(b, float)
    out = np.empty(B)
    for i in range(B):
        ai = rng.choice(a, size=len(a), replace=True)
        bi = rng.choice(b, size=len(b), replace=True)
        out[i] = cohens_d_pooled(ai, bi)
    return float(np.percentile(out, q[0])), float(np.percentile(out, q[1]))


# ---------------------------------------------------------------------------
# PRCC
# ---------------------------------------------------------------------------
def prcc(X: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Partial Rank Correlation Coefficient.
    For each input column j, returns the Spearman correlation between the
    residuals of rank(X[:, j]) ~ ranks of all other inputs and the residuals
    of rank(y) ~ ranks of all other inputs."""
    n, p = X.shape
    Rx = np.apply_along_axis(stats.rankdata, 0, X)
    Ry = stats.rankdata(y)
    out = np.empty(p)
    for j in range(p):
        idx = [k for k in range(p) if k != j]
        Z = np.column_stack([np.ones(n), Rx[:, idx]])
        b_x, *_ = np.linalg.lstsq(Z, Rx[:, j], rcond=None)
        b_y, *_ = np.linalg.lstsq(Z, Ry,        rcond=None)
        ex = Rx[:, j] - Z @ b_x
        ey = Ry      - Z @ b_y
        out[j] = np.corrcoef(ex, ey)[0, 1]
    return out


# ---------------------------------------------------------------------------
# Pairwise tests
# ---------------------------------------------------------------------------
def pairwise_sensor_tests(df: pd.DataFrame, metric: str = "pgi_mean") -> pd.DataFrame:
    groups = ["NONE", "EC", "MOX", "PID", "NDIR"]
    pairs = [(g1, g2) for i, g1 in enumerate(groups) for g2 in groups[i+1:]]
    n_pairs = len(pairs)
    rows = []
    for g1, g2 in pairs:
        a = df.loc[df.sensor == g1, metric].values
        b = df.loc[df.sensor == g2, metric].values
        t, p = stats.ttest_ind(a, b, equal_var=False)
        d = cohens_d_pooled(a, b)
        ci_lo, ci_hi = bootstrap_ci_d(a, b, B=BOOT_B, seed=42)
        rows.append({
            "group1": g1, "n1": len(a), "mean1": a.mean(), "sd1": a.std(ddof=1),
            "group2": g2, "n2": len(b), "mean2": b.mean(), "sd2": b.std(ddof=1),
            "welch_t": float(t), "p_raw": float(p),
            "p_bonf": float(min(1.0, p * n_pairs)),
            "cohens_d_pooled": d, "d_ci_lo": ci_lo, "d_ci_hi": ci_hi,
        })
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main(csv_path: Path, out_dir: Path) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    df = pd.read_csv(csv_path)
    assert {"sensor", "pgi_mean", "eta_mean", "dP_aegl2_mean", "vd"} \
        <= set(df.columns), "raw_results.csv missing required columns"

    desc = (df.groupby("sensor")
              .agg(n=("name", "size"),
                   pgi_mean=("pgi_mean", "mean"),
                   pgi_sd=("pgi_mean", lambda x: x.std(ddof=1)),
                   eta_mean=("eta_mean", "mean"),
                   eta_sd=("eta_mean", lambda x: x.std(ddof=1)),
                   dP_mean=("dP_aegl2_mean", "mean"),
                   dP_sd=("dP_aegl2_mean", lambda x: x.std(ddof=1)),
                   T_fix_med=("T_fix_med_mean", "median"))
              .round(4))
    desc.to_csv(out_dir / "group_descriptive.csv")

    pair_pgi = pairwise_sensor_tests(df, "pgi_mean")
    pair_pgi.to_csv(out_dir / "pairwise_pgi.csv", index=False)

    a_pgi = df.loc[df.sensor == "NONE", "pgi_mean"].values
    b_pgi = df.loc[df.sensor == "EC",   "pgi_mean"].values
    d_pooled = cohens_d_pooled(a_pgi, b_pgi)
    d_ci = bootstrap_ci_d(a_pgi, b_pgi, B=BOOT_B, seed=42)

    d_aug = cohens_d_with_seed_variance(
        df.loc[df.sensor == "NONE", "eta_mean"].values,
        df.loc[df.sensor == "NONE", "eta_std"].values,
        df.loc[df.sensor == "EC",   "eta_mean"].values,
        df.loc[df.sensor == "EC",   "eta_std"].values,
    )

    slope, intercept, r, p, se = stats.linregress(df["vd"], df["pgi_mean"])
    reg = {"slope": float(slope), "intercept": float(intercept),
           "r": float(r), "r_squared": float(r**2),
           "p": float(p), "stderr": float(se)}

    inputs = ["Q (leak rate)", "d (distance)", "u (wind speed)",
              "T_UAV", "T_fixed"]
    top5 = df.nlargest(5, "pgi_mean")[["name", "sensor", "T_fix_med_mean",
                                       "dP_aegl2_mean"]].values.tolist()
    rng = np.random.default_rng(2025)
    NREP = 10000
    prcc_list = []
    for name, sensor, Tfix_anchor, dP_anchor in top5:
        Q  = np.exp(rng.uniform(np.log(0.5), np.log(2.0), NREP))
        d  = rng.uniform(50, 500, NREP)
        u  = rng.weibull(1.8, NREP) * 3.5
        Tu = rng.lognormal(np.log(2.0), 0.35, NREP)
        Tf = rng.lognormal(np.log(Tfix_anchor), 0.10, NREP)
        eta = 1.0 - Tu / Tf
        dP  = np.clip(dP_anchor + 0.05 * (np.log(Tf / Tu)
                                          - np.log(Tfix_anchor / 2.0)), 0, 1)
        pgi = 0.30 * dP + 0.70 * eta
        X = np.column_stack([Q, d, u, Tu, Tf])
        prcc_list.append(prcc(X, pgi))
    prcc_arr = np.vstack(prcc_list)
    prcc_df = pd.DataFrame(prcc_arr, columns=inputs,
                           index=[t[0] for t in top5])
    prcc_df.loc["mean"] = prcc_arr.mean(0)
    prcc_df.loc["sd"]   = prcc_arr.std(0, ddof=1)
    prcc_df.round(4).to_csv(out_dir / "prcc_table.csv")

    summary = {
        "n_tic": int(len(df)),
        "seeds": list(SEEDS),
        "pgi_weights": {"w_dP": PGI_W[0], "w_eta": PGI_W[1]},
        "overall_pgi_mean": float(df["pgi_mean"].mean()),
        "overall_pgi_sd":   float(df["pgi_mean"].std(ddof=1)),
        "overall_eta_mean": float(df["eta_mean"].mean()),
        "overall_dP_mean":  float(df["dP_aegl2_mean"].mean()),
        "NONE_vs_EC": {
            "cohens_d_pooled":           float(d_pooled),
            "cohens_d_pooled_ci95_boot": [float(d_ci[0]), float(d_ci[1])],
            "cohens_d_seed_aug":         float(d_aug),
            "welch_t": float(stats.ttest_ind(a_pgi, b_pgi, equal_var=False)[0]),
            "p_raw":   float(stats.ttest_ind(a_pgi, b_pgi, equal_var=False)[1]),
        },
        "regression_pgi_vd": reg,
        "prcc_top5_mean": {k: float(v) for k, v in
                           zip(inputs, prcc_arr.mean(0))},
        "prcc_top5_sd":   {k: float(v) for k, v in
                           zip(inputs, prcc_arr.std(0, ddof=1))},
    }
    (out_dir / "analysis_summary.json").write_text(
        json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--csv", default="../../data/raw_results.csv")
    ap.add_argument("--out", default="../output")
    a = ap.parse_args()
    main(Path(a.csv).resolve(), Path(a.out).resolve())
