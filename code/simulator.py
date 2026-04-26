"""
simulator.py
============
Gaussian-plume + response-time deterministic simulator that mirrors the
engine used to generate raw_results.csv but exposes a clean function
f(theta, chem) -> (eta_mass, dP_AEGL2, PGI) so it can be driven by the
SALib Saltelli sampler for variance-based global sensitivity analysis
(Sobol indices). All distributions follow Methods Section 2.2-2.5 of the
manuscript.

The internal Monte-Carlo randomness present in the main paper simulator
(stability class draw, lognormal time draws) is removed for the Sobol
decomposition: sampled inputs Q, d, u, T_UAV, T_fix are evaluated
deterministically against the Gaussian plume so output variance can be
unambiguously partitioned into first-order (S1) and total (ST) Sobol
indices. Atmospheric stability is held fixed at class D (neutral) for the
Sobol panel; class A-F effects are mapped separately in Fig 4C of the
manuscript.
"""
from __future__ import annotations
import json, sys
import numpy as np

# Pasquill-Gifford power-law dispersion coefficients (Lees, 2012)
PG = {
    "A": dict(ay=0.22, by=0.894, az=0.20, bz=1.00),
    "B": dict(ay=0.16, by=0.894, az=0.12, bz=1.00),
    "C": dict(ay=0.11, by=0.894, az=0.08, bz=0.91),
    "D": dict(ay=0.08, by=0.894, az=0.06, bz=0.83),
    "E": dict(ay=0.06, by=0.894, az=0.03, bz=0.75),
    "F": dict(ay=0.04, by=0.894, az=0.016, bz=0.70),
}


def simulate_chem(theta_matrix, chem):
    """Deterministic forward map at N parameter samples for one chemical.
    theta columns: Q (kg/min), d (m), u (m/s), T_UAV (min), T_fix (min).
    Returns (eta, dP, pgi) arrays of length N."""
    Q  = theta_matrix[:, 0]
    d  = theta_matrix[:, 1]
    u  = theta_matrix[:, 2]
    Tu = theta_matrix[:, 3]
    Tf = theta_matrix[:, 4]
    pg = PG["D"]
    sigma_y = pg["ay"] * d ** pg["by"]
    sigma_z = pg["az"] * d ** pg["bz"]
    Q_g_s = Q * 1000.0 / 60.0
    C_mg_m3 = (Q_g_s / (np.pi * sigma_y * sigma_z * np.maximum(u, 0.1))
               * 1000.0)
    C_ppm = C_mg_m3 * 24.45 / chem["M_r"]
    aegl2_dose = chem["aegl2_ppm"] * 60.0
    dP_uav = (C_ppm * Tu > aegl2_dose).astype(float)
    dP_fix = (C_ppm * Tf > aegl2_dose).astype(float)
    dP = dP_fix - dP_uav
    eta = 1.0 - Tu / np.maximum(Tf, 1e-3)
    pgi = 0.30 * dP + 0.70 * eta
    return eta, dP, pgi


def make_problem(sensor):
    """Saltelli problem matching the empirical input ranges of the main
    simulator. T_fix bounds reflect the 2.5-97.5% interval observed in
    raw_results.csv: EC/PID/MOX/NDIR groups span ~12-50 min while NONE
    spans ~30-120 min."""
    if sensor == "NONE":
        Tf_lo, Tf_hi = 30.0, 120.0
    else:
        Tf_lo, Tf_hi = 12.0, 50.0
    return {
        "num_vars": 5,
        "names":  ["Q (kg/min)", "d (m)", "u (m/s)",
                   "T_UAV (min)", "T_fix (min)"],
        "bounds": [[0.5, 2.0],
                   [50.0, 500.0],
                   [0.5, 12.0],
                   [0.5, 8.0],
                   [Tf_lo, Tf_hi]],
    }


def run_sobol(chem, n_base=4096, seed=42, calc_second_order=False):
    """Saltelli-sampled Sobol indices (S1, ST) on (eta, dP, pgi)."""
    from SALib.sample import sobol as sobol_sample
    from SALib.analyze import sobol
    np.random.seed(seed)
    problem = make_problem(chem["sensor"])
    theta = sobol_sample.sample(problem, n_base,
                                calc_second_order=calc_second_order,
                                seed=seed)
    eta, dP, pgi = simulate_chem(theta, chem)
    out = {}
    for name, y in [("eta", eta), ("dP", dP), ("pgi", pgi)]:
        Si = sobol.analyze(problem, y,
                           calc_second_order=calc_second_order,
                           print_to_console=False, seed=seed)
        out[name] = {
            "S1":      [float(x) for x in Si["S1"]],
            "S1_conf": [float(x) for x in Si["S1_conf"]],
            "ST":      [float(x) for x in Si["ST"]],
            "ST_conf": [float(x) for x in Si["ST_conf"]],
        }
    out["names"] = problem["names"]
    out["bounds"] = problem["bounds"]
    out["n_samples"] = int(theta.shape[0])
    return out


if __name__ == "__main__":
    CHEMS = {
        "chlorine": dict(M_r=70.9,  aegl2_ppm=2.8, sensor="EC"),
        "phosgene": dict(M_r=98.92, aegl2_ppm=0.5, sensor="NONE"),
    }
    out = {}
    for name, chem in CHEMS.items():
        out[name] = run_sobol(chem, n_base=4096, seed=42)
        print("== " + name + " (sensor=" + chem["sensor"] + ") ==")
        for k, v in out[name]["pgi"].items():
            if not k.endswith("_conf"):
                print("  PGI " + k + ": " + str([round(x, 3) for x in v]))
    out_path = sys.argv[1] if len(sys.argv) > 1 else "../output/sobol.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print("wrote " + out_path)
