# PlumeShield

**Probabilistic Monte Carlo simulation of UAV-based chemical detection
benefit across 38 toxic industrial chemicals and five sensor technology
groups.**

This repository accompanies the manuscript:

> Shin, M., Kim, S., Yoo, J., Kang, K. "Loss-prevention benefit of
> UAV-based chemical detection in industrial toxic releases: a
> probabilistic Monte Carlo simulation study across 38 chemicals and
> five sensor groups." *Journal of Loss Prevention in the Process
> Industries* (under review, 2026).

It contains the simulated dataset, post-hoc statistical analysis pipeline,
deterministic Sobol simulator, and cached numerical outputs needed to
fully reproduce every quantitative result reported in the manuscript.

---

## What's inside

```
PlumeShield/
├── data/
│   ├── raw_results.csv               38 TICs × 60 columns (mean, sd, 95% bootstrap CI)
│   └── experiment_summary.json       Top-line scalar summary (overall PGI, PRCC, etc.)
├── code/
│   ├── analysis_main.py              Welch t-tests, Cohen's d (pooled + bootstrap CI),
│   │                                 PRCC, PGI–VD regression, η² variance decomposition
│   ├── simulator.py                  Gaussian-plume + response-time deterministic
│   │                                 simulator; Saltelli/Sobol indices via SALib
│   └── make_fig_sobol.py             Renders the Sobol S₁/S_T panel figure
├── output/                           Cached results from the scripts above
│   ├── analysis_summary.json         Reproduced statistics summary
│   ├── effect_size_decomposition.json   dP-only Cohen's d, ANOVA η² table
│   ├── sobol.json                    Sobol indices at neutral stability (class D)
│   ├── sobol_stability_robustness.json   Sobol across stability classes A, D, F
│   ├── pairwise_pgi.csv              All 10 pairwise sensor-group comparisons
│   ├── prcc_table.csv                PRCC mean ± SD over the five highest-PGI TICs
│   └── group_descriptive.csv         Per-sensor-group descriptive stats
├── requirements.txt                  Pinned dependencies (NumPy, SciPy, pandas,
│                                     matplotlib, SALib)
├── LICENSE                           MIT
└── README.md                         (this file)
```

---

## Quick reproduction

### 1. Clone and install

```bash
git clone https://github.com/bisu9082/PlumeShield.git
cd PlumeShield
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
```

### 2. Reproduce the post-hoc statistics (Welch t / Cohen's d / PRCC / regression)

```bash
cd code
python analysis_main.py --csv ../data/raw_results.csv --out ../output
```

This regenerates `analysis_summary.json`, `pairwise_pgi.csv`,
`prcc_table.csv`, and `group_descriptive.csv`. Random seeds are fixed
internally (`{42, 7, 13, 99, 2025}`) and the bootstrap uses 1,000
percentile resamples.

### 3. Reproduce the Sobol indices

```bash
cd code
python simulator.py ../output/sobol.json
python make_fig_sobol.py
```

`simulator.py` runs Saltelli sampling at $N_{\mathrm{base}} = 4{,}096$
(28,672 model evaluations per chemical) for chlorine (EC sensor) and
phosgene (NONE sensor) at neutral stability class D. To extend the
analysis to extreme stability classes A and F (as reported in
Supplementary Table S6), see the `make_problem(...)` helper in
`simulator.py`.

`make_fig_sobol.py` renders the figure used as Fig. S1 in the
Supplementary Material.

---

## Data dictionary — `raw_results.csv`

`raw_results.csv` is the per-TIC aggregated output of the upstream
50,000-trial Monte Carlo loop (10,000 trials per seed × 5 independent
seeds). Each of the 38 rows contains 70 columns:

| Group | Columns | Description |
|-------|---------|-------------|
| Identity | `id`, `name`, `formula`, `sensor`, `vd`, `mw`, `aegl2`, `aegl3`, `idlh`, `verified`, `sector` | Chemical identifiers and physicochemical properties |
| AEGL exceedance probability | `P_aegl{1,2,3}_{uav,fix}_{mean,std,ci_lo,ci_hi}` | Probability of AEGL-1/2/3 60-min exceedance under UAV / fixed-sensor pathways |
| Health-risk reduction | `dP_aegl2_{mean,std,ci_lo,ci_hi}` | $\Delta P_{\mathrm{AEGL\text{-}2}} = P_{fix} - P_{uav}$ |
| Loss prevention | `M_{uav,fix}_med_{mean,std,ci_lo,ci_hi}`, `dM_med_{mean,std,ci_lo,ci_hi}`, `eta_{mean,std,ci_lo,ci_hi}` | Released-mass medians and the mass reduction ratio η |
| Composite | `pgi_{mean,std,ci_lo,ci_hi}` | Protection Gain Index = 0.30·ΔP + 0.70·η |
| Time | `T_{uav,fix}_med_{mean,std,ci_lo,ci_hi}` | Median UAV / fixed-sensor response times (min) |
| Concentration | `C_med_ppm_{mean,std,ci_lo,ci_hi}` | Median plume concentration at the sampled distance |

All `*_ci_lo` and `*_ci_hi` columns are 95% non-parametric bootstrap
confidence intervals computed with $B = 1{,}000$ percentile resamples
of the per-seed estimates.

---

## Reproducing the manuscript numbers

| Manuscript number | Reproduced from | Recomputed value |
|-------------------|-----------------|------------------|
| Mean PGI 0.479 ± 0.085 | `analysis_summary.json → overall_pgi_*` | 0.479 ± 0.085 |
| NONE PGI 0.593 ± 0.055 | `group_descriptive.csv → NONE` | 0.593 ± 0.055 |
| Cohen's d (NONE vs EC, PGI) 3.32 [2.56, 4.73] | `analysis_summary.json → NONE_vs_EC.cohens_d_pooled` | 3.32 |
| Cohen's d (dP only, NONE vs EC) -0.14 [-1.01, 0.67] | `effect_size_decomposition.json → dP_only_cohens_d.NONE_vs_EC` | -0.14 |
| η² (sensor on PGI) 0.76 | `effect_size_decomposition.json → variance_decomposition.PGI` | 0.76 |
| η² (sensor on dP) 0.04 | `effect_size_decomposition.json → variance_decomposition.dP_AEGL2` | 0.04 |
| PGI ~ VD regression (R² = 0.243, p = 0.002) | `analysis_summary.json → regression_pgi_vd` | r = 0.4928, R² = 0.243, p = 0.0017 |
| Sobol Sₜ for PGI (class D) | `sobol.json` | see file |
| Sobol Sₜ across A / D / F | `sobol_stability_robustness.json` | see file |

---

## Citation

If you use PlumeShield in your research, please cite the manuscript:

```bibtex
@article{shin2026plumeshield,
  author  = {Shin, Myeongsik and Kim, Soohwan and Yoo, Jin and Kang, Ku},
  title   = {Loss-prevention benefit of {UAV}-based chemical detection in
             industrial toxic releases: a probabilistic {M}onte {C}arlo
             simulation study across 38 chemicals and five sensor groups},
  journal = {Journal of Loss Prevention in the Process Industries},
  year    = {2026},
  note    = {Code: \url{https://github.com/bisu9082/PlumeShield}}
}
```

---

## Contact

Ku Kang — CBRN Defense Research Institute, Seoul, Republic of Korea
[bisu9082@gmail.com](mailto:bisu9082@gmail.com)

Bug reports and pull requests are welcome via GitHub Issues.

---

## License

MIT — see [`LICENSE`](LICENSE).
