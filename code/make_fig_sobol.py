"""
make_fig_sobol.py
=================
Render Fig 4 supplementary panel: Sobol first-order (S1) and total-effect
(ST) indices for the PGI output, computed deterministically across the
five sampled inputs (Q, d, u, T_UAV, T_fix). Two representative chemicals
chosen to span the sensor-group axis: chlorine (EC) and phosgene (NONE).

Style follows Ku's standard Figure setup (figsize 20x10, dpi 200, panel
labels 28pt bold, top/right spines off).
"""
from __future__ import annotations
import json
from pathlib import Path
import numpy as np
import matplotlib
import matplotlib.pyplot as plt

matplotlib.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial"],
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 0.8,
    "axes.axisbelow": True,
    "savefig.dpi": 200, "savefig.bbox": "tight", "savefig.pad_inches": 0.05,
})

PALETTE = {"S1": "#5B8DB8", "ST": "#C94F4A"}
INPUT_LABELS = ["Q\n(kg/min)", "d\n(m)", "u\n(m/s)",
                "$T_{UAV}$\n(min)", "$T_{fix}$\n(min)"]


def panel(ax, S1, ST, S1_conf, ST_conf, title, label):
    x = np.arange(len(S1))
    w = 0.38
    ax.bar(x - w/2, S1, w, yerr=S1_conf, color=PALETTE["S1"],
           ecolor="#444", capsize=3, label="$S_1$ (first-order)")
    ax.bar(x + w/2, ST, w, yerr=ST_conf, color=PALETTE["ST"],
           ecolor="#444", capsize=3, label="$S_T$ (total-effect)")
    ax.axhline(0, color="grey", lw=0.6)
    ax.set_xticks(x)
    ax.set_xticklabels(INPUT_LABELS, fontsize=15)
    ax.tick_params(axis="y", labelsize=15)
    ax.set_ylabel("Sobol index", fontsize=16)
    ax.set_ylim(-0.05, max(max(ST), max(S1)) * 1.25)
    ax.text(-0.06, 1.18, label, transform=ax.transAxes,
            fontsize=28, fontweight="bold", ha="left", va="top")
    ax.set_title(title, fontsize=17, pad=12)
    ax.legend(fontsize=14, frameon=False, loc="upper right",
              bbox_to_anchor=(1.0, 1.05))
    for i, (s1, st) in enumerate(zip(S1, ST)):
        if abs(st) > 0.02:
            ax.text(i + w/2, st + 0.015, f"{st:.2f}",
                    ha="center", fontsize=10)


def main(sobol_path: Path, out_path: Path):
    d = json.load(open(sobol_path))
    fig, axes = plt.subplots(1, 2, figsize=(20, 8))
    fig.subplots_adjust(wspace=0.30, hspace=0.55)

    panel(axes[0],
          d["chlorine"]["pgi"]["S1"], d["chlorine"]["pgi"]["ST"],
          d["chlorine"]["pgi"]["S1_conf"], d["chlorine"]["pgi"]["ST_conf"],
          "Chlorine (EC sensor)", "A")

    panel(axes[1],
          d["phosgene"]["pgi"]["S1"], d["phosgene"]["pgi"]["ST"],
          d["phosgene"]["pgi"]["S1_conf"], d["phosgene"]["pgi"]["ST_conf"],
          "Phosgene (NONE sensor)", "B")

    fig.savefig(out_path, dpi=200, bbox_inches="tight")
    print("wrote", out_path)


if __name__ == "__main__":
    main(Path("../output/sobol.json").resolve(),
         Path("../output/Fig_S4_Sobol_PGI.png").resolve())
