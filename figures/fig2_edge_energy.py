"""Fig. 2: energy of one edge charge defect versus strip width.  python figures/fig2_edge_energy.py
Reads results/03_strip_charge_model.json and results/07_stage2_checks.json."""
import json
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import style  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402


def make():
    style.apply()
    r3 = json.load(open(ROOT / "results" / "03_strip_charge_model.json"))
    r7 = json.load(open(ROOT / "results" / "07_stage2_checks.json"))["A"]
    rows = r7["rows"]
    Binf = rows[-1]["bessel_part"]
    bes = {int(r["n"]): r["bessel_part"] for r in rows}
    n = np.arange(2, 56)
    logpart = np.array([1.5 * (math.lgamma(k) + math.lgamma(2 / 3) + math.log(2 * math.sqrt(3) * math.exp(-0.5772156649015329) / 1.5)
                               - math.lgamma(k + 2 / 3)) for k in n])
    e_formula = logpart + np.array([bes.get(int(k), Binf if k > 3 else np.nan) for k in n])
    Hn = 1.5 * n - 0.5
    ok = ~np.isnan(e_formula)
    fig, ax = plt.subplots(figsize=(style.COL1, 2.45))
    fig.subplots_adjust(left=0.16, right=0.95, bottom=0.17, top=0.965)
    Hl = np.linspace(2.2, 90, 300)
    ax.plot(Hl, -np.log(Hl / r7["H0_closed"]), color=style.GREY, lw=0.8, ls="--", zorder=1)
    ax.plot(Hn[ok], e_formula[ok], color=style.C_ZIGZAG, zorder=2)
    ax.plot([r["H"] for r in rows], [r["lattice_sum"] for r in rows], "o", color=style.C_ZIGZAG, mfc="white", mew=0.9, ms=4, zorder=3)
    arm = r3["single_flip"]["armchair"]
    ax.plot([r["H"] for r in arm], [r["e_min"] for r in arm], "s", color=style.C_ARMCHAIR, mfc="white", mew=0.9, ms=3.6, zorder=3)
    ax.axhline(0, color="#BBBBBB", lw=0.6, zorder=0)
    ax.set_xscale("log")
    ax.set_xlim(2.0, 100)
    ax.set_ylim(-3.6, 2.4)
    ax.set_xticks([3, 10, 30, 100])
    ax.set_xticklabels(["3", "10", "30", "100"])
    ax.set_xlabel(r"Distance between edge rows, $H$ (bond lengths)")
    ax.set_ylabel(r"Defect energy $e_1$ ($D$)")
    ax.text(30, 1.98, "armchair", color=style.C_ARMCHAIR, ha="center", va="center")
    ax.text(5.2, -1.75, "zigzag", color=style.C_ZIGZAG, ha="center", va="center")
    ax.annotate(r"$-\ln(H/H_0)$", (60, -math.log(60 / r7["H0_closed"])), xytext=(21, -3.15), color=style.GREY,
                arrowprops=dict(arrowstyle="-", color=style.GREY, lw=0.5), ha="center", va="center")
    return fig


if __name__ == "__main__":
    style.save(make(), "fig2_edge_energy")
