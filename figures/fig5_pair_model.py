"""Fig. 5: the meta-pair model reproduces the lattice sums of periodic bulk tilings.
python figures/fig5_pair_model.py   Reads results/11_bulk_tilings.json."""
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import style  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402


def make():
    style.apply()
    r = json.load(open(ROOT / "results" / "11_bulk_tilings.json"))
    fig, ax = plt.subplots(figsize=(style.COL1, 2.6))
    fig.subplots_adjust(left=0.16, right=0.975, bottom=0.16, top=0.965)
    ax.plot([-2.2, 0.5], [-2.2, 0.5], color=style.GREY, lw=0.7, zorder=1)
    for ell in (0.0, 0.5, 0.8):
        f = r["fits"][str(ell)]
        x = [(-s["n2"] * f["w"] + s["hp"] * f["p"]) / f["w"] for s in r["states"].values()]
        y = [(s["e"][str(ell)]["extrapolated"] - f["e0"]) / f["w"] for s in r["states"].values()]
        ax.plot(x, y, style.M_ELL[ell], color=style.C_ELL[ell], mfc="none", mew=0.9, ms=3.2 + 2.2 * (0.8 - ell) / 0.8,
                label=r"$\ell = %g$" % ell, zorder=3)
    ax.set_xlim(-2.2, 0.5)
    ax.set_ylim(-2.2, 0.5)
    ax.set_aspect("equal")
    ax.set_xlabel(r"Pair model, $(-w\,n_2 + p\,h_p)/w$")
    ax.set_ylabel(r"Lattice sum, $(e - e_0)/w$")
    ax.legend(loc="upper left")
    ax.text(-1.86, -2.02, r"$\sqrt{3}\times\sqrt{3}$", ha="left", va="center", color=style.GREY)
    ax.text(-0.86, -1.04, "alternating chains", ha="left", va="center", color=style.GREY)
    ax.text(-0.66, -0.30, "mixed chains", ha="right", va="center", color=style.GREY)
    ax.text(0.14, 0.30, "parallel chains,\nstaggered", ha="right", va="center", color=style.GREY, linespacing=1.0)
    return fig


if __name__ == "__main__":
    style.save(make(), "fig5_pair_model")
