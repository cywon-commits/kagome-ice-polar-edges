"""Fig. 5: the pair model as a vertex energy of lozenge tilings, and its test on periodic bulk tilings.
python figures/fig5_pair_model.py   Reads results/11_bulk_tilings.json."""
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import style  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402


S3 = np.sqrt(3.0)
A1, A2 = np.array([S3, 0.0]), np.array([S3 / 2, 1.5])
DEL = np.array([[0.0, 1.0], [-S3 / 2, -0.5], [S3 / 2, -0.5]])
SHADE = ["#FFFFFF", "#D9D9D9", "#9E9E9E"]                      # one grey per lozenge orientation
TILINGS = [                                                    # (label, energy per vertex, dimer bond of A(n1, n2))
    ("dice", r"$-2w$", lambda n1, n2: (n1 - n2) % 3),
    ("herringbone", r"$-w$", lambda n1, n2: 1 + n2 % 2),
    ("one orientation", r"$+p$", lambda n1, n2: 1),
]


def draw_tiling(ax, alpha, half=(6.0, 4.76)):
    """Lozenge of a dimer: the two hexagon centres next to the bond and the two beyond its ends."""
    from matplotlib.patches import Polygon
    for n1 in range(-14, 15):
        for n2 in range(-9, 10):
            a = alpha(n1, n2)
            d = DEL[a]
            m = n1 * A1 + n2 * A2 + d / 2
            n = np.array([-d[1], d[0]]) * S3 / 2
            if abs(m[0]) > half[0] + 1.6 or abs(m[1]) > half[1] + 1.6:
                continue
            ax.add_patch(Polygon([m + n, m + 1.5 * d, m - n, m - 1.5 * d], closed=True, fc=SHADE[a], ec="black", lw=0.5, joinstyle="round"))
    ax.set_xlim(-half[0], half[0])
    ax.set_ylim(-half[1], half[1])
    ax.set_aspect("equal")
    ax.axis("off")


def make():
    style.apply()
    r = json.load(open(ROOT / "results" / "11_bulk_tilings.json"))
    fig = plt.figure(figsize=(style.COL1, 4.05))
    for i, (name, evert, alpha) in enumerate(TILINGS):
        axt = fig.add_axes([0.035 + 0.325 * i, 0.725, 0.28, 0.185])
        draw_tiling(axt, alpha)
        axt.text(0.5, 1.07, name, transform=axt.transAxes, ha="center", va="bottom")
        axt.text(0.5, -0.07, evert + " per vertex", transform=axt.transAxes, ha="center", va="top", fontsize=7)
        if i == 0:
            style.panel_label(axt, "a", x=-0.10, y=1.30)
    ax = fig.add_axes([0.16, 0.095, 0.815, 0.515])
    style.panel_label(ax, "b", x=-0.19, y=1.01)
    ax.plot([-2.2, 0.5], [-2.2, 0.5], color=style.GREY, lw=0.7, zorder=1)
    for ell in (0.0, 0.5, 0.8):
        f = r["fits"][str(ell)]
        x = [(-s["n2"] * f["w"] + s["hp"] * f["p"]) / f["w"] for s in r["states"].values()]
        y = [(s["e"][str(ell)]["extrapolated"] - f["e0"]) / f["w"] for s in r["states"].values()]
        ax.plot(x, y, style.M_ELL[ell], color=style.C_ELL[ell], mfc="none", mew=0.9, ms=3.2 + 2.2 * (0.8 - ell) / 0.8,
                label=r"$\ell = %g$" % ell, zorder=3)
    ax.set_xlim(-2.2, 0.5)
    ax.set_ylim(-2.2, 0.5)
    ax.set_xlabel(r"Pair model, $(-w\,n_2 + p\,h_p)/w$")
    ax.set_ylabel(r"Lattice sum, $(e - e_0)/w$")
    ax.legend(loc="upper left")
    ax.text(-1.90, -2.02, "dice", ha="left", va="center", color=style.GREY)
    ax.text(-0.90, -1.04, "herringbone", ha="left", va="center", color=style.GREY)
    ax.text(-0.66, -0.30, "mixed chains", ha="right", va="center", color=style.GREY)
    ax.text(0.16, 0.30, "one orientation", ha="right", va="center", color=style.GREY)
    return fig


if __name__ == "__main__":
    style.save(make(), "fig5_pair_model")
