"""Fig. 7: both plateau thresholds grow by 3w per zigzag chain.
python figures/fig7_thresholds.py   Reads results/12_plateau_thresholds.json, 11_bulk_tilings.json, 12_threshold_slopes.json."""
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import style  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402


def make():
    style.apply()
    d = json.load(open(ROOT / "results" / "12_plateau_thresholds.json"))
    bulk = json.load(open(ROOT / "results" / "11_bulk_tilings.json"))["fits"]
    sl = json.load(open(ROOT / "results" / "12_threshold_slopes.json"))
    fig, (a, b) = plt.subplots(2, 1, figsize=(style.COL1, 4.4), height_ratios=(1.25, 1))
    fig.subplots_adjust(left=0.16, right=0.975, bottom=0.09, top=0.955, hspace=0.40)
    for ell in (0.0, 0.5, 0.8):
        rows = sorted([r for r in d["rows"] if r["ell"] == ell], key=lambda r: r["nz"])
        n = np.array([r["nz"] - 1 for r in rows], float)
        w = bulk[str(ell)]["w"]
        nn = np.linspace(3, 31, 100)
        for key, fill in (("D_plus", True), ("D_minus", False)):
            y = np.array([r[key] for r in rows])
            m = n >= 7                                             # a + b ln n fitted, slope fixed at the bulk value 3w
            A = np.c_[np.ones(m.sum()), np.log(n[m])]
            c, *_ = np.linalg.lstsq(A, y[m] - 3 * w * n[m], rcond=None)
            a.plot(nn, c[0] + c[1] * np.log(nn) + 3 * w * nn, color=style.C_ELL[ell], lw=0.7, zorder=2)
            a.plot(n, y, style.M_ELL[ell], color=style.C_ELL[ell], mfc=style.C_ELL[ell] if fill else "white", mew=0.8, zorder=3)
            b.plot([3 * w], [sl[str(ell)][key]["c_fit_wide"]], style.M_ELL[ell], color=style.C_ELL[ell],
                   mfc=style.C_ELL[ell] if fill else "white", mew=0.8, ms=4.5, zorder=3)
    a.set_xlim(0, 33)
    a.set_ylim(0, 9.6)
    a.set_xlabel(r"Number of zigzag chains minus one, $n$")
    a.set_ylabel(r"Energy difference ($D$)")
    h = [Line2D([], [], marker=style.M_ELL[e], color=style.C_ELL[e], ls="none", label=r"$\ell = %g$" % e) for e in (0.0, 0.5, 0.8)]
    h += [Line2D([], [], marker="o", color=style.GREY, ls="none", label=r"$E(1/4) - E(1/3)$"),
          Line2D([], [], marker="o", color=style.GREY, mfc="white", ls="none", label=r"$E(5/12) - E(1/3)$")]
    a.legend(handles=h, loc="upper left")
    b.plot([0, 0.31], [0, 0.31], color=style.GREY, lw=0.7, zorder=1)
    b.set_xlim(0, 0.31)
    b.set_ylim(0, 0.31)
    b.set_xticks([0, 0.1, 0.2, 0.3])
    b.set_yticks([0, 0.1, 0.2, 0.3])
    b.set_xlabel(r"Bulk prediction $3w$ ($D$)")
    b.set_ylabel(r"Fitted slope per chain ($D$)")
    style.panel_label(a, "a")
    style.panel_label(b, "b")
    return fig


if __name__ == "__main__":
    style.save(make(), "fig7_thresholds")
