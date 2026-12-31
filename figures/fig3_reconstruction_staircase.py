"""Fig. 3: one-third reconstruction and the field staircase (vertex-charge model).
python figures/fig3_reconstruction_staircase.py   Reads results/03_strip_charge_model.json."""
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
    rows = json.load(open(ROOT / "results" / "03_strip_charge_model.json"))["field"]
    fig, (a, b) = plt.subplots(2, 1, figsize=(style.COL1, 4.3))
    fig.subplots_adjust(left=0.17, right=0.975, bottom=0.095, top=0.955, hspace=0.42)
    for row, col, mk in zip(rows, (style.C_NARROW, style.C_WIDE), ("o", "s")):
        lab = r"$H = %.1f$" % row["H"]
        a.plot(row["rho_all"], row["e_all"], mk, color=col, ms=1.8, mew=0, label=lab)
        rho, hb = np.array(row["rho"]), np.array(row["h_boundaries"])
        xl = (-0.26, 0.11)
        up = np.clip(np.r_[np.inf, hb], *xl)
        lo = np.clip(np.r_[hb, -np.inf], *xl)
        X, Y = [], []
        for j in range(len(rho) - 1, -1, -1):
            X += [lo[j], up[j]]
            Y += [rho[j]] * 2
        b.plot(X, Y, color=col, lw=1.0, label=lab)
        b.plot([row["prediction"]], [0.0], "v", color=col, ms=3.5, mfc="white", mew=0.8, clip_on=False, zorder=5)
    a.axvline(1 / 3, color="#BBBBBB", lw=0.6, zorder=0)
    a.set_xlim(-0.03, 1.03)
    a.set_xticks([0, 1 / 3, 2 / 3, 1])
    a.set_xticklabels(["0", "1/3", "2/3", "1"])
    a.set_xlabel(r"Edge defect density $\rho$")
    a.set_ylabel(r"Energy per edge site ($D$)")
    a.legend(loc="upper left")
    b.axhline(1 / 3, color="#BBBBBB", lw=0.6, zorder=0)
    b.axvline(0, color="#BBBBBB", lw=0.6, zorder=0)
    b.set_xlim(-0.26, 0.11)
    b.set_ylim(-0.03, 1.03)
    b.set_yticks([0, 1 / 3, 1 / 2, 1])
    b.set_yticklabels(["0", "1/3", "1/2", "1"])
    b.set_xlabel(r"Field across the strip, $h$ ($D$ per moment)")
    b.set_ylabel(r"Defect density $\rho$")
    b.legend(loc="upper right")
    style.panel_label(a, "a")
    style.panel_label(b, "b")
    return fig


if __name__ == "__main__":
    style.save(make(), "fig3_reconstruction_staircase")
