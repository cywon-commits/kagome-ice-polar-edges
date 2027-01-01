"""Fig. 2: how charge order ends at a zigzag and at an armchair edge.  python figures/fig2_polar_edges.py
Reads data/example_states.npz (scripts/13_example_states.py)."""
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(ROOT))
import style  # noqa: E402
import lattice_draw as ld  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from polar_edges import core as pe  # noqa: E402

S3 = np.sqrt(3.0)


def make():
    style.apply()
    st = np.load(ROOT / "data" / "example_states.npz")
    S = pe.spin_strip(5, 6)
    fig, axs = plt.subplots(1, 3, figsize=(style.COL2, 2.7))
    fig.subplots_adjust(left=0.01, right=0.99, bottom=0.1, top=0.92, wspace=0.06)
    xl = (-0.3 * S3, 5.8 * S3)
    ytop, ybot = S["V"][:, 1].max(), S["V"][:, 1].min()
    for ax, key in ((axs[0], "f1_rho0"), (axs[2], "f1_third")):
        ld.draw_strip(ax, S, st[key].astype(float), ms=3.6, lw_d=1.8)
        ax.set_xlim(*xl)
        ax.set_ylim(ybot - 1.5, ytop + 1.5)
    axs[0].text(np.mean(xl), ytop + 0.95, r"bound charge $-2/3$ per edge site", ha="center", va="center", color=style.C_ZIGZAG)
    axs[0].text(np.mean(xl), ybot - 0.95, r"$+2/3$ per edge site", ha="center", va="center", color=style.C_ZIGZAG)
    axs[2].text(np.mean(xl), ytop + 0.95, "one defect per three edge sites", ha="center", va="center", color=style.C_ZIGZAG)
    axs[2].text(np.mean(xl), ybot - 0.95, "edges compensated", ha="center", va="center", color=style.C_ZIGZAG)
    # armchair strip: vertex charges of the charge-ordered state
    # armchair strip: lowest dimer covering from exact enumeration (scripts/14_armchair_strip.py)
    Sa = pe.armchair_strip(8, 2)
    ax = axs[1]
    ld.draw_strip(ax, Sa, st["armchair_8_2"].astype(float), ms=3.6, lw_d=1.8)
    span = xl[1] - xl[0]
    cy = (Sa["V"][:, 1].max() + Sa["V"][:, 1].min()) / 2
    hh = (ytop - ybot) / 2 + 1.5
    ax.set_xlim(0.25, 0.25 + span)
    ax.set_ylim(cy - hh, cy + hh)
    ax.text(0.25 + span / 2, cy + hh - 0.55, "no bound charge", ha="center", va="center", color=style.C_ARMCHAIR)
    ax.text(0.25 + span / 2, cy - hh + 0.55, "armchair edges: no defects", ha="center", va="center", color=style.C_ARMCHAIR)
    for ax, s in zip(axs, "abc"):
        ax.text(0.01, 1.0, "(%s)" % s, transform=ax.transAxes, fontsize=9, fontweight="bold", va="bottom", ha="left")
    h = [plt.Line2D([], [], marker="o", ls="none", mfc="black", mec="black", ms=3.6, label=r"vertex charge $+1$"),
         plt.Line2D([], [], marker="o", ls="none", mfc="white", mec="black", ms=3.6, label=r"$-1$"),
         plt.Line2D([], [], color="black", lw=1.8, label="dimer (minority spin)"),
         plt.Line2D([], [], marker="o", ls="none", mfc="none", mec=style.C_ZIGZAG, ms=7.0, mew=1.0, label="charge defect")]
    fig.legend(handles=h, loc="lower center", ncols=4, handletextpad=0.5, columnspacing=1.8)
    return fig


if __name__ == "__main__":
    style.save(make(), "fig2_polar_edges")
