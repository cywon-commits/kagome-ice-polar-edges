"""Fig. 1: how charge order ends at a zigzag and at an armchair edge.  python figures/fig1_polar_edges.py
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
from matplotlib.collections import LineCollection  # noqa: E402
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
    V, Q, T, edge = pe.charge_strip("armchair", 6.5)
    ax = axs[1]
    reps = range(-1, 6)
    P = np.concatenate([V + k * np.asarray(T) for k in reps])[:, ::-1]      # swap axes: edges horizontal, period 3 along x
    Qr = np.tile(Q, len(reps))
    d = np.linalg.norm(P[:, None, :] - P[None, :, :], axis=2)
    i, j = np.where(np.triu(np.abs(d - 1.0) < 1e-6))
    ax.add_collection(LineCollection(np.stack([P[i], P[j]], axis=1), colors="#B8B8B8", linewidths=0.5, zorder=1))
    ax.plot(P[Qr > 0.5, 0], P[Qr > 0.5, 1], "o", ms=3.6, mfc="black", mec="black", mew=0.5, zorder=3)
    ax.plot(P[Qr < -0.5, 0], P[Qr < -0.5, 1], "o", ms=3.6, mfc="white", mec="black", mew=0.5, zorder=3)
    ax.set_aspect("equal")
    ax.axis("off")
    lo, hi = P[:, 1].min(), P[:, 1].max()
    span, c0, cy = xl[1] - xl[0], 4.5, (P[:, 1].min() + P[:, 1].max()) / 2
    hh = (ytop - ybot) / 2 + 1.5
    ax.set_xlim(c0 - span / 2, c0 + span / 2)
    ax.set_ylim(cy - hh, cy + hh)
    ax.text(c0, cy + hh - 0.55, "armchair edge: no bound charge", ha="center", va="center", color=style.C_ARMCHAIR)
    for ax, s in zip(axs, "abc"):
        ax.text(0.01, 1.0, "(%s)" % s, transform=ax.transAxes, fontsize=9, fontweight="bold", va="bottom", ha="left")
    h = [plt.Line2D([], [], marker="o", ls="none", mfc="black", mec="black", ms=3.6, label=r"vertex charge $+1$"),
         plt.Line2D([], [], marker="o", ls="none", mfc="white", mec="black", ms=3.6, label=r"$-1$"),
         plt.Line2D([], [], color="black", lw=1.8, label="dimer (minority spin)"),
         plt.Line2D([], [], marker="o", ls="none", mfc="none", mec=style.C_ZIGZAG, ms=7.0, mew=1.0, label="charge defect")]
    fig.legend(handles=h, loc="lower center", ncols=4, handletextpad=0.5, columnspacing=1.8)
    return fig


if __name__ == "__main__":
    style.save(make(), "fig1_polar_edges")
