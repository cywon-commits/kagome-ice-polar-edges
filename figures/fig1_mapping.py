"""Fig. 1: from island moments to vertex charges to dimers.  python figures/fig1_mapping.py
Reads data/example_states.npz (scripts/13_example_states.py): interior of the rho = 1/3 strip state."""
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

ISLAND = "#CFCFCF"


def make():
    style.apply()
    S = pe.spin_strip(6, 12)
    s = np.load(ROOT / "data" / "example_states.npz")["f5_n4"].astype(float)
    Q = ld.vertex_charges(S, s)
    V, pos, e = S["V"], S["pos"], S["e"]
    yc = (V[:, 1].max() + V[:, 1].min()) / 2
    x0 = 3 * np.sqrt(3)
    xl, yl = (x0 - 0.3, x0 + 5.5), (yc - 2.95, yc + 2.95)
    inb = (pos[:, 0] > xl[0]) & (pos[:, 0] < xl[1]) & (pos[:, 1] > yl[0] + 0.3) & (pos[:, 1] < yl[1] - 0.3)
    inv = (V[:, 0] > xl[0]) & (V[:, 0] < xl[1]) & (V[:, 1] > yl[0] + 0.3) & (V[:, 1] < yl[1] - 0.3)
    fig, axs = plt.subplots(1, 3, figsize=(style.COL2, 2.55))
    fig.subplots_adjust(left=0.01, right=0.99, bottom=0.105, top=0.9, wspace=0.05)
    bar = np.stack([pos - 0.36 * e, pos + 0.36 * e], axis=1)

    def islands(ax, sel, color, lw):
        ax.add_collection(LineCollection(bar[sel], colors=color, linewidths=lw, capstyle="round", zorder=1))

    def arrows(ax, sel, color):
        for b in np.where(sel)[0]:
            d = s[b] * e[b]
            ax.annotate("", xy=pos[b] + 0.27 * d, xytext=pos[b] - 0.27 * d, zorder=2,
                        arrowprops=dict(arrowstyle="-|>", color=color, lw=0.8, mutation_scale=6.5, shrinkA=0, shrinkB=0))

    def charges(ax):
        p, m = inv & (Q > 0.5), inv & (Q < -0.5)
        ax.plot(V[p, 0], V[p, 1], "o", ms=5.2, mfc="black", mec="black", mew=0.6, zorder=4)
        ax.plot(V[m, 0], V[m, 1], "o", ms=5.2, mfc="white", mec="black", mew=0.6, zorder=4)

    a, b, c = axs
    islands(a, inb, ISLAND, 5.0)
    arrows(a, inb, "black")
    islands(b, inb, ISLAND, 5.0)
    arrows(b, inb, "black")
    charges(b)
    dim = inb & (s < 0)
    islands(c, inb & (s > 0), ISLAND, 5.0)
    islands(c, dim, "black", 5.0)
    arrows(c, inb & (s > 0), style.GREY)
    arrows(c, dim, "white")
    charges(c)
    for ax, lab, t in zip(axs, "abc", ("Island moments", "Vertex charges", "Dimers")):
        ax.set_xlim(*xl)
        ax.set_ylim(*yl)
        ax.set_aspect("equal")
        ax.axis("off")
        ax.text(0.01, 1.0, "(%s)" % lab, transform=ax.transAxes, fontsize=9, fontweight="bold", va="bottom", ha="left")
        ax.text(0.12, 1.0, t, transform=ax.transAxes, fontsize=8, va="bottom", ha="left")
    h = [plt.Line2D([], [], marker="o", ls="none", mfc="black", mec="black", ms=5.2, label=r"$Q=+1$: two moments out, one in"),
         plt.Line2D([], [], marker="o", ls="none", mfc="white", mec="black", ms=5.2, label=r"$Q=-1$: two in, one out"),
         plt.Line2D([], [], color="black", lw=5.0, solid_capstyle="round", label="dimer: the minority moment of both its vertices")]
    fig.legend(handles=h, loc="lower center", ncols=3, handletextpad=0.6, columnspacing=1.8)
    return fig


if __name__ == "__main__":
    style.save(make(), "fig1_mapping")
