"""Fig. 6: the reconstructed strip and the walls made by removing or adding one defect.
python figures/fig6_strip_states.py   Reads data/example_states.npz (scripts/13_example_states.py)."""
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(ROOT))
import style  # noqa: E402
import lattice_draw as ld  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from polar_edges import core as pe  # noqa: E402


def make():
    style.apply()
    st = np.load(ROOT / "data" / "example_states.npz")
    S = pe.spin_strip(6, 12)
    fig, axs = plt.subplots(3, 1, figsize=(style.COL1, 4.75))
    fig.subplots_adjust(left=0.01, right=0.99, bottom=0.075, top=0.965, hspace=0.16)
    for ax, n, lab, t in zip(axs, (3, 4, 5), "abc", (r"$\rho = 1/4$", r"$\rho = 1/3$", r"$\rho = 5/12$")):
        ld.draw_strip(ax, S, st["f5_n%d" % n].astype(float), shade=True, ms=2.1, lw_d=1.1)
        ax.set_xlim(-0.9, S["Lx"] - 0.1)
        ax.set_ylim(S["V"][:, 1].min() - 0.7, S["V"][:, 1].max() + 0.7)
        ax.set_title("(%s)  %s" % (lab, t), loc="left", pad=1.5, fontsize=8)
    h = [Patch(fc="#F2D7A6", ec="none", label="three dimers"), Patch(fc="#A9CCE3", ec="none", label="two dimers (meta)"),
         plt.Line2D([], [], marker="o", ls="none", mfc="none", mec=style.C_ZIGZAG, ms=6.0, mew=1.0, label="charge defect")]
    fig.legend(handles=h, loc="lower center", ncols=3, handletextpad=0.5, columnspacing=1.4)
    return fig


if __name__ == "__main__":
    style.save(make(), "fig6_strip_states")
