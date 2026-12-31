"""Shared style for all manuscript figures. Figures are made at final width:
single column 3.375 in, double column 7.0 in; text 7-9 pt at that size."""
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

COL1, COL2 = 3.375, 7.0
# Okabe-Ito colours with fixed meanings across the figure set
C_ZIGZAG, C_ARMCHAIR = "#D55E00", "#0072B2"
C_ELL = {0.0: "#D55E00", 0.5: "#0072B2", 0.8: "#009E73"}     # island length l
M_ELL = {0.0: "o", 0.5: "s", 0.8: "^"}
C_WIDE, C_NARROW = "#000000", "#CC79A7"
GREY = "#6B6B6B"


def apply():
    plt.rcParams.update({
        "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8, "legend.fontsize": 7,
        "xtick.labelsize": 7, "ytick.labelsize": 7, "font.family": "DejaVu Sans", "mathtext.fontset": "dejavusans",
        "axes.linewidth": 0.6, "lines.linewidth": 1.0, "lines.markersize": 3.5,
        "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
        "xtick.direction": "out", "ytick.direction": "out", "legend.frameon": False,
        "legend.handlelength": 1.6, "legend.borderaxespad": 0.3,
        "pdf.fonttype": 42, "ps.fonttype": 42, "savefig.dpi": 600, "savefig.bbox": "standard",
    })


def panel_label(ax, s, x=-0.19, y=1.02):
    ax.text(x, y, "(%s)" % s, transform=ax.transAxes, fontsize=9, fontweight="bold", va="bottom", ha="left")


def save(fig, stem):
    from pathlib import Path
    out = Path(__file__).resolve().parent
    fig.savefig(out / (stem + ".pdf"))
    fig.savefig(out / (stem + ".png"), dpi=300)
