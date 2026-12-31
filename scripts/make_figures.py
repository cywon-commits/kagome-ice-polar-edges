"""Draw the figures from results/ and data/ (run the numbered scripts first)."""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import LineCollection, PolyCollection
from matplotlib.colors import LinearSegmentedColormap

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from polar_edges import core as pe  # noqa: E402

FIG = ROOT / "figures"
FIG.mkdir(exist_ok=True)
plt.rcParams.update({"font.size": 11, "axes.titlesize": 11, "axes.labelsize": 11, "legend.fontsize": 10,
                     "xtick.labelsize": 9, "ytick.labelsize": 9, "axes.spines.top": False,
                     "axes.spines.right": False, "legend.frameon": False, "axes.titlelocation": "left",
                     "savefig.dpi": 300, "savefig.bbox": "tight"})
RED, BLUE, GREY = "#C0392B", "#1F5FA8", "#6B6B6B"

# 1. lowest tilings (defects forbidden): local polarization
gt = np.load(ROOT / "data" / "ground_tilings.npz")
cmap = LinearSegmentedColormap.from_list("ylorrd_trunc", matplotlib.colormaps["YlOrRd"](np.linspace(0.0, 0.75, 256)))
ang = np.pi / 2 + np.arange(6) * np.pi / 3
hexv = np.c_[np.cos(ang), np.sin(ang)]
fig, axs = plt.subplots(2, 2, figsize=(8.6, 8.4), layout="constrained")
for ax, N in zip(axs.ravel(), [4, 8, 12, 16]):
    F = pe.flake(N)
    s = gt["N%d" % N].astype(float)
    pc = PolyCollection([c + hexv for c in F["cents"]], array=pe.tilt(F, s), cmap=cmap, edgecolors="#BBBBBB", linewidths=0.3)
    pc.set_clim(0, 1)
    ax.add_collection(pc)
    ax.add_collection(LineCollection([[F["V"][a], F["V"][b]] for a, b in F["BA"][s < 0]], colors="black",
                                     linewidths=0.4 + 8.0 / N, capstyle="round"))
    ax.set_aspect("equal")
    ax.autoscale()
    ax.margins(0.03)
    ax.set_axis_off()
    ax.set_title("N = %d  (%d hexagons)" % (N, len(F["hexb"])))
cb = fig.colorbar(pc, ax=axs, location="bottom", shrink=0.6, aspect=30, pad=0.02)
cb.set_label("Local dimer-orientation polarization  (0: √3×√3 order, 1: saturated magnetization)")
fig.suptitle("Lowest-energy dimer tilings of open hexagonal kagome samples (point dipoles, defects forbidden)", fontsize=11, x=0.02, ha="left")
fig.savefig(FIG / "ground_tilings_tilt.png")
plt.close(fig)

# 2. vertex charges of the lowest state found in the full spin space, N = 10
st = np.load(ROOT / "data" / "states_ell0.9.npz")
F = pe.flake(10)
b3, b2, Q = pe.defects(F, st["full_N10"].astype(float))
V = F["V"]
fig, ax = plt.subplots(figsize=(6.4, 6.6), layout="constrained")
ax.add_collection(LineCollection([[V[u], V[v]] for u, v in F["B"]], colors="#CCCCCC", linewidths=0.6, zorder=1))
ax.scatter(*V[Q == 1].T, s=16, marker="o", color=RED, label="Q = +1", zorder=2)
ax.scatter(*V[Q == -1].T, s=16, marker="s", color=BLUE, label="Q = −1", zorder=2)
ax.scatter(*V[(F["deg"] == 2) & (Q == 0)].T, s=10, marker="D", color=GREY, label="Q = 0 (edge tip)", zorder=2)
ax.scatter(*V[b3].T, s=150, marker="o", facecolors="none", edgecolors="black", linewidths=1.6, label="wrong-sign charge (defect)", zorder=3)
ax.set_aspect("equal")
ax.margins(0.03)
ax.set_axis_off()
ax.set_title("Vertex charges in the lowest state found, N = 10, island length 0.9")
fig.legend(loc="outside lower center", ncols=2)
fig.savefig(FIG / "edge_defects_N10.png")
plt.close(fig)

# 3. polarity of the edge and the optimal defect density
r3 = json.load(open(ROOT / "results" / "03_strip_charge_model.json"))
sz = np.array([[r["H"], r["e_min"]] for r in r3["single_flip"]["zigzag"]])
sa = np.array([[r["H"], r["e_min"]] for r in r3["single_flip"]["armchair"]])
sl, H0 = r3["log_fit"]["slope"], r3["log_fit"]["H0"]
fig, (a, b) = plt.subplots(1, 2, figsize=(9.2, 3.9), layout="constrained")
hh = np.logspace(np.log10(2.2), 2, 100)
a.axhline(0, color="#BBBBBB", lw=0.8, zorder=0)
a.plot(hh, sl * np.log(hh / H0), color=GREY, lw=1, zorder=1)
a.plot(sz[:, 0], sz[:, 1], "o", color=RED, ms=6, zorder=3)
a.plot(sa[:, 0], sa[:, 1], "s", color=BLUE, ms=6, zorder=3)
a.set_xscale("log")
a.set_xticks([3, 10, 30, 100])
a.set_xticklabels(["3", "10", "30", "100"])
a.set_xlim(2, 110)
a.set_ylim(-3.6, 2.6)
a.set_xlabel("Separation of the two edge rows (bond lengths)")
a.set_ylabel("Energy of one edge sign flip (D)")
a.text(105, 2.2, "armchair edge", color=BLUE, ha="right", va="center")
a.text(2.3, -1.4, "zigzag edge", color=RED, ha="left", va="center")
a.text(105, -1.3, "line: %.2f ln(H / %.1f)" % (sl, H0), color=GREY, ha="right", va="center", fontsize=10)
a.set_title("One wrong-sign charge at the edge")
cur = np.array(next(d["curve"] for d in r3["density"] if d["curve"]))
Hc = next(d["H"] for d in r3["density"] if d["curve"])
b.axhline(0, color="#BBBBBB", lw=0.8, zorder=0)
b.plot(cur[:, 0], cur[:, 1], "-o", color=RED, ms=3.5, lw=1)
i = int(np.argmin(cur[:, 1]))
b.plot([cur[i, 0]], [cur[i, 1]], "o", ms=9, mfc="none", mec="black", mew=1.4)
b.annotate("minimum at 1/3", (cur[i, 0], cur[i, 1]), xytext=(0.36, -0.72), ha="left", arrowprops=dict(arrowstyle="-", color=GREY, lw=0.8))
b.set_xlabel("Defect density (per edge-row site)")
b.set_ylabel("Energy per edge-row site (D)")
b.set_xlim(-0.02, 0.52)
b.set_title("Zigzag strip, edge rows %.1f bond lengths apart" % Hc)
fig.savefig(FIG / "edge_polarity.png")
plt.close(fig)

# 4. staircase in an in-plane field across the strip
fig, ax = plt.subplots(figsize=(6.4, 4.2), layout="constrained")
allh = np.concatenate([np.array(row["h_boundaries"]) for row in r3["field"]])
xl = (1.08 * allh.min(), 1.6 * allh.max())
for row, col, ls in zip(r3["field"], (RED, BLUE), ("-", "--")):
    rho = np.array(row["rho"])
    hb = np.array(row["h_boundaries"])
    mag = 1 - 2 * rho * row["H"] / row["npairs"]          # magnetization across the strip, in units of its rho = 0 value
    up = np.clip(np.r_[np.inf, hb], *xl)
    lo = np.clip(np.r_[hb, -np.inf], *xl)
    X, Y = [], []
    for j in range(len(rho) - 1, -1, -1):
        X += [lo[j], up[j]]
        Y += [mag[j]] * 2
    ax.plot(X, Y, color=col, ls=ls, lw=1.6, label="edge rows %.1f apart" % row["H"])
ax.axhline(0, color="#BBBBBB", lw=0.8, zorder=0)
ax.axvline(0, color="#BBBBBB", lw=0.8, zorder=0)
ax.set_xlim(*xl)
ax.set_ylim(-2.15, 1.2)
ax.set_yticks([-2, -1, 0, 1])
ax.set_xlabel("In-plane field across the strip, h (D per island moment)")
ax.set_ylabel("Magnetization across the strip (units of its ρ = 0 value)")
ax.legend(loc="lower right")
ax.text(-0.16, -1.82, "ρ = 1 on the lowest step", ha="left", va="center", color=GREY, fontsize=10)
ax.text(0.085, 0.84, "ρ = 0 on the top step", ha="center", va="center", color=GREY, fontsize=10)
ax.annotate("ρ = 1/3", (0.0, 0.0), xytext=(0.25 * xl[1], -0.75), ha="left", fontsize=10, color=GREY, arrowprops=dict(arrowstyle="-", color=GREY, lw=0.8))
ax.set_title("Field-driven staircase of edge defect density ρ in a zigzag strip")
fig.savefig(FIG / "field_staircase.png")
plt.close(fig)

# 5. plateau width: second difference grows linearly with the strip width
r4 = json.load(open(ROOT / "results" / "04_strip_plateau_width.json"))
fig, ax = plt.subplots(figsize=(6.4, 4.2), layout="constrained")
for ell, col, mk in ((0.0, RED, "o"), (0.5, BLUE, "s"), (0.8, GREY, "D")):
    rr = [r for r in r4["rows"] if r["ell"] == ell]
    H = np.array([r["H"] for r in rr])
    D2 = np.array([r["D2"] for r in rr])
    eps = r4["eps"][str(ell)]
    ax.plot(H, D2, mk, color=col, ms=6, label="island length %.1f (ε = %.3f D)" % (ell, eps))
    ax.plot(H, D2[-1] + 2 * eps * (H - H[-1]), color=col, lw=1)
ax.set_xlabel("Separation of the two edge rows, H (bond lengths)")
ax.set_ylabel("E(3) + E(5) − 2E(4)  (D)")
ax.set_xlim(0, 24)
ax.set_ylim(0, None)
ax.legend(loc="upper left", title="lines: slope 2ε through the last point")
ax.set_title("Cost of leaving edge-defect density 1/3 in a zigzag strip")
fig.savefig(FIG / "plateau_width.png")
plt.close(fig)
print("figures written to", FIG)
