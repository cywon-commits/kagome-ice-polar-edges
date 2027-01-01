"""Drawing helpers for strip states (Figs. 1 and 4)."""
import numpy as np
from matplotlib.collections import LineCollection, PolyCollection

import style


def vertex_charges(S, s):
    tot = np.zeros(S["nV"])
    np.add.at(tot, S["BA"][:, 0], s)
    np.add.at(tot, S["BA"][:, 1], s)
    return np.where(S["sub"] == 0, 1, -1) * tot


def hex_types(S, s):
    d = (s[S["hexb"]] == -1)
    k = d.sum(1)
    alt = d[:, 0::2].all(1) | d[:, 1::2].all(1)
    meta = np.zeros(len(k), bool)
    for a in range(6):
        meta |= d[:, a] & d[:, (a + 2) % 6]
    return (k == 3) & alt, (k == 2) & meta


def hex_polys(S):
    Lx = S["Lx"]
    ang = np.pi / 2 + np.arange(6) * np.pi / 3
    hv = np.c_[np.cos(ang), np.sin(ang)]
    cents = []
    for hb in S["hexb"]:
        p = S["pos"][hb].copy()
        p[:, 0] -= Lx * np.round((p[:, 0] - p[0, 0]) / Lx)
        cents.append(p.mean(0))
    return [c + hv for c in cents]


def draw_strip(ax, S, s, shade=False, ms=3.0, lw_d=1.6):
    """Bonds (thin), dimers s = -1 (thick), vertex charges (filled +, open -, none for 0), defects ringed."""
    Lx = S["Lx"]
    if shade:
        f, m = hex_types(S, s)
        polys = hex_polys(S)
        for sel, col in ((f, "#F2D7A6"), (m, "#A9CCE3")):
            for dx in (-Lx, 0, Lx):
                ax.add_collection(PolyCollection([polys[i] + [dx, 0] for i in np.where(sel)[0]], facecolors=col, edgecolors="none", zorder=0))
    half = S["e"] / 2
    for dx in (-Lx, 0, Lx):
        seg = np.stack([S["pos"] - half + [dx, 0], S["pos"] + half + [dx, 0]], axis=1)
        ax.add_collection(LineCollection(seg[s > 0], colors="#B8B8B8", linewidths=0.5, zorder=1))
        ax.add_collection(LineCollection(seg[s < 0], colors="black", linewidths=lw_d, capstyle="round", zorder=2))
    Q = vertex_charges(S, s)
    stag = np.where(S["sub"] == 0, 1, -1)
    defect = (S["deg"] == 3) & (np.round(Q) == -stag)
    V = S["V"]
    for dx in (-Lx, 0, Lx):
        ax.plot(V[Q > 0.5, 0] + dx, V[Q > 0.5, 1], "o", ms=ms, mfc="black", mec="black", mew=0.5, zorder=3)
        ax.plot(V[Q < -0.5, 0] + dx, V[Q < -0.5, 1], "o", ms=ms, mfc="white", mec="black", mew=0.5, zorder=3)
        ax.plot(V[defect, 0] + dx, V[defect, 1], "o", ms=ms + 4.0, mfc="none", mec=style.C_ZIGZAG, mew=1.0, zorder=4)
    ax.set_aspect("equal")
    ax.axis("off")
    return Q, defect
