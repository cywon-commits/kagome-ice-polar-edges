"""Infinite strips, Coulomb energy of vertex charges only: polarity of zigzag vs armchair
edges, optimal density of edge sign flips, and the staircase in an in-plane field."""
import json
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from polar_edges import core as pe  # noqa: E402

k = pe.RNN ** 3
out = {}

# --- bulk sanity and single edge sign flip
V, Q, T, edge = pe.charge_strip("zigzag", 30.0)
mid = int(np.argmin(np.abs(V[:, 1] - 15)))
print("bulk check: Q*phi at a central site = %.4f (must be negative)" % (Q[mid] * pe.strip_potential(V, Q, T, mid)))
single = {}
for kind in ("zigzag", "armchair"):
    rows = []
    for w in (5, 8, 12, 20, 32, 50, 80):
        V, Q, T, edge = pe.charge_strip(kind, float(w))
        s = np.where(edge)[0]
        e = np.array([-2 * Q[i] * pe.strip_potential(V, Q, T, i) * k for i in s])
        perp = V[:, 1] if kind == "zigzag" else V[:, 0]
        rows.append(dict(width=w, H=float(perp[s].max() - perp[s].min()), e_min=float(e.min()), e_max=float(e.max())))
        print("%-8s width %3d: edge-row separation %.1f, single flip %.4f D" % (kind, w, rows[-1]["H"], rows[-1]["e_min"]), flush=True)
    single[kind] = rows
out["single_flip"] = single
Hs = np.array([r["H"] for r in single["zigzag"]])
e1s = np.array([r["e_min"] for r in single["zigzag"]])
c = np.polyfit(np.log(Hs[3:]), e1s[3:], 1)
H0 = float(np.exp(-c[1] / c[0]))
out["log_fit"] = dict(slope=float(c[0]), H0=H0)
print("single flip = %.4f ln(H/%.3f)" % (c[0], H0))


def xshift_of(H):
    return pe.S3 / 2 if round((H + 0.5) / 1.5) % 2 == 1 else 0.0


# --- optimal density at zero field
fr = sorted({Fraction(p, q) for q in range(1, 19) for p in range(0, q // 2 + 1)})
dens = []
for H, e1, tag in ([(H, e, "measured") for H, e in zip(Hs[1:], e1s[1:])]
                   + [(H, c[0] * np.log(H / H0), "extrapolated") for H in (300.0, 1000.0)]):
    es = np.array([pe.edge_density_energy(f.numerator, f.denominator, H, e1, xshift_of(H)) for f in fr])
    i = int(np.argmin(es))
    dens.append(dict(H=float(H), e1=float(e1), source=tag, best_density=str(fr[i]), e_best=float(es[i]),
                     curve=[[float(f), float(x)] for f, x in zip(fr, es)] if H == Hs[-1] else None))
    print("H=%7.1f (%s): best density %s, energy/site %.4f" % (H, tag, fr[i], es[i]), flush=True)
out["density"] = dens

# --- field across the strip: energy per edge site gains 2*rho*H*h
# rho runs from 0 (edge of the slope triangle) through 1/3 (centre) to 1 (vertex): see docs/stage1-symmetry.md
fr2 = sorted({Fraction(p, q) for q in range(1, 25) for p in range(0, q + 1)})
field = []
for H, e1 in ((Hs[4], e1s[4]), (Hs[6], e1s[6])):
    rho = np.array([float(f) for f in fr2])
    eC = np.array([pe.edge_density_energy(f.numerator, f.denominator, H, e1, xshift_of(H)) for f in fr2])
    hull = [0]
    for i in range(1, len(rho)):
        while len(hull) >= 2 and ((eC[hull[-1]] - eC[hull[-2]]) * (rho[i] - rho[hull[-2]])
                                  >= (eC[i] - eC[hull[-2]]) * (rho[hull[-1]] - rho[hull[-2]])):
            hull.pop()
        hull.append(i)
    hull = np.array(hull)
    hb = -np.diff(eC[hull]) / np.diff(rho[hull]) / (2 * H)      # boundary fields between hull densities
    j3 = int(np.argmin(np.abs(rho[hull] - 1 / 3)))
    npairs = round((H + 0.5) / 1.5)              # zigzag chains - 1; magnetization per cell = npairs - 2 rho H
    jh = int(np.argmin(np.abs(rho[hull] - 1 / 2)))
    row = dict(H=float(H), npairs=npairs, stable=len(hull), tried=len(rho), h_no_reconstruction=float(hb[0]),
               prediction=float(-e1 / H), plateau_third=[float(hb[j3]), float(hb[j3 - 1])],
               plateau_half=[float(hb[jh]), float(hb[jh - 1])],
               h_full_vertical=float(hb[-1]), rho=rho[hull].tolist(), h_boundaries=hb.tolist(),
               rho_all=rho.tolist(), e_all=eC.tolist())
    field.append(row)
    print({kk: v for kk, v in row.items() if kk not in ("rho", "h_boundaries", "rho_all", "e_all")}, flush=True)
out["field"] = field

(ROOT / "results").mkdir(exist_ok=True)
json.dump(out, open(ROOT / "results" / "03_strip_charge_model.json", "w"), indent=1)
