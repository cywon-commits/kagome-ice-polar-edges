"""Open hexagonal samples, point dipoles: the charge-ordered (Ice II) manifold is the
set of lozenge tilings; lowest-energy tiling for N = 4 (exact) to 16 (annealing)."""
import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from polar_edges import core as pe  # noqa: E402

rng = np.random.default_rng(20261231)
out = {}
t0 = time.time()

# --- N = 2: full nearest-neighbour ice manifold with open edges
F = pe.flake(2)
S = pe.ice_manifold(F)
z3 = F["deg"] == 3
stag = np.where(F["sub"] == 0, 1, -1)
Q = np.array([pe.charges(F, s.astype(float)) for s in S])
co = np.abs((Q[:, z3] * stag[z3]).sum(1)) == z3.sum()
E = pe.energy(F, S)
M2 = pe.all_matchings(F)
order = np.argsort(E)
fl = np.array([pe.n_flippable(F, s.astype(float)) for s in S])
out["N2"] = dict(ice_states=len(S), charge_ordered=int(co.sum()), matchings=len(M2),
                 E_co=[float(E[co].min()), float(E[co].max())], E_nonco_min=float(E[~co].min()),
                 rank_first_nonco=int(np.argmax(~co[order])) + 1,
                 corr_E_flippable=float(np.corrcoef(E[co], fl[co])[0, 1]))
print("N=2:", out["N2"], flush=True)

# --- N = 3: all tilings
F = pe.flake(3)
M3 = pe.all_matchings(F)
E3 = pe.energy(F, M3)
f3 = np.array([pe.n_flippable(F, m.astype(float)) for m in M3])
g = M3[np.argmin(E3)].astype(float)
out["N3"] = dict(tilings=len(M3), E=[float(E3.min()), float(E3.max())],
                 corr_E_flippable=float(np.corrcoef(E3, f3)[0, 1]),
                 flippable_ground=int(f3[np.argmin(E3)]), flippable_max=int(f3.max()),
                 degeneracy=int((E3 < E3.min() + 1e-9).sum()),
                 eps_per_flippable=float(-np.polyfit(f3, E3, 1)[0]),
                 min_single_flip=float((-2 * g * (F["J"] @ g)).min()))
print("N=3:", out["N3"], flush=True)

# --- N = 4 exact, then annealing
F4 = pe.flake(4)
S4 = pe.all_matchings(F4)
E4 = pe.energy(F4, S4)
out["N4_exact"] = dict(tilings=len(S4), Emin=float(E4.min()), degeneracy=int((E4 < E4.min() + 1e-8).sum()))
print("N=4 exact:", out["N4_exact"], "%.0fs" % (time.time() - t0), flush=True)

states = {}
rows = []
for N, sw, nr in [(4, 1500, 5), (5, 2000, 6), (6, 2000, 6), (8, 2500, 6), (12, 3000, 4), (16, 3500, 4)]:
    F = F4 if N == 4 else pe.flake(N)
    s0 = pe.all_matchings(F, first_only=True)[0]
    runs = [pe.anneal_tilings(F, s0, rng, sweeps=sw) for _ in range(nr)]
    Es = np.array([r[0] for r in runs])
    Eb, s = runs[int(np.argmin(Es))]
    t = pe.tilt(F, s)
    nH = len(F["hexb"])
    ring = [float(t[F["hd"] == d].mean()) for d in range(N)]
    row = dict(N=N, hexagons=nH, E=float(Eb), runs_at_best=int((Es < Eb + 1e-6).sum()), runs=nr,
               flippable_frac=pe.n_flippable(F, s) / nH, tilt_gt_half=float((t > 0.5).mean()),
               rings_tilt_gt_0p1=int(sum(r > 0.1 for r in ring)), tilt_by_ring=ring)
    rows.append(row)
    states["N%d" % N] = s.astype(np.int8)
    print({k: v for k, v in row.items() if k != "tilt_by_ring"}, "%.0fs" % (time.time() - t0), flush=True)
out["ground_tilings"] = rows

(ROOT / "results").mkdir(exist_ok=True)
(ROOT / "data").mkdir(exist_ok=True)
json.dump(out, open(ROOT / "results" / "01_hexagon_tilings.json", "w"), indent=1)
np.savez_compressed(ROOT / "data" / "ground_tilings.npz", **states)
