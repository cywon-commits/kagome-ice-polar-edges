"""Open hexagonal samples: lowest tiling vs lowest state in the full spin space, as a
function of island length (dumbbell model). Then locate the defects and compare with
the Coulomb energy of vertex charges alone."""
import json
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from polar_edges import core as pe  # noqa: E402

rng = np.random.default_rng(20261231)
ELLS = [0.0, 0.5, 0.7, 0.8, 0.9]
NS = [4, 5, 6, 7, 8, 10]
t0 = time.time()

F3 = pe.flake(3)
M3 = pe.all_matchings(F3)
f3 = np.array([pe.n_flippable(F3, m.astype(float)) for m in M3])
print("check: dumbbell at ell=0.02 vs point dipole, max abs diff %.2e" % np.abs(pe.dumbbell_J(F3, 0.02) - F3["J"]).max())

Fs = {N: pe.flake(N) for N in NS}
seed_t, seed_f, out = {}, {}, {}
for ell in ELLS:
    F3l = pe.with_J(F3, pe.dumbbell_J(F3, ell))
    E3 = pe.energy(F3l, M3)
    eps = float(-np.polyfit(f3, E3, 1)[0])
    g = M3[np.argmin(E3)].astype(float)
    mf = float((-2 * g * (F3l["J"] @ g)).min())
    print("\nell=%.2f: selection energy per flippable hexagon %.4f D | min single-flip cost %.3f D" % (ell, eps, mf), flush=True)
    rows = []
    for N in NS:
        F = pe.with_J(Fs[N], pe.dumbbell_J(Fs[N], ell))
        starts = [pe.all_matchings(F, first_only=True)[0].astype(float)] + ([seed_t[N]] if N in seed_t else [])
        tr = [pe.anneal_tilings(F, s, rng, sweeps=1500, T0=4 * eps, T1=0.1 * eps)
              for s in starts for _ in range(2 if len(starts) == 1 else 1)]
        Et, st = min(tr, key=lambda r: r[0])
        seed_t[N] = st
        fr = [pe.anneal_full(F, rng.choice([-1.0, 1.0], F["nB"]), rng, sweeps=2000, T0=5 * mf, T1=0.1 * eps)
              for _ in range(4 if N not in seed_f else 2)]
        if N in seed_f:
            fr += [pe.anneal_full(F, seed_f[N], rng, sweeps=1500, T0=mf, T1=0.1 * eps) for _ in range(2)]
        fr += [pe.anneal_full(F, st, rng, sweeps=1500, T0=mf, T1=0.1 * eps)]
        Ef, sf = min(fr, key=lambda r: r[0])
        seed_f[N] = sf
        b3, b2, _ = pe.defects(F, sf)
        nH = len(F["hexb"])
        row = dict(N=N, E_tiling=float(Et), E_full=float(Ef), diff=float(Ef - Et), defects=int(b3.sum()),
                   tip_violations=int(b2.sum()), flippable_frac_tiling=pe.n_flippable(F, st) / nH,
                   flippable_frac_full=pe.n_flippable(F, sf) / nH)
        rows.append(row)
        print("  ", row, "%.0fs" % (time.time() - t0), flush=True)
    out["%.1f" % ell] = dict(eps=eps, min_single_flip=mf, rows=rows)

# --- where are the defects, and is the gain electrostatic?  (states at the longest islands)
edge = []
for N in NS[1:]:
    F = Fs[N]
    th, sec, off, dist = pe.vertex_info(F)
    b3, b2, Qf = pe.defects(F, seed_f[N])
    stag = np.where(F["sub"] == 0, 1, -1)
    Q0 = np.where(F["deg"] == 3, stag, 0).astype(float)
    if (Qf[F["deg"] == 3] * stag[F["deg"] == 3]).sum() < 0:
        Qf = -Qf
    d = np.where(b3)[0]
    # evenly spaced flips, n per edge
    er = (F["deg"] == 3) & (dist == 1)
    rows_e = []
    for s in range(6):
        idx = np.where(er & (sec == s))[0]
        mid = np.radians(60 * s + 30)
        rows_e.append(idx[np.argsort(F["V"][idx] @ np.array([-np.sin(mid), np.cos(mid)]))])
    m = len(rows_e[0])
    E0 = pe.coulomb_vertex(F, Q0)
    even = {}
    for n in range(1, m // 2 + 2):
        Q = Q0.copy()
        p = np.floor((np.arange(n) + 0.5) * m / n).astype(int)
        for r in rows_e:
            Q[r[p]] *= -1
        even[str(n)] = float(pe.coulomb_vertex(F, Q) - E0)
    row = dict(N=N, defects=len(d), depth_from_tip={str(int(k)): int(v) for k, v in Counter(dist[d]).items()},
               angle_from_midedge=[float(x) for x in np.sort(off[d])],
               sector_charge_full=[float(Qf[sec == s].sum()) for s in range(6)],
               sector_charge_tiling=[float(Q0[sec == s].sum()) for s in range(6)],
               coulomb_diff_annealed=float(pe.coulomb_vertex(F, Qf) - E0), sites_per_edge=m,
               coulomb_diff_even_spacing=even)
    edge.append(row)
    print(row, flush=True)
out["edge_analysis_ell0.9"] = edge

# --- identity: total moment = -(dipole moment of vertex charges)
ident = []
for N in (6, 8, 10):
    F = Fs[N]
    for name, s in (("tiling", seed_t[N]), ("full", seed_f[N])):
        Mv = (s[:, None] * F["e"]).sum(0)
        Dv = -(pe.charges(F, s)[:, None] * F["V"]).sum(0)
        ident.append(dict(N=N, state=name, M=Mv.tolist(), minus_sum_Qr=Dv.tolist()))
out["identity_check"] = ident
print("identity max abs difference: %.2e" % max(np.abs(np.array(x["M"]) - np.array(x["minus_sum_Qr"])).max() for x in ident))

(ROOT / "results").mkdir(exist_ok=True)
(ROOT / "data").mkdir(exist_ok=True)
json.dump(out, open(ROOT / "results" / "02_dumbbell_full_space.json", "w"), indent=1)
np.savez_compressed(ROOT / "data" / "states_ell0.9.npz",
                    **{"tiling_N%d" % N: seed_t[N].astype(np.int8) for N in NS},
                    **{"full_N%d" % N: seed_f[N].astype(np.int8) for N in NS})
