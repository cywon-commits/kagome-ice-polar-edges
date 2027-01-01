"""Armchair strips in the spin model: is the defect-free dimer covering the ground state?
(Fig. 2(b) and Sec. III.)  For armchair strips periodic along the edge all spin states with
ordered charges (+-1 on three-coordinated vertices, 0 on the two-coordinated edge vertices) are
enumerated, and the lowest is compared with unconstrained single-spin-flip annealing."""
import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from polar_edges import core as pe  # noqa: E402

sys.setrecursionlimit(100000)
rng = np.random.default_rng(5)
ELLS = (0.0, 0.5, 0.8)
t0 = time.time()


def anneal_free(J, s0, sweeps=3000, T0=1.5, T1=0.02):
    s = s0.astype(float).copy()
    f = J @ s
    E = 0.5 * s @ f
    best = (E, s.copy())
    n = len(s)
    for T in T0 * (T1 / T0) ** (np.arange(sweeps) / (sweeps - 1)):
        for i, u in zip(rng.integers(0, n, n), rng.random(n)):
            dE = -2 * s[i] * f[i]
            if dE <= 0 or u < np.exp(-dE / T):
                s[i] = -s[i]
                f += 2 * s[i] * J[:, i]
                E += dE
        if E < best[0] - 1e-9:
            best = (E, s.copy())
    return best


out = {"rows": []}
keep = None
for nrows, q in ((8, 2), (12, 2), (12, 4)):
    S = pe.armchair_strip(nrows, q)
    stag = np.where(S["sub"] == 0, 1, -1)
    Qt = np.where(S["deg"] == 3, stag, 0).astype(float)
    st = pe.enumerate_fixed(S, Qt)
    for ell in ELLS:
        J = pe.spin_strip_J(S, ell)
        E = np.empty(len(st))
        for a in range(0, len(st), 20000):
            x = st[a:a + 20000].astype(float)
            E[a:a + 20000] = 0.5 * ((x @ J) * x).sum(1)
        i = int(np.argmin(E))
        ndeg = int((np.abs(E - E[i]) < 1e-8).sum())
        free = []
        for r in range(8):
            start = st[i] if r < 2 else rng.choice([-1.0, 1.0], S["nB"])
            Ef, sf = anneal_free(J, start)
            tot = np.zeros(S["nV"])
            np.add.at(tot, S["BA"][:, 0], sf)
            np.add.at(tot, S["BA"][:, 1], sf)
            free.append((float(Ef), int((np.abs(stag * tot - Qt) > 0.5).sum())))
        fb = min(free)
        row = dict(nrows=nrows, q=q, H=S["H"], ell=ell, coverings=len(st), E_covering=float(E[i]), degeneracy=ndeg,
                   E_free=fb[0], free_minus_covering=fb[0] - float(E[i]), wrong_vertices_in_free_best=fb[1],
                   free_runs=[f[0] for f in free])
        out["rows"].append(row)
        print("rows=%d period=%d H=%.2f ell=%.1f: %d coverings, lowest %.4f D (degeneracy %d); unconstrained best %.4f D, difference %+.4f, vertices off charge order %d  %.0fs" % (
            nrows, 3 * q, S["H"], ell, len(st), E[i], ndeg, fb[0], fb[0] - E[i], fb[1], time.time() - t0), flush=True)
        if (nrows, q, ell) == (8, 2, 0.0):
            keep = st[i].copy()
json.dump(out, open(ROOT / "results" / "14_armchair_strip.json", "w"), indent=1)
p = ROOT / "data" / "example_states.npz"
d = dict(np.load(p))
d["armchair_8_2"] = keep.astype(np.int8)
np.savez_compressed(p, **d)
