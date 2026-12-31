"""Checks of the stage-1 symmetry statements (docs/stage1-symmetry.md).

(A) Zigzag strip at fixed edge-defect density rho: the fraction of flippable hexagons
    should be min(2 rho, 1 - rho) and the fraction of vertical dimers should be rho
    (the tilt runs from an edge of the slope triangle, through its centre at rho = 1/3,
    to a vertex at rho = 1).
(B) Bound charge per edge cell for a general edge normal G = h b1 + k b2:
    delta.G / 2 pi = (2k - h)/3 mod 1."""
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from polar_edges import core as pe  # noqa: E402

rng = np.random.default_rng(5)
Q_CELLS, NZ = 12, 4
S = pe.spin_strip(NZ, Q_CELLS)
J = pe.spin_strip_J(S, 0.0)
stag = np.where(S["sub"] == 0, 1, -1)
Q0 = np.where(S["deg"] == 3, stag, 0).astype(float)
vertical = np.arange(2 * NZ * Q_CELLS, S["nB"])       # vertical bonds follow the chain bonds
rows = []
for n in (0, 2, 3, 4, 5, 6, 8, 9):
    best = None
    pos = np.floor(np.arange(n) * Q_CELLS / n).astype(int) if n else np.array([], int)
    for sft in range(3 if n else 1):
        Qt = Q0.copy()
        for i in pos:
            Qt[S["top"][i]] *= -1
            Qt[S["bot"][(i + sft) % Q_CELLS]] *= -1
        if n == 0:
            s = np.ones(S["nB"])
            s[S["chains"][:, 0::2].ravel()] = -1.0
        else:
            s = pe.find_spin_config(S, Qt, rng, sweeps=1500)
        if s is None:
            continue
        for _ in range(2):
            E, sb = pe.anneal_fixed_charges(S, J, s, rng, 0.195, sweeps=800)
            if best is None or E < best[0]:
                best = (E, sb)
    if best is None:
        continue
    sb = best[1]
    rho = n / Q_CELLS
    row = dict(n=n, rho=rho, flippable_frac=pe.n_flippable(S, sb) / len(S["hexb"]), predicted=min(2 * rho, 1 - rho),
               vertical_dimer_frac=float((sb[vertical] < 0).mean()), My_per_cell=float((sb * S["e"][:, 1]).sum() / Q_CELLS),
               My_predicted=(NZ - 1) - 2 * rho * S["H"])
    rows.append(row)
    print(row, flush=True)

a1, a2 = pe.A1, pe.A2
delta = np.array([0.0, 1.0])
Bm = 2 * np.pi * np.linalg.inv(np.array([a1, a2])).T
edges = []
for h, k in ((0, 1), (1, 0), (1, 1), (2, 1), (1, 2), (3, 1), (3, 2), (4, 1), (5, 1), (5, 2)):
    G = h * Bm[0] + k * Bm[1]
    edges.append(dict(h=h, k=k, lattice_sum=float((delta @ G / (2 * np.pi)) % 1), formula=float(((2 * k - h) / 3) % 1)))
    print(edges[-1])
json.dump(dict(strip=rows, edges=edges), open(ROOT / "results" / "06_symmetry_checks.json", "w"), indent=1)
