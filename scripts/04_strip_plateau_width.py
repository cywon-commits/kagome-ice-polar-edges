"""Zigzag strip, dumbbell spin model: energy at 3, 4, 5 edge defects per 12 edge sites.
The second difference divided by 2H is the width of the zero-magnetization plateau."""
import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from polar_edges import core as pe  # noqa: E402

rng = np.random.default_rng(7)
Q_CELLS = 12
REPEATS = 3
prev = json.load(open(ROOT / "results" / "02_dumbbell_full_space.json"))
EPS = {ell: prev["%.1f" % ell]["eps"] for ell in (0.0, 0.5, 0.8)}
print("selection energies:", EPS)
t0 = time.time()
rows = []
for nz in (4, 6, 8, 12, 16):
    S = pe.spin_strip(nz, Q_CELLS)
    stag = np.where(S["sub"] == 0, 1, -1)
    Q0 = np.where(S["deg"] == 3, stag, 0).astype(float)
    cfgs = {}
    for n in (3, 4, 5):
        pos = np.floor(np.arange(n) * Q_CELLS / n).astype(int)
        for sft in (range(3) if n == 4 else range(4)):
            Qt = Q0.copy()
            for i in pos:
                Qt[S["top"][i]] *= -1
                Qt[S["bot"][(i + sft) % Q_CELLS]] *= -1
            s = pe.find_spin_config(S, Qt, rng)
            if s is not None:
                cfgs[(n, sft)] = s
    print("nz=%d H=%.1f: spin realizations for %d of 11 charge patterns" % (nz, S["H"], len(cfgs)), flush=True)
    for ell in (0.0, 0.5, 0.8):
        J = pe.spin_strip_J(S, ell)
        Emin, info = {}, {}
        for (n, sft), s in cfgs.items():
            for _ in range(REPEATS):      # a single annealing run can miss the minimum
                E, sb = pe.anneal_fixed_charges(S, J, s, rng, EPS[ell])
                if n not in Emin or E < Emin[n]:
                    Emin[n] = E
                    info[n] = (pe.n_flippable(S, sb) / len(S["hexb"]), float((sb * S["e"][:, 1]).sum()))
        if len(Emin) == 3:
            D2 = Emin[3] + Emin[5] - 2 * Emin[4]
            row = dict(nz=nz, H=S["H"], ell=ell, E=[float(Emin[n]) for n in (3, 4, 5)], D2=float(D2),
                       width=float(D2 / (2 * S["H"])), flippable_frac=[info[n][0] for n in (3, 4, 5)],
                       My=[info[n][1] for n in (3, 4, 5)])
            rows.append(row)
            print("  ", row, "%.0fs" % (time.time() - t0), flush=True)
json.dump(dict(q=Q_CELLS, eps=EPS, rows=rows), open(ROOT / "results" / "04_strip_plateau_width.json", "w"), indent=1)
