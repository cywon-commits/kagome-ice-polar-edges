"""Stage 4: the two plateau thresholds separately, in wide zigzag strips (docs/stage4-thresholds.md).

Dumbbell spin strip, period 12. Edge defects per edge: 3, 4, 5 (density 1/4, 1/3, 5/12).
For every relative shift of the two edges the spin energy is minimised at fixed charges
(hexagon flips + chain loops, annealing, REPEATS runs).  D_plus = E(3) - E(4) sets the upper
threshold and D_minus = E(5) - E(4) the lower one.  Their growth per zigzag chain is the
height-sector slope on each side of the cusp:
    flippable-hexagon form:  2 eps and 1 eps        meta-pair form:  3 w and 3 w (+ para term)"""
import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from polar_edges import core as pe  # noqa: E402

rng = np.random.default_rng(11)
Q = 12
REPEATS = 3
ELLS = (0.0, 0.5, 0.8)
NZS = tuple(int(x) for x in sys.argv[1].split(",")) if len(sys.argv) > 1 else (4, 6, 8, 12, 16, 24, 32)
prev = json.load(open(ROOT / "results" / "02_dumbbell_full_space.json"))
EPS = {ell: prev["%.1f" % ell]["eps"] for ell in ELLS}
t0 = time.time()
outp = ROOT / "results" / "12_plateau_thresholds.json"
rows = json.load(open(outp))["rows"] if outp.exists() else []
done = {(r["nz"], r["ell"]) for r in rows}


def counts(S, s):
    d = (s[S["hexb"]] == -1)
    k = d.sum(1)
    alt = d[:, 0::2].all(1) | d[:, 1::2].all(1)
    para = (d[:, 0] & d[:, 3]) | (d[:, 1] & d[:, 4]) | (d[:, 2] & d[:, 5])
    meta = np.zeros(len(k), bool)
    for a in range(6):
        meta |= d[:, a] & d[:, (a + 2) % 6]
    h3 = int(((k == 3) & alt).sum())
    return dict(h3=h3, h2m=int(((k == 2) & meta).sum()), h2p=int(((k == 2) & para).sum()), nhex=len(k))


for nz in NZS:
    if all((nz, ell) in done for ell in ELLS):
        continue
    S = pe.spin_strip(nz, Q)
    stag = np.where(S["sub"] == 0, 1, -1)
    Q0 = np.where(S["deg"] == 3, stag, 0).astype(float)
    cfgs = {}
    for n in (3, 4, 5):
        pos = np.floor(np.arange(n) * Q / n).astype(int)
        for sft in (range(3) if n == 4 else range(Q)):
            Qt = Q0.copy()
            for i in pos:
                Qt[S["top"][i]] *= -1
                Qt[S["bot"][(i + sft) % Q]] *= -1
            for _ in range(3):
                s = pe.find_spin_config(S, Qt, rng)
                if s is not None:
                    cfgs[(n, sft)] = s
                    break
    print("nz=%d H=%.1f: spin realizations for %d of 27 charge patterns  %.0fs" % (nz, S["H"], len(cfgs), time.time() - t0), flush=True)
    for ell in ELLS:
        J = pe.spin_strip_J(S, ell)
        best = {}
        for (n, sft), s in cfgs.items():
            for _ in range(REPEATS):
                E, sb = pe.anneal_fixed_charges(S, J, s, rng, EPS[ell])
                if n not in best or E < best[n][0]:
                    best[n] = (float(E), sft, sb.copy())
        if len(best) == 3:
            row = dict(nz=nz, H=S["H"], ell=ell, E={str(n): best[n][0] for n in (3, 4, 5)},
                       shift={str(n): int(best[n][1]) for n in (3, 4, 5)},
                       counts={str(n): counts(S, best[n][2]) for n in (3, 4, 5)},
                       D_plus=best[3][0] - best[4][0], D_minus=best[5][0] - best[4][0], patterns=len(cfgs))
            rows.append(row)
            print("   ell=%.1f D+=%.4f D-=%.4f shifts=%s counts3=%s counts4=%s counts5=%s %.0fs" % (
                ell, row["D_plus"], row["D_minus"], row["shift"], row["counts"]["3"], row["counts"]["4"], row["counts"]["5"],
                time.time() - t0), flush=True)
            json.dump(dict(q=Q, eps=EPS, rows=rows), open(outp, "w"), indent=1)
