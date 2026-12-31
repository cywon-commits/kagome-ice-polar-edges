"""Stage 3: exact enumeration on narrow zigzag strips (docs/stage3-exact.md).

For a strip with fixed vertex charges (edge-defect density rho on both edges) every spin
state is enumerated and the dumbbell energy minimised exactly. No annealing.

Outputs
  * E_min(rho, chains, ell) for period 6, and a period-12 cross-check of script 04
  * bulk energy per hexagon e_b(rho) from differences between widths
  * the second difference at rho = 1/3"""
import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from polar_edges import core as pe  # noqa: E402

sys.setrecursionlimit(100000)
ELLS = (0.0, 0.5, 0.8)
t0 = time.time()


enumerate_fixed = pe.enumerate_fixed


def exact_min(nz, q, n, Js=None):
    """Exact minimum over spin states and over the relative shift of the two edges
    (defects evenly spaced on each edge). Returns {ell: (E, flippable fraction, n_states)}."""
    S = pe.spin_strip(nz, q)
    if Js is None:
        Js = {ell: pe.spin_strip_J(S, ell) for ell in ELLS}
    stag = np.where(S["sub"] == 0, 1, -1)
    Q0 = np.where(S["deg"] == 3, stag, 0).astype(float)
    pos = np.floor(np.arange(n) * q / n).astype(int) if n else np.array([], int)
    shifts = range(q // n) if n else range(1)
    if n and q % n:
        shifts = range(q)
    best = {ell: None for ell in ELLS}
    total = 0
    for sft in shifts:
        Qt = Q0.copy()
        for i in pos:
            Qt[S["top"][i]] *= -1
            Qt[S["bot"][(i + sft) % q]] *= -1
        states = enumerate_fixed(S, Qt)
        total += len(states)
        if len(states) == 0:
            continue
        fl = (np.abs((states[:, S["hexb"]] * pe.ALT).sum(2)) == 6).sum(1) / len(S["hexb"])
        for ell in ELLS:
            E = np.empty(len(states))
            for a in range(0, len(states), 20000):
                x = states[a:a + 20000].astype(float)
                E[a:a + 20000] = 0.5 * ((x @ Js[ell]) * x).sum(1)
            i = int(np.argmin(E))
            if best[ell] is None or E[i] < best[ell][0]:
                best[ell] = (float(E[i]), float(fl[i]), float(np.corrcoef(E, fl)[0, 1]) if len(states) > 2 and fl.std() > 0 else None)
    return best, total, Js


out = {"period6": [], "period12": []}
Q6 = 6
for nz in (2, 3, 4, 5, 6):
    Js = None
    for n in range(0, 7):
        best, total, Js = exact_min(nz, Q6, n, Js)
        row = dict(nz=nz, n=n, rho=n / Q6, states=total,
                   E={str(ell): best[ell][0] for ell in ELLS}, flippable={str(ell): best[ell][1] for ell in ELLS},
                   corr_E_flippable={str(ell): best[ell][2] for ell in ELLS})
        out["period6"].append(row)
        print("q=6 nz=%d rho=%d/6 states=%d E=%s flippable=%.3f %.0fs" % (
            nz, n, total, [round(best[e][0], 4) for e in ELLS], best[0.0][1], time.time() - t0), flush=True)
    json.dump(out, open(ROOT / "results" / "08_exact_strips.json", "w"), indent=1)
Js = None
for n in (2, 3, 4):                           # wider strip, only around rho = 1/3
    best, total, Js = exact_min(7, Q6, n, Js)
    out["period6"].append(dict(nz=7, n=n, rho=n / Q6, states=total, E={str(ell): best[ell][0] for ell in ELLS},
                               flippable={str(ell): best[ell][1] for ell in ELLS},
                               corr_E_flippable={str(ell): best[ell][2] for ell in ELLS}))
    print("q=6 nz=7 rho=%d/6 states=%d E=%s %.0fs" % (n, total, [round(best[e][0], 4) for e in ELLS], time.time() - t0), flush=True)
json.dump(out, open(ROOT / "results" / "08_exact_strips.json", "w"), indent=1)

# period 12, four chains: exact values for the three densities of script 04
Js = None
for n in (3, 4, 5):
    best, total, Js = exact_min(4, 12, n, Js)
    out["period12"].append(dict(nz=4, n=n, states=total, E={str(ell): best[ell][0] for ell in ELLS},
                                flippable={str(ell): best[ell][1] for ell in ELLS}))
    print("q=12 nz=4 n=%d states=%d E=%s %.0fs" % (n, total, [round(best[e][0], 4) for e in ELLS], time.time() - t0), flush=True)
json.dump(out, open(ROOT / "results" / "08_exact_strips.json", "w"), indent=1)
