"""Checks of the stage-2 formulas (docs/stage2-analytic.md).

(A) Closed form for the energy of one edge sign flip on a zigzag strip, against the
    lattice sums of script 03.
(B) Where the density-1/3 state stops being the ground state, for three island lengths."""
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from polar_edges import core as pe  # noqa: E402

K_UNIT = pe.RNN ** 3
A = pe.S3                      # period along the zigzag edge
EULER = 0.5772156649015329
out = {}


def bessel_k0(x):
    t = np.linspace(0.0, 12.0, 24001)
    return float(np.trapezoid(np.exp(-x * np.cosh(t)), t))


def e1_formula(n):
    """n = number of (-,+) row pairs = zigzag chains - 1. Returns (total, log part, Bessel part)."""
    logs = -sum(math.log(1.5 * j - 0.5) for j in range(1, n + 1)) + sum(math.log(1.5 * j) for j in range(1, n))
    d_eff = 2 * A * math.exp(-EULER)          # the rest of the edge row acts as a row at this distance
    bess = 0.0
    for j in range(1, n + 1):                  # A rows (+1) at distance 1.5 j - 0.5, lateral offset 0 (j odd) or a/2
        for m in range(1, 12):
            bess += bessel_k0(2 * math.pi * m * (1.5 * j - 0.5) / A) * ((-1) ** (m * (j + 1)))
    for j in range(1, n):                      # B rows (-1) at distance 1.5 j, lateral offset a/2 (j odd) or 0
        for m in range(1, 12):
            bess -= bessel_k0(2 * math.pi * m * (1.5 * j) / A) * ((-1) ** (m * j))
    log_part = 2 * K_UNIT * (2 / A) * (logs + math.log(d_eff))
    bess_part = 2 * K_UNIT * (4 / A) * bess
    return log_part + bess_part, log_part, bess_part


r3 = json.load(open(ROOT / "results" / "03_strip_charge_model.json"))
rows = []
for r in r3["single_flip"]["zigzag"]:
    n = round((r["H"] + 0.5) / 1.5)
    tot, lp, bp = e1_formula(n)
    rows.append(dict(H=r["H"], n=n, lattice_sum=r["e_min"], formula=tot, log_part=lp, bessel_part=bp))
    print("H=%5.1f n=%2d  lattice sum %+.5f  formula %+.5f  (log part %+.5f, Bessel part %+.5f)" % (r["H"], n, r["e_min"], tot, lp, bp))
_, _, b_inf = e1_formula(60)
lnH0 = math.log(1.5) + 1.5 * math.log(math.gamma(2 / 3) * 2 * A * math.exp(-EULER) / 1.5) + b_inf
out["A"] = dict(rows=rows, lnH0_closed=lnH0, H0_closed=math.exp(lnH0), H0_fit=r3["log_fit"]["H0"])
print("closed form: ln H0 = %.4f, H0 = %.4f   (fit to the lattice sums: %.4f)" % (lnH0, math.exp(lnH0), r3["log_fit"]["H0"]))

# --- (B)
rng = np.random.default_rng(23)
Q_CELLS = 12
prev = json.load(open(ROOT / "results" / "02_dumbbell_full_space.json"))
t0 = time.time()
rowsB = []
for ell in (0.0, 0.5, 0.8):
    eps = prev["%.1f" % ell]["eps"]
    mf = prev["%.1f" % ell]["min_single_flip"]
    for nz in (3, 4, 5, 6):
        S = pe.spin_strip(nz, Q_CELLS)
        J = pe.spin_strip_J(S, ell)
        F = dict(S, J=J)
        stag = np.where(S["sub"] == 0, 1, -1)
        Q0 = np.where(S["deg"] == 3, stag, 0).astype(float)
        best = None
        for sft in range(3):
            Qt = Q0.copy()
            for i in (0, 3, 6, 9):
                Qt[S["top"][i]] *= -1
                Qt[S["bot"][(i + sft) % Q_CELLS]] *= -1
            s = pe.find_spin_config(S, Qt, rng, sweeps=1500)
            if s is None:
                continue
            for _ in range(2):
                E, sb = pe.anneal_fixed_charges(S, J, s, rng, eps)
                if best is None or E < best[0]:
                    best = (E, sb)
        runs = [pe.anneal_full(F, rng.choice([-1.0, 1.0], S["nB"]), rng, sweeps=2500, T0=5 * mf, T1=0.1 * eps) for _ in range(5)]
        runs.append(pe.anneal_full(F, best[1], rng, sweeps=1500, T0=mf, T1=0.1 * eps))
        Ef, sf = min(runs, key=lambda r: r[0])
        Qf = pe.charges(S, sf)
        z3 = S["deg"] == 3
        row = dict(ell=ell, nz=nz, H=S["H"], full_minus_third=float(Ef - best[0]),
                   charge_order=float(abs((Qf[z3] * stag[z3]).mean())), Mx=float(abs((sf * S["e"][:, 0]).sum()) / S["nB"]))
        rowsB.append(row)
        print(row, "%.0fs" % (time.time() - t0), flush=True)
out["B"] = rowsB
json.dump(out, open(ROOT / "results" / "07_stage2_checks.json", "w"), indent=1)
