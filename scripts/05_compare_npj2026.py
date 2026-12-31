"""Comparison with Moon et al., npj Comput. Mater. 12, 138 (2026), point dipoles.

(A) The density-1/3 state of a wide zigzag strip: winding numbers of the boundary
    hexagons and the moment of the outermost spins, to set against their Fig. 3b.
(B) Narrow zigzag strips: lowest energy at fixed edge-defect number and in the full
    spin space, to see where the reconstructed state stops being the ground state
    (their quasi-ferromagnetic strips are three zigzag chains wide)."""
import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from polar_edges import core as pe  # noqa: E402

rng = np.random.default_rng(11)
Q_CELLS = 12
t0 = time.time()


def unreconstructed(S):
    """Charge-ordered state without defects: every dimer on the first bond of each chain cell."""
    s = np.ones(S["nB"])
    s[S["chains"][:, 0::2].ravel()] = -1.0
    return s


def best_fixed(S, J, n, eps=0.195, reps=3):
    stag = np.where(S["sub"] == 0, 1, -1)
    Q0 = np.where(S["deg"] == 3, stag, 0).astype(float)
    best = None
    pos = np.floor(np.arange(n) * Q_CELLS / n).astype(int) if n else np.array([], int)
    for sft in range(4 if n else 1):
        Qt = Q0.copy()
        for i in pos:
            Qt[S["top"][i]] *= -1
            Qt[S["bot"][(i + sft) % Q_CELLS]] *= -1
        s = unreconstructed(S) if n == 0 else pe.find_spin_config(S, Qt, rng)
        if s is None:
            continue
        assert np.abs(pe.charges(S, s) - Qt).max() == 0
        for _ in range(reps):
            E, sb = pe.anneal_fixed_charges(S, J, s, rng, eps)
            if best is None or E < best[0]:
                best = (E, sb)
    return best


out = {}
# --- (A)
S = pe.spin_strip(8, Q_CELLS)
J = pe.spin_strip_J(S, 0.0)
E, s = best_fixed(S, J, 4)
w = (s[S["hexb"]] * pe.ALT).sum(1) / 6
ct, cb = S["chains"][0], S["chains"][-1]
length_npj = Q_CELLS            # boundary length in the npj units (hexagon side 1/sqrt3)
mt = (s[ct, None] * S["e"][ct]).sum(0) / length_npj
mb = (s[cb, None] * S["e"][cb]).sum(0) / length_npj
Qs = pe.charges(S, s)
out["A"] = dict(flippable_frac=pe.n_flippable(S, s) / len(S["hexb"]), winding_top=w[:Q_CELLS].tolist(),
                winding_second=w[Q_CELLS:2 * Q_CELLS].tolist(), winding_bottom=w[-Q_CELLS:].tolist(),
                outer_moment_top=mt.tolist(), outer_moment_bottom=mb.tolist(),
                tips_zero=bool((Qs[S["deg"] == 2] == 0).all()), wrong_sign_per_edge=int((Qs[S["top"]] == 1).sum()))
print("A:", out["A"], flush=True)

# --- (B)
rows = []
for nz in (2, 3, 4, 5, 6, 8):
    S = pe.spin_strip(nz, Q_CELLS)
    J = pe.spin_strip_J(S, 0.0)
    F = dict(S, J=J)
    Es = {}
    for n in (0, 2, 3, 4, 5, 6):
        r = best_fixed(S, J, n)
        if r is not None:
            Es[n] = r
    runs = [pe.anneal_full(F, rng.choice([-1.0, 1.0], S["nB"]), rng, sweeps=2500, T0=3.0, T1=0.02) for _ in range(4)]
    runs += [pe.anneal_full(F, Es[n][1], rng, sweeps=1500, T0=0.6, T1=0.02) for n in (0, 4) if n in Es]
    Ef, sf = min(runs, key=lambda r: r[0])
    Qf = pe.charges(S, sf)
    stag = np.where(S["sub"] == 0, 1, -1)
    z3 = S["deg"] == 3
    order = abs((Qf[z3] * stag[z3]).mean())          # 1 = perfect charge order, 0 = none
    M = (sf[:, None] * S["e"]).sum(0) / S["nB"]
    row = dict(nz=nz, H=S["H"], E_fixed={str(n): float(Es[n][0]) for n in Es}, E_full=float(Ef),
               full_minus_third=float(Ef - Es[4][0]), charge_order=float(order),
               tips_nonzero=int(((~z3) & (Qf != 0)).sum()), q3=int((np.abs(Qf) == 3).sum()),
               Mx=float(abs(M[0])), My=float(abs(M[1])))
    rows.append(row)
    print("nz=%d H=%.1f | E(n)-E(4): %s | full-E(4) %+.3f | charge order %.2f | |Mx| %.3f |My| %.3f | %.0fs" % (
        nz, S["H"], " ".join("%d:%+.3f" % (n, Es[n][0] - Es[4][0]) for n in sorted(Es)), row["full_minus_third"],
        order, row["Mx"], row["My"], time.time() - t0), flush=True)
out["B"] = rows
json.dump(out, open(ROOT / "results" / "05_compare_npj2026.json", "w"), indent=1)
