"""Spin states drawn in Figs. 1, 2 and 6 (saved to data/example_states.npz).
Fig. 2: strip of 5 chains, period 6: unreconstructed (rho = 0) and exact lowest state at rho = 1/3.
Figs. 1 and 6: strip of 6 chains, period 12, point dipoles: lowest states found at 3, 4, 5 defects per edge."""
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from polar_edges import core as pe  # noqa: E402

sys.setrecursionlimit(100000)
rng = np.random.default_rng(3)
out = {}


def charges_for(S, n, sft):
    q = S["q"]
    stag = np.where(S["sub"] == 0, 1, -1)
    Qt = np.where(S["deg"] == 3, stag, 0).astype(float)
    for i in np.floor(np.arange(n) * q / n).astype(int) if n else []:
        Qt[S["top"][i]] *= -1
        Qt[S["bot"][(i + sft) % q]] *= -1
    return Qt


# Fig. 2
S = pe.spin_strip(5, 6)
J = pe.spin_strip_J(S, 0.0)
st0 = pe.enumerate_fixed(S, charges_for(S, 0, 0))            # all coverings without edge defects
E0 = 0.5 * ((st0.astype(float) @ J) * st0).sum(1)
out["f1_rho0"] = st0[int(np.argmin(E0))].copy()
sq = np.ones(S["nB"], np.int8)
sq[S["chains"][:, 0::2]] = -1                                 # all dimers parallel
print("Fig. 2(a): %d coverings without defects; lowest %.4f D, highest %.4f D, all-parallel covering %.4f D" % (
    len(st0), E0.min(), E0.max(), 0.5 * sq @ J @ sq))
best = None
for sft in range(3):
    st = pe.enumerate_fixed(S, charges_for(S, 2, sft))
    E = 0.5 * ((st.astype(float) @ J) * st).sum(1)
    i = int(np.argmin(E))
    if best is None or E[i] < best[0]:
        best = (float(E[i]), st[i].copy(), sft)
out["f1_third"] = best[1]
print("Fig. 2 states: 5 chains, period 6; exact minimum at rho = 1/3: E = %.4f D (shift %d)" % (best[0], best[2]))

# Figs. 1 and 6
S = pe.spin_strip(6, 12)
J = pe.spin_strip_J(S, 0.0)
eps = json.load(open(ROOT / "results" / "02_dumbbell_full_space.json"))["0.0"]["eps"]
ref = {r["ell"]: r for r in json.load(open(ROOT / "results" / "12_plateau_thresholds.json"))["rows"] if r["nz"] == 6}[0.0]
for n in (3, 4, 5):
    bestn = None
    for sft in (range(3) if n == 4 else range(12)):
        Qt = charges_for(S, n, sft)
        s = None
        for _ in range(3):
            s = pe.find_spin_config(S, Qt, rng)
            if s is not None:
                break
        if s is None:
            continue
        for _ in range(3):
            E, sb = pe.anneal_fixed_charges(S, J, s, rng, eps)
            if bestn is None or E < bestn[0]:
                bestn = (float(E), sb.copy(), sft)
    out["f5_n%d" % n] = bestn[1].astype(np.int8)
    print("Fig. 6 state, %d defects per edge: E = %.4f D (script 12: %.4f), shift %d" % (n, bestn[0], ref["E"][str(n)], bestn[2]))
p = ROOT / "data" / "example_states.npz"
old = dict(np.load(p)) if p.exists() else {}
old.update(out)                                               # keep states written by other scripts (14)
np.savez_compressed(p, **old)
