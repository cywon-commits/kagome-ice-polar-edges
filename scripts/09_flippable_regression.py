"""Stage 3: is the dipolar energy at fixed vertex charges set by the flippable-hexagon count?

For each strip and each edge-defect density all spin states with those charges are enumerated
(exact). Within one such manifold the charges, hence the monopole part of the energy, are the
same for every state, so the spread of E is the height-sector energy. We regress E on the
number of flippable hexagons N_f:  E = E0 - eps_eff * N_f, and compare eps_eff with the
selection energy eps of the hexagonal flakes (results/01, results/02)."""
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
EPS_FLAKE = {0.0: 0.1950, 0.5: 0.1102, 0.8: 0.0260}
Q = 6
t0 = time.time()
rows = []
for nz in (3, 4, 5, 6):
    S = pe.spin_strip(nz, Q)
    Js = {ell: pe.spin_strip_J(S, ell) for ell in ELLS}
    stag = np.where(S["sub"] == 0, 1, -1)
    Q0 = np.where(S["deg"] == 3, stag, 0).astype(float)
    nhex = len(S["hexb"])
    for n in range(1, Q):
        pos = np.floor(np.arange(n) * Q / n).astype(int)
        shifts = range(Q // n) if Q % n == 0 else range(Q)
        for sft in shifts:
            Qt = Q0.copy()
            for i in pos:
                Qt[S["top"][i]] *= -1
                Qt[S["bot"][(i + sft) % Q]] *= -1
            st = pe.enumerate_fixed(S, Qt)
            if len(st) < 10:
                continue
            nf = (np.abs((st[:, S["hexb"]] * pe.ALT).sum(2)) == 6).sum(1).astype(float)
            for ell in ELLS:
                E = np.empty(len(st))
                for a in range(0, len(st), 20000):
                    x = st[a:a + 20000].astype(float)
                    E[a:a + 20000] = 0.5 * ((x @ Js[ell]) * x).sum(1)
                slope, icpt = np.polyfit(nf, E, 1)
                r = np.corrcoef(nf, E)[0, 1]
                i = int(np.argmin(E))
                # envelope: lowest energy at each flippable count
                env = {int(k): float(E[nf == k].min()) for k in np.unique(nf)}
                ks = np.array(sorted(env))
                env_slope = float(np.polyfit(ks, [env[k] for k in ks], 1)[0]) if len(ks) > 1 else None
                rows.append(dict(nz=nz, n=n, shift=sft, ell=ell, states=len(st), nhex=nhex,
                                 eps_eff=float(-slope), r=float(r), eps_envelope=None if env_slope is None else -env_slope,
                                 E_min=float(E[i]), E_mean=float(E.mean()), E_std=float(E.std()),
                                 nf_at_min=float(nf[i]), nf_max=float(nf.max()), nf_mean=float(nf.mean()),
                                 min_has_max_nf=bool(nf[i] == nf.max()),
                                 gap_pred=float(-slope * (nf.max() - nf.mean())), gap=float(E.mean() - E[i])))
            print("nz=%d rho=%d/6 shift=%d states=%d  eps_eff(l=0)=%.4f r=%.3f envelope=%.4f  min at N_f=%d of max %d  %.0fs" % (
                nz, n, sft, len(st), rows[-3]["eps_eff"], rows[-3]["r"], rows[-3]["eps_envelope"] or 0,
                rows[-3]["nf_at_min"], rows[-3]["nf_max"], time.time() - t0), flush=True)
summary = {}
for ell in ELLS:
    sel = [r for r in rows if r["ell"] == ell and r["states"] >= 200]
    w = np.array([r["states"] for r in sel], float)
    e = np.array([r["eps_eff"] for r in sel])
    env = np.array([r["eps_envelope"] for r in sel])
    summary[str(ell)] = dict(eps_flake=EPS_FLAKE[ell], eps_eff_mean=float(e.mean()), eps_eff_min=float(e.min()), eps_eff_max=float(e.max()),
                             eps_envelope_mean=float(env.mean()), r_mean=float(np.mean([r["r"] for r in sel])),
                             frac_min_has_max_nf=float(np.mean([r["min_has_max_nf"] for r in sel])), manifolds=len(sel))
    print("ell=%.1f  eps(flake)=%.4f  eps_eff=%.4f [%.4f, %.4f]  envelope=%.4f  r=%.3f  min state has max N_f in %.0f%% of %d manifolds" % (
        ell, EPS_FLAKE[ell], e.mean(), e.min(), e.max(), env.mean(), summary[str(ell)]["r_mean"],
        100 * summary[str(ell)]["frac_min_has_max_nf"], len(sel)))
json.dump(dict(rows=rows, summary=summary), open(ROOT / "results" / "09_flippable_regression.json", "w"), indent=1)
