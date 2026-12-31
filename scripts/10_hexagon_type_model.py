"""Stage 2/3: which local variables carry the height-sector energy? (docs/stage2b-pair-model.md)

At fixed vertex charges E = const + sum over dimer pairs of 4 J_ij. Exact local identities
(n_meta + n_trans = 4 per dimer; h3 = 2 h0 + h1 for hexagon occupancies) leave three independent
hexagon counts: h3 (three dimers, flippable), h2m (two dimers in meta position), h2p (two dimers
on opposite bonds). We fit  E = E0 - e3 h3 - em h2m - ep h2p  in every fixed-charge manifold and
ask whether the coefficients are the same at all defect densities."""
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
Q = 6
t0 = time.time()

# bulk pair couplings of the three shortest dimer pairs, from a large flake
F = pe.flake(8)
hexb = np.array(F["hexb"]); c = np.array(F["cents"]); mid = int(np.argmin((c ** 2).sum(1)))
hb = hexb[mid]
pairs = {}
for ell in ELLS:
    J = F["J"] if ell == 0.0 else pe.dumbbell_J(F, ell)
    BA = np.array(F["BA"])
    jm = float(J[hb[0], hb[2]]); jp = float(J[hb[0], hb[3]])
    # trans partner of hb[0]: shares a vertex with a neighbour of hb[0], not in a common hexagon, parallel
    inhex = {}
    for h, bs in enumerate(hexb):
        for b in bs:
            inhex.setdefault(int(b), set()).add(h)
    b0 = int(hb[0]); nb1 = [b for b in range(len(BA)) if b != b0 and set(BA[b]) & set(BA[b0])]
    cand = [b for b in range(len(BA)) if b != b0 and not (set(BA[b]) & set(BA[b0]))
            and any(set(BA[b]) & set(BA[x]) for x in nb1) and not (inhex.get(b, set()) & inhex[b0])]
    jt = float(J[b0, cand[0]])
    pairs[str(ell)] = dict(J_meta=jm, J_para=jp, J_trans=jt, n_trans=len(cand), three_shell_eps=-12 * (jm - jt))
    print("ell=%.1f  J_meta=%.5f J_para=%.5f J_trans=%.5f (trans partners %d)  -12(J_m-J_t)=%.4f" % (ell, jm, jp, jt, len(cand), -12 * (jm - jt)), flush=True)

rows = []
for nz in (5, 6):
    S = pe.spin_strip(nz, Q)
    Js = {ell: pe.spin_strip_J(S, ell) for ell in ELLS}
    stag = np.where(S["sub"] == 0, 1, -1)
    Q0 = np.where(S["deg"] == 3, stag, 0).astype(float)
    hx = np.array(S["hexb"])
    for n in range(1, Q):
        pos = np.floor(np.arange(n) * Q / n).astype(int)
        Qt = Q0.copy()
        for i in pos:
            Qt[S["top"][i]] *= -1
            Qt[S["bot"][i]] *= -1
        st = pe.enumerate_fixed(S, Qt)
        d = (st[:, hx] == -1)                                   # states x hexagons x 6
        k = d.sum(2)
        alt = d[:, :, 0::2].all(2) | d[:, :, 1::2].all(2)
        h3 = ((k == 3) & alt).sum(1).astype(float)
        para = (d[:, :, 0] & d[:, :, 3]) | (d[:, :, 1] & d[:, :, 4]) | (d[:, :, 2] & d[:, :, 5])
        meta = np.zeros(k.shape, bool)
        for a in range(6):
            meta |= d[:, :, a] & d[:, :, (a + 2) % 6]
        h2p = ((k == 2) & para).sum(1).astype(float)
        h2m = ((k == 2) & meta).sum(1).astype(float)          # excludes adjacent pairs, which occur only at edge defects
        n2 = 3 * h3 + h2m
        rho = n / Q
        bound = (1 + 3 * rho if rho <= 1 / 3 else 3 * (1 - rho)) * len(hx)
        h0 = (k == 0).sum(1); h1 = (k == 1).sum(1)
        ident = int(np.abs(h3 - 2 * h0 - h1).max())            # bulk identity; edges may shift it by a constant
        for ell in ELLS:
            E = np.empty(len(st))
            for a in range(0, len(st), 20000):
                x = st[a:a + 20000].astype(float)
                E[a:a + 20000] = 0.5 * ((x @ Js[ell]) * x).sum(1)
            A1 = np.c_[np.ones(len(st)), h3]
            A3 = np.c_[np.ones(len(st)), h3, h2m, h2p]
            c1, *_ = np.linalg.lstsq(A1, E, rcond=None)
            c3, *_ = np.linalg.lstsq(A3, E, rcond=None)
            A2 = np.c_[np.ones(len(st)), n2, h2p]
            c2, *_ = np.linalg.lstsq(A2, E, rcond=None)
            r2 = 1 - ((E - A2 @ c2) ** 2).sum() / ((E - E.mean()) ** 2).sum()
            r1 = 1 - ((E - A1 @ c1) ** 2).sum() / ((E - E.mean()) ** 2).sum()
            r3 = 1 - ((E - A3 @ c3) ** 2).sum() / ((E - E.mean()) ** 2).sum()
            i = int(np.argmin(E))
            rows.append(dict(nz=nz, n=n, ell=ell, states=len(st), e3_only=float(-c1[1]), R2_one=float(r1),
                             w_pair=float(-c2[1]), p_para=float(c2[2]), R2_pair=float(r2), n2_min=float(n2[int(np.argmin(E))]), n2_max=float(n2.max()), n2_bound=float(bound),
                             e3=float(-c3[1]), em=float(-c3[2]), ep=float(-c3[3]), R2_three=float(r3),
                             h3_min=float(h3[i]), h2m_min=float(h2m[i]), h2p_min=float(h2p[i]),
                             h3_mean=float(h3.mean()), h2m_mean=float(h2m.mean()), h2p_mean=float(h2p.mean()),
                             identity_spread=int((h3 - 2 * h0 - h1).max() - (h3 - 2 * h0 - h1).min())))
        r = rows[-3]
        print("   pair model: w=%.4f p=%.4f R2=%.3f | N2 at min %d, max %d, bound %.0f" % (r["w_pair"], r["p_para"], r["R2_pair"], r["n2_min"], r["n2_max"], r["n2_bound"]))
        print("nz=%d rho=%d/6 states=%d | one variable: e3=%.4f R2=%.3f | three: e3=%.4f em=%.4f ep=%.4f R2=%.3f | min state h3=%d h2m=%d h2p=%d | h3-2h0-h1 spread %d  %.0fs" % (
            nz, n, len(st), r["e3_only"], r["R2_one"], r["e3"], r["em"], r["ep"], r["R2_three"],
            r["h3_min"], r["h2m_min"], r["h2p_min"], r["identity_spread"], time.time() - t0), flush=True)
json.dump(dict(pairs=pairs, rows=rows), open(ROOT / "results" / "10_hexagon_type_model.json", "w"), indent=1)
for ell in ELLS:
    s = [r for r in rows if r["ell"] == ell and r["nz"] == 6]
    print("ell=%.1f nz=6 by rho: e3 %s | em %s | ep %s | R2 %s" % (ell, [round(r["e3"], 4) for r in s], [round(r["em"], 4) for r in s],
                                                                  [round(r["ep"], 4) for r in s], [round(r["R2_three"], 3) for r in s]))
