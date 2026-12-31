"""Energy per hexagon of periodic bulk tilings by direct lattice sums (docs/stage2c-w-formula.md).

In the bulk every dimer covering has the same vertex charges, so the pair model
E/hexagon = e0 - w n2 + p hp  (n2 = meta pairs, hp = para hexagons, both per hexagon) can be
tested, and w and p obtained, from energy differences between simple periodic tilings.

Lattice: A(R) at R = n1 a1 + n2 a2, a1 = (sqrt3, 0), a2 = (sqrt3/2, 3/2); the three bonds of A(R)
go to B at R + (0,1) [0], R + (-sqrt3/2,-1/2) [1], R + (sqrt3/2,-1/2) [2]. A tiling is a periodic
map alpha(n1, n2) in {0,1,2}: the bond of A(R) that carries the dimer."""
import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
S3 = np.sqrt(3.0)
A1, A2 = np.array([S3, 0.0]), np.array([S3 / 2, 1.5])
DEL = np.array([[0.0, 1.0], [-S3 / 2, -0.5], [S3 / 2, -0.5]])
RNN3 = (S3 / 2) ** 3
SHIFT = [(0, 0), (0, -1), (1, -1)]            # cell of the B end of bond alpha, relative to its A


def check_and_count(alpha):
    """alpha[n1, n2] periodic. Returns (valid, n2 per hexagon, para hexagons per hexagon, flippable per hexagon)."""
    L1, L2 = alpha.shape
    cover = np.zeros((L1, L2), int)
    for n1 in range(L1):
        for n2 in range(L2):
            s = SHIFT[alpha[n1, n2]]
            cover[(n1 + s[0]) % L1, (n2 + s[1]) % L2] += 1
    if not (cover == 1).all():
        return False, 0, 0, 0
    d = lambda n1, n2, a: alpha[n1 % L1, n2 % L2] == a
    N2 = HP = NF = 0
    for n1 in range(L1):
        for n2 in range(L2):
            ring = [d(n1, n2, 0), d(n1, n2 + 1, 1), d(n1, n2 + 1, 2), d(n1 + 1, n2, 0), d(n1 + 1, n2, 1), d(n1, n2, 2)]
            N2 += sum(ring[k] and ring[(k + 2) % 6] for k in range(6))
            HP += (sum(ring) == 2) and any(ring[k] and ring[k + 3] for k in range(3))
            NF += sum(ring) == 3
    n = L1 * L2
    return True, N2 / n, HP / n, NF / n


def energy_per_hexagon(alpha, ell, R):
    """(1/2) sum_j J_ij s_i s_j per unit cell (= per hexagon), pairs within distance R of each bond."""
    L1, L2 = alpha.shape
    m = int(R / 1.5) + 3
    n1, n2 = np.meshgrid(np.arange(-2 * m, 2 * m + 1), np.arange(-m, m + 1), indexing="ij")
    n1, n2 = n1.ravel(), n2.ravel()
    Rc = n1[:, None] * A1 + n2[:, None] * A2
    al = alpha[n1 % L1, n2 % L2]
    pos = (Rc[:, None, :] + DEL[None, :, :] / 2).reshape(-1, 2)
    e = np.tile(DEL, (len(n1), 1))
    s = np.where(np.arange(3)[None, :] == al[:, None], -1.0, 1.0).ravel()
    tot = 0.0
    for c1 in range(L1):
        for c2 in range(L2):
            R0 = c1 * A1 + c2 * A2
            for a in range(3):
                p0 = R0 + DEL[a] / 2
                si = -1.0 if alpha[c1, c2] == a else 1.0
                dr = pos - p0
                r = np.hypot(dr[:, 0], dr[:, 1])
                msk = (r > 1e-9) & (r <= R)
                if ell == 0.0:
                    rh = dr[msk] / r[msk, None]
                    J = RNN3 * (e[msk] @ DEL[a] - 3 * (rh @ DEL[a]) * (rh * e[msk]).sum(1)) / r[msk] ** 3
                else:
                    J = 0.0
                    for u in (1, -1):
                        for v in (1, -1):
                            dd = dr[msk] + (v * ell / 2) * e[msk] - (u * ell / 2) * DEL[a]
                            J = J + u * v / np.hypot(dd[:, 0], dd[:, 1])
                    J = RNN3 * J / ell ** 2
                tot += 0.5 * si * (J * s[msk]).sum()
    return tot / (L1 * L2)


def rows_state(c):                         # dimerized horizontal chains; c[n2] in {1, 2}
    return np.array([list(c)])


STATES = {
    "sqrt3": np.array([[(n1 - n2) % 3 for n2 in range(3)] for n1 in range(3)]),
    "staggered": np.zeros((1, 1), int),
    "chains_same": rows_state([1]),
    "chains_alternating": rows_state([1, 2]),
    "chains_112": rows_state([1, 1, 2]),
    "chains_1112": rows_state([1, 1, 1, 2]),
    "chains_1122": rows_state([1, 1, 2, 2]),
}
if not check_and_count(STATES["sqrt3"])[0]:
    STATES["sqrt3"] = np.array([[(n1 + 2 * n2) % 3 for n2 in range(3)] for n1 in range(3)])
    if not check_and_count(STATES["sqrt3"])[0]:
        STATES["sqrt3"] = np.array([[(2 * n1 + n2) % 3 for n2 in range(3)] for n1 in range(3)])

t0 = time.time()
out = {"states": {}, "fits": {}}
RS = (60.0, 120.0, 240.0)
for name, al in STATES.items():
    ok, n2, hp, nf = check_and_count(al)
    assert ok, name
    out["states"][name] = dict(n2=n2, hp=hp, nf=nf, e={})
    print("%-20s valid  meta pairs/hex=%.3f  para hex=%.3f  flippable=%.3f" % (name, n2, hp, nf), flush=True)
for ell in (0.0, 0.5, 0.8):
    for name, al in STATES.items():
        es = [energy_per_hexagon(al, ell, R) for R in RS]
        ext = es[2] + (es[2] - es[1])            # linear extrapolation in 1/R
        out["states"][name]["e"][str(ell)] = dict(R=list(RS), e=es, extrapolated=ext)
    g = lambda n: out["states"][n]["e"][str(ell)]["extrapolated"]
    w_a = g("chains_same") - g("sqrt3") if out["states"]["chains_same"]["n2"] == 1 else None
    names = list(STATES)
    A = np.array([[1.0, -out["states"][n]["n2"], out["states"][n]["hp"]] for n in names])
    y = np.array([g(n) for n in names])
    coef, *_ = np.linalg.lstsq(A, y, rcond=None)
    resid = y - A @ coef
    out["fits"][str(ell)] = dict(e0=float(coef[0]), w=float(coef[1]), p=float(coef[2]), max_residual=float(np.abs(resid).max()),
                                 residuals={n: float(r) for n, r in zip(names, resid)})
    print("ell=%.1f  " % ell + "  ".join("%s=%.5f" % (n, g(n)) for n in names))
    print("   convergence (sqrt3): %s" % ["%.5f" % v for v in out["states"]["sqrt3"]["e"][str(ell)]["e"]])
    print("   least squares over %d states: e0=%.5f w=%.5f p=%.5f  max residual=%.5f  %.0fs" % (
        len(names), coef[0], coef[1], coef[2], np.abs(resid).max(), time.time() - t0), flush=True)
    print("   residuals:", {n: round(float(r), 5) for n, r in zip(names, resid)})
json.dump(out, open(ROOT / "results" / "11_bulk_tilings.json", "w"), indent=1)


# Closed form for w + p at ell = 0: phase energy of neighbouring dimerized zigzag chains.
def bessel_k(nu, z, T=12.0, n=24001):
    t = np.linspace(0.0, T, n)
    return float(np.trapezoid(np.exp(-z * np.cosh(t)) * np.cosh(nu * t), t))


tot, terms = 0.0, []
for k in range(1, 7):
    z = S3 * np.pi * k
    term = 4 * np.pi ** 2 * k ** 2 * ((bessel_k(0, z) + bessel_k(1, z) / z) if k % 2 else 3 * bessel_k(0, z))
    terms.append(term)
    tot += term
g0 = lambda n: out["states"][n]["e"]["0.0"]["extrapolated"]
direct = g0("chains_same") - g0("chains_alternating")
print("w + p (ell=0): closed form %.6f (k=1: %.6f, k=2: %.6f, k=3: %.2e)   lattice sums %.6f" % (tot, terms[0], terms[1], terms[2], direct))
out["closed_form_w_plus_p"] = dict(value=tot, terms=terms, lattice=direct)
json.dump(out, open(ROOT / "results" / "11_bulk_tilings.json", "w"), indent=1)
