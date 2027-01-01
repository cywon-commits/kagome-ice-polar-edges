"""Lozenge-tiling reading of the pair model (docs/stage2d-tiling-language.md).

A dimer covering of the honeycomb lattice is a lozenge tiling of the triangular lattice of hexagon
centres; a hexagon with k dimers is a tiling vertex of degree 6 - k. This script
1. counts the vertex degrees of periodic coverings and checks (a) mean degree 4,
   (b) meta pairs = 3 n(degree 3) + n(bent degree 4), para hexagons = n(straight degree 4);
2. tests the pair model, with w and p from scripts/11 (not refitted), on random periodic coverings
   that contain vertices of all degrees.
python scripts/15_tiling_vertex_check.py   Needs results/11_bulk_tilings.json."""
import json
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
src = (ROOT / "scripts" / "11_bulk_tilings.py").read_text()
exec(src[src.index("S3 = np.sqrt"):src.index("def rows_state")])      # lattice, check_and_count, energy_per_hexagon


def ring_of(alpha, n1, n2):
    L1, L2 = alpha.shape
    d = lambda a1, a2, a: bool(alpha[a1 % L1, a2 % L2] == a)
    return [d(n1, n2, 0), d(n1, n2 + 1, 1), d(n1, n2 + 1, 2), d(n1 + 1, n2, 0), d(n1 + 1, n2, 1), d(n1, n2, 2)]


def vertex_counts(alpha):
    """Per hexagon: fractions of tiling vertices of degree 3, 4 bent, 4 straight, 5, 6."""
    L1, L2 = alpha.shape
    c = dict(d3=0, d4b=0, d4s=0, d5=0, d6=0)
    for n1 in range(L1):
        for n2 in range(L2):
            r = ring_of(alpha, n1, n2)
            k = sum(r)
            if k == 3:
                c["d3"] += 1
            elif k == 2:
                c["d4s" if any(r[j] and r[j + 3] for j in range(3)) else "d4b"] += 1
            elif k == 1:
                c["d5"] += 1
            elif k == 0:
                c["d6"] += 1
            else:
                raise ValueError("hexagon with %d dimers" % k)
    n = L1 * L2
    return {key: v / n for key, v in c.items()}


# alternating bond order around a hexagon: ring positions 0,2,4 <-> 1,3,5 (flip of a flippable hexagon)
RING_SITES = [(0, 0, 0), (0, 1, 1), (0, 1, 2), (1, 0, 0), (1, 0, 1), (0, 0, 2)]   # (dn1, dn2, bond) of each ring bond's A site


def random_covering(L, nflip, rng):
    alpha = np.array([[(n1 - n2) % 3 for n2 in range(L)] for n1 in range(L)])
    if not check_and_count(alpha)[0]:
        alpha = np.array([[(n1 + 2 * n2) % 3 for n2 in range(L)] for n1 in range(L)])
    assert check_and_count(alpha)[0]
    done = 0
    while done < nflip:
        n1, n2 = rng.integers(L, size=2)
        r = ring_of(alpha, n1, n2)
        if sum(r) != 3:
            continue
        for j in range(6):                                   # move the three dimers to the other three bonds
            if not r[j]:
                dn1, dn2, a = RING_SITES[j]
                alpha[(n1 + dn1) % L, (n2 + dn2) % L] = a
        assert check_and_count(alpha)[0]
        done += 1
    return alpha


t0 = time.time()
r11 = json.load(open(ROOT / "results" / "11_bulk_tilings.json"))
out = {"identities": [], "random": {}}

S = {"sqrt3": np.array([[(n1 - n2) % 3 for n2 in range(3)] for n1 in range(3)]),
     "single_orientation_bond0": np.zeros((1, 1), int), "single_orientation_bond1": np.array([[1]]),
     "herringbone": np.array([[1, 2]])}
if not check_and_count(S["sqrt3"])[0]:
    S["sqrt3"] = np.array([[(n1 + 2 * n2) % 3 for n2 in range(3)] for n1 in range(3)])
print("1. vertex degrees of periodic coverings (fractions per hexagon)")
for name, al in S.items():
    ok, n2, hp, nf = check_and_count(al)
    v = vertex_counts(al)
    mean = 3 * v["d3"] + 4 * (v["d4b"] + v["d4s"]) + 5 * v["d5"] + 6 * v["d6"]
    print("%-26s deg3=%.3f deg4bent=%.3f deg4straight=%.3f deg5=%.3f deg6=%.3f  mean degree=%.4f  meta pairs=%.3f (3*deg3+deg4bent=%.3f)  para=%.3f" % (
        name, v["d3"], v["d4b"], v["d4s"], v["d5"], v["d6"], mean, n2, 3 * v["d3"] + v["d4b"], hp))
    out["identities"].append(dict(name=name, **v, mean_degree=mean, n2=n2, hp=hp))

rng = np.random.default_rng(20270101)
L, NR = 6, 12
covs, worst_mean, worst_n2 = [], 0.0, 0.0
for i in range(400):                                          # identities on many random coverings
    al = random_covering(L, int(rng.integers(1, 60)), rng)
    ok, n2, hp, nf = check_and_count(al)
    v = vertex_counts(al)
    mean = 3 * v["d3"] + 4 * (v["d4b"] + v["d4s"]) + 5 * v["d5"] + 6 * v["d6"]
    worst_mean = max(worst_mean, abs(mean - 4))
    worst_n2 = max(worst_n2, abs(n2 - 3 * v["d3"] - v["d4b"]), abs(hp - v["d4s"]))
    if i < NR:
        covs.append((al, n2, hp, v))
print("400 random coverings of a %dx%d cell: max |mean degree - 4| = %.1e, max mismatch of pair counts = %.1e" % (L, L, worst_mean, worst_n2))
out["random_identities"] = dict(n=400, cell=L, max_mean_degree_error=worst_mean, max_count_mismatch=worst_n2)

print("2. pair model with w, p, e0 of scripts/11 (not refitted) on %d random coverings" % NR)
RS = (60.0, 120.0, 240.0)
for ell in (0.0, 0.5, 0.8):
    f = r11["fits"][str(ell)]
    rows = []
    for al, n2, hp, v in covs:
        es = [energy_per_hexagon(al, ell, R) for R in RS]
        e = es[2] + (es[2] - es[1])
        pred = f["e0"] - f["w"] * n2 + f["p"] * hp
        rows.append(dict(n2=n2, hp=hp, d3=v["d3"], d4b=v["d4b"], d4s=v["d4s"], d5=v["d5"], d6=v["d6"], e=e, model=pred))
    res = np.array([x["e"] - x["model"] for x in rows])
    span = max(x["e"] for x in rows) - min(x["e"] for x in rows)
    print("ell=%.1f  w=%.4f: energies span %.4f D per hexagon; residual rms %.5f, max %.5f (%.1f%% of w)  %.0fs" % (
        ell, f["w"], span, np.sqrt((res ** 2).mean()), np.abs(res).max(), 100 * np.abs(res).max() / f["w"], time.time() - t0), flush=True)
    out["random"][str(ell)] = dict(rows=rows, rms=float(np.sqrt((res ** 2).mean())), max=float(np.abs(res).max()), span=float(span))
    json.dump(out, open(ROOT / "results" / "15_tiling_vertex_check.json", "w"), indent=1)
print("degrees present in the random set: deg5 max %.3f, deg6 max %.3f, deg4straight max %.3f" % (
    max(c[3]["d5"] for c in covs), max(c[3]["d6"] for c in covs), max(c[3]["d4s"] for c in covs)))
