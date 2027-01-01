"""Kagome spin ice on open honeycomb samples: geometry, energies, searches.

Conventions
-----------
* One Ising moment per honeycomb bond (= kagome site), along the bond.
  sigma = +1 points from the A vertex to the B vertex of the bond.
* Vertex charge: Q_A = sum(sigma), Q_B = -sum(sigma) over the bonds at the vertex.
* "Dimer" = bond with sigma = -1 in the state where three-coordinated A (B)
  vertices carry Q = +1 (-1).
* Lengths in honeycomb bond lengths. Energies in D, the dipolar constant at the
  kagome nearest-neighbour distance r_nn = sqrt(3)/2.
"""
from collections import deque

import numpy as np

S3 = np.sqrt(3.0)
RNN = S3 / 2.0
ALT = np.array([1.0, -1.0, 1.0, -1.0, 1.0, -1.0])
A1 = np.array([S3, 0.0])
A2 = np.array([S3 / 2.0, 1.5])


# ----------------------------------------------------------------------------
# open hexagonal flake with clean zigzag edges
# ----------------------------------------------------------------------------
def point_dipole_J(pos, e):
    d = pos[:, None, :] - pos[None, :, :]
    r = np.linalg.norm(d, axis=2)
    np.fill_diagonal(r, 1.0)
    rh = d / r[:, :, None]
    J = (e @ e.T - 3 * np.einsum("ijk,ik->ij", rh, e) * np.einsum("ijk,jk->ij", rh, e)) / (r / RNN) ** 3
    np.fill_diagonal(J, 0.0)
    return J


def flake(N):
    """Hexagonal flake with N hexagons per side (3N^2-3N+1 hexagons)."""
    ij = [(i, j) for i in range(-N, N + 1) for j in range(-N, N + 1) if max(abs(i), abs(j), abs(i + j)) <= N - 1]
    cents = np.array([i * A1 + j * A2 for i, j in ij])
    hd = np.array([max(abs(i), abs(j), abs(i + j)) for i, j in ij])
    vid, V, hexes = {}, [], []
    for c in cents:
        hv = []
        for k in range(6):
            p = c + np.array([np.cos(np.pi / 2 + k * np.pi / 3), np.sin(np.pi / 2 + k * np.pi / 3)])
            key = (round(p[0], 4), round(p[1], 4))
            if key not in vid:
                vid[key] = len(V)
                V.append(p)
            hv.append(vid[key])
        hexes.append(hv)
    V = np.array(V)
    bid, B, hexb = {}, [], []
    for hv in hexes:
        hb = []
        for k in range(6):
            u, v = hv[k], hv[(k + 1) % 6]
            key = (min(u, v), max(u, v))
            if key not in bid:
                bid[key] = len(B)
                B.append(key)
            hb.append(bid[key])
        hexb.append(hb)
    nV = len(V)
    adj = [[] for _ in range(nV)]
    for b, (u, v) in enumerate(B):
        adj[u].append((v, b))
        adj[v].append((u, b))
    sub = -np.ones(nV, int)
    sub[0] = 0
    stack = [0]
    while stack:
        u = stack.pop()
        for v, _ in adj[u]:
            if sub[v] < 0:
                sub[v] = 1 - sub[u]
                stack.append(v)
    BA = np.array([(u, v) if sub[u] == 0 else (v, u) for u, v in B])
    pos = (V[BA[:, 0]] + V[BA[:, 1]]) / 2
    e = V[BA[:, 1]] - V[BA[:, 0]]
    nB = len(B)
    b2h = [[] for _ in range(nB)]
    for h, hb in enumerate(hexb):
        for b in hb:
            b2h[b].append(h)
    hnb = [set() for _ in hexb]
    for hs in b2h:
        if len(hs) == 2:
            hnb[hs[0]].add(hs[1])
            hnb[hs[1]].add(hs[0])
    patch = [sorted(set(hexb[h]).union(*[hexb[g] for g in hnb[h]])) for h in range(len(hexb))]
    deg = np.array([len(a) for a in adj])
    return dict(N=N, V=V, B=B, BA=BA, adj=adj, sub=sub, deg=deg, pos=pos, e=e, nB=nB, nV=nV,
                hexb=np.array(hexb), cents=cents, hd=hd, patch=patch, J=point_dipole_J(pos, e))


def dumbbell_J(F, ell):
    """Islands of length ell (in bond lengths) with opposite charges at their ends,
    moment fixed; ell = 0 is the point dipole."""
    if ell == 0:
        return F["J"]
    p, e = F["pos"], F["e"]
    J = np.zeros((F["nB"], F["nB"]))
    for a in (1, -1):
        for b in (1, -1):
            d = (p + a * ell / 2 * e)[:, None, :] - (p + b * ell / 2 * e)[None, :, :]
            r = np.linalg.norm(d, axis=2)
            np.fill_diagonal(r, 1.0)
            J += a * b / r
    J *= RNN ** 3 / ell ** 2
    np.fill_diagonal(J, 0.0)
    return J


def with_J(F, J):
    G = dict(F)
    G["J"] = J
    return G


# ----------------------------------------------------------------------------
# states, charges, observables
# ----------------------------------------------------------------------------
def energy(F, S):
    """Energy of each row of S (n_states x nB)."""
    S = np.atleast_2d(S)
    out = np.empty(len(S))
    for a in range(0, len(S), 20000):
        s = S[a:a + 20000].astype(np.float64)
        out[a:a + 20000] = 0.5 * ((s @ F["J"]) * s).sum(1)
    return out


def charges(F, s):
    Q = np.zeros(F["nV"])
    np.add.at(Q, F["BA"][:, 0], s)
    np.add.at(Q, F["BA"][:, 1], -s)
    return Q


def defects(F, s):
    """Wrong-sign charges on three-coordinated vertices, non-zero charges on tips."""
    Q = charges(F, s)
    stag = np.where(F["sub"] == 0, 1, -1)
    z3 = F["deg"] == 3
    sg = np.sign((Q[z3] * stag[z3]).sum()) or 1
    return z3 & (Q * stag * sg != 1), (~z3) & (Q != 0), Q


def n_flippable(F, s):
    return int((np.abs((s[F["hexb"]] * ALT).sum(1)) == 6).sum())


def tilt(F, s):
    """Local dimer-orientation polarization per hexagon: 0 for sqrt3 x sqrt3, 1 if saturated."""
    t = np.zeros(len(F["hexb"]))
    for h, p in enumerate(F["patch"]):
        p = np.array(p)
        d = p[s[p] < 0]
        t[h] = np.linalg.norm(F["e"][d].sum(0)) / max(len(d), 1)
    return t


def coulomb_vertex(F, Q):
    """Coulomb energy of vertex charges only (island length -> bond length), in D."""
    V = F["V"]
    r = np.linalg.norm(V[:, None, :] - V[None, :, :], axis=2)
    np.fill_diagonal(r, 1.0)
    M = 1.0 / r
    np.fill_diagonal(M, 0.0)
    return RNN ** 3 * 0.5 * Q @ M @ Q


def vertex_info(F):
    """angle, 60-degree sector, angle from mid-edge, bond distance to the nearest tip."""
    V = F["V"]
    th = np.degrees(np.arctan2(V[:, 1], V[:, 0])) % 360
    sec = (th // 60).astype(int)
    off = np.abs(th % 60 - 30)
    dist = np.full(F["nV"], -1)
    dq = deque(np.where(F["deg"] == 2)[0])
    dist[F["deg"] == 2] = 0
    while dq:
        u = dq.popleft()
        for v, _ in F["adj"][u]:
            if dist[v] < 0:
                dist[v] = dist[u] + 1
                dq.append(v)
    return th, sec, off, dist


# ----------------------------------------------------------------------------
# enumeration
# ----------------------------------------------------------------------------
def all_matchings(F, first_only=False):
    """Perfect matchings of the flake as sigma arrays (dimer = -1)."""
    import sys
    sys.setrecursionlimit(20000)
    adj, nV = F["adj"], F["nV"]
    order = np.lexsort((F["V"][:, 0], F["V"][:, 1]))
    used = [False] * nV
    cur, out = [], []

    class Done(Exception):
        pass

    def rec(k):
        while k < nV and used[order[k]]:
            k += 1
        if k == nV:
            out.append(cur[:])
            if first_only:
                raise Done
            return
        u = order[k]
        used[u] = True
        for v, b in adj[u]:
            if not used[v]:
                used[v] = True
                cur.append(b)
                rec(k + 1)
                cur.pop()
                used[v] = False
        used[u] = False

    try:
        rec(0)
    except Done:
        pass
    S = np.ones((len(out), F["nB"]), dtype=np.int8)
    for i, m in enumerate(out):
        S[i, m] = -1
    return S


def ice_manifold(F):
    """All states with |Q| = 1 on three-coordinated vertices and Q = 0 on tips."""
    import sys
    sys.setrecursionlimit(20000)
    nB, adj = F["nB"], F["adj"]
    vb = [[b for _, b in a] for a in adj]
    chk = [[] for _ in range(nB)]
    for v in range(F["nV"]):
        chk[max(vb[v])].append(v)
    out, s = [], [0] * nB

    def ok(v):
        t = sum(s[b] for b in vb[v])
        return abs(t) == 1 if len(vb[v]) == 3 else t == 0

    def rec(b):
        if b == nB:
            out.append(s[:])
            return
        for val in (1, -1):
            s[b] = val
            if all(ok(v) for v in chk[b]):
                rec(b + 1)

    rec(0)
    return np.array(out, dtype=np.int8)


# ----------------------------------------------------------------------------
# simulated annealing
# ----------------------------------------------------------------------------
def _hex_tables(F):
    J, hexb = F["J"], F["hexb"]
    return [J[np.ix_(hb, hb)] for hb in hexb], [J[:, hb] for hb in hexb]


def anneal_tilings(F, s0, rng, sweeps=2000, T0=1.0, T1=0.03):
    """Minimise within perfect matchings by hexagon flips."""
    J, hexb = F["J"], F["hexb"]
    nH = len(hexb)
    Jsub, Jcol = _hex_tables(F)
    s = s0.astype(float).copy()
    f = J @ s
    E = 0.5 * s @ f
    best = (E, s.copy())
    for T in T0 * (T1 / T0) ** (np.arange(sweeps) / (sweeps - 1)):
        for h, u in zip(rng.integers(0, nH, nH), rng.random(nH)):
            hb = hexb[h]
            sh = s[hb]
            if abs(sh @ ALT) != 6:
                continue
            dE = -2 * sh @ f[hb] + 2 * sh @ Jsub[h] @ sh
            if dE <= 0 or u < np.exp(-dE / T):
                s[hb] = -sh
                f -= 2 * (Jcol[h] @ sh)
                E += dE
        if E < best[0] - 1e-9:
            best = (E, s.copy())
    E, s = best
    f = J @ s
    improved = True
    while improved:
        improved = False
        for h in range(nH):
            hb = hexb[h]
            sh = s[hb]
            if abs(sh @ ALT) != 6:
                continue
            dE = -2 * sh @ f[hb] + 2 * sh @ Jsub[h] @ sh
            if dE < -1e-9:
                s[hb] = -sh
                f -= 2 * (Jcol[h] @ sh)
                E += dE
                improved = True
    return E, s


def anneal_full(F, s0, rng, sweeps=3000, T0=3.0, T1=0.03):
    """Minimise over all spin states: single-spin flips plus hexagon loop flips."""
    J, hexb, nB = F["J"], F["hexb"], F["nB"]
    nH = len(hexb)
    Jsub, Jcol = _hex_tables(F)
    s = s0.astype(float).copy()
    f = J @ s
    E = 0.5 * s @ f
    best = (E, s.copy())
    for T in T0 * (T1 / T0) ** (np.arange(sweeps) / (sweeps - 1)):
        for i, u in zip(rng.integers(0, nB, nB), rng.random(nB)):
            dE = -2 * s[i] * f[i]
            if dE <= 0 or u < np.exp(-dE / T):
                s[i] = -s[i]
                f += 2 * s[i] * J[:, i]
                E += dE
        for h, u in zip(rng.integers(0, nH, nH), rng.random(nH)):
            hb = hexb[h]
            sh = s[hb]
            if abs(sh @ ALT) != 6:
                continue
            dE = -2 * sh @ f[hb] + 2 * sh @ Jsub[h] @ sh
            if dE <= 0 or u < np.exp(-dE / T):
                s[hb] = -sh
                f -= 2 * (Jcol[h] @ sh)
                E += dE
        if E < best[0] - 1e-9:
            best = (E, s.copy())
    E, s = best
    f = J @ s
    improved = True
    while improved:
        improved = False
        for i in range(nB):
            dE = -2 * s[i] * f[i]
            if dE < -1e-9:
                s[i] = -s[i]
                f += 2 * s[i] * J[:, i]
                E += dE
                improved = True
        for h in range(nH):
            hb = hexb[h]
            sh = s[hb]
            if abs(sh @ ALT) != 6:
                continue
            dE = -2 * sh @ f[hb] + 2 * sh @ Jsub[h] @ sh
            if dE < -1e-9:
                s[hb] = -sh
                f -= 2 * (Jcol[h] @ sh)
                E += dE
                improved = True
    return E, s


# ----------------------------------------------------------------------------
# infinite strips, vertex-charge Coulomb model
# ----------------------------------------------------------------------------
def charge_strip(kind, width):
    """Unit cell of a periodic honeycomb strip with staggered charges.

    kind = "zigzag": edges along x, period (sqrt3, 0); "armchair": edges along y, period (0, 3).
    Returns V, Q, T, edge (three-coordinated vertices next to a tip).
    """
    R = int(width) + 6
    pts, sub = [], []
    for i in range(-2 * R, 2 * R + 1):
        for j in range(-2 * R, 2 * R + 1):
            o = i * A1 + j * A2
            pts.append(o)
            sub.append(0)
            pts.append(o + np.array([0.0, 1.0]))
            sub.append(1)
    P = np.array(pts)
    sub = np.array(sub)
    if kind == "zigzag":
        T, per, ax_perp, ax_par = np.array([S3, 0.0]), S3, 1, 0
    else:
        T, per, ax_perp, ax_par = np.array([0.0, 3.0]), 3.0, 0, 1
    keep = ((P[:, ax_perp] > -1e-6) & (P[:, ax_perp] < width + 1e-6)
            & (P[:, ax_par] > -2 * per - 1e-6) & (P[:, ax_par] < 3 * per - 1e-6))
    P, sub = P[keep], sub[keep]
    while True:
        d = np.linalg.norm(P[:, None] - P[None], axis=2)
        deg = ((d > 0.9) & (d < 1.1)).sum(1)
        inner = (P[:, ax_par] > -per - 1e-6) & (P[:, ax_par] < 2 * per - 1e-6)
        bad = (deg <= 1) & inner
        if not bad.any():
            break
        P, sub = P[~bad], sub[~bad]
    cell = (P[:, ax_par] > -1e-6) & (P[:, ax_par] < per - 1e-6)
    V, sub, deg = P[cell], sub[cell], deg[cell]
    Q = np.where(deg == 3, np.where(sub == 0, 1, -1), 0).astype(float)
    nb = np.zeros((len(V), len(V)), bool)
    for s in (-1, 0, 1):
        dd = np.linalg.norm(V[:, None] - V[None] + s * T, axis=2)
        nb |= (dd > 0.9) & (dd < 1.1)
    edge = (deg == 3) & (nb[:, deg == 2].any(1))
    return V, Q, T, edge


def lattice_sum(dr, T, M, skip0=False):
    n = np.arange(-M, M + 1)
    if skip0:
        n = n[n != 0]
    return (1.0 / np.linalg.norm(dr[None, :] + n[:, None] * T[None, :], axis=1)).sum()


def strip_potential(V, Q, T, site, M=20000):
    """Coulomb potential of the periodic strip at one of its own vertices."""
    ph = 0.0
    for u in np.where(Q != 0)[0]:
        ph += Q[u] * lattice_sum(V[u] - V[site], T, M, skip0=(u == site))
    return ph


def line_sum(dx, dy, L, M=3000, skip0=False):
    n = np.arange(-M, M + 1)
    if skip0:
        n = n[n != 0]
    return (1.0 / np.sqrt((dx + n * L) ** 2 + dy ** 2)).sum()


def edge_density_energy(p, q, H, e1, xshift):
    """Energy per edge-row site (D) of p evenly spaced sign flips per q sites on
    both edges of a zigzag strip whose edge rows are H apart; e1 = single-flip energy."""
    if p == 0:
        return 0.0
    k = RNN ** 3
    L = q * S3
    xt = np.floor(np.arange(p) * q / p) * S3
    same = 0.0
    for a in range(p):
        for b in range(p):
            same += 0.5 * 4 * line_sum(xt[a] - xt[b], 0.0, L, skip0=(a == b))
    best = None
    for sh in ({0, q // 2} if H < 25 else {0}):
        cross = 0.0
        for a in range(p):
            for b in range(p):
                cross += -4 * line_sum(xt[a] - xt[b] + xshift + sh * S3, H, L)
        E = 2 * p * e1 + k * (2 * same + cross)
        best = E if best is None else min(best, E)
    return best / q


# ----------------------------------------------------------------------------
# zigzag strip, spin model (periodic along the edge)
# ----------------------------------------------------------------------------
def spin_strip(nz, q):
    """nz zigzag chains, q cells along x. Upper rows are sublattice A."""
    U = lambda j, i: 2 * (j * q + (i % q))
    Lw = lambda j, i: 2 * (j * q + (i % q)) + 1
    nV = 2 * nz * q
    V = np.zeros((nV, 2))
    sub = np.zeros(nV, int)
    for j in range(nz):
        for i in range(q):
            V[U(j, i)] = ((i + j / 2) * S3, -1.5 * j)
            V[Lw(j, i)] = ((i + (j + 1) / 2) * S3, -1.5 * j - 0.5)
            sub[Lw(j, i)] = 1
    Lx = q * S3
    B, bid = [], {}

    def add(a, b):
        bid[(a, b)] = len(B)
        B.append((a, b))

    for j in range(nz):
        for i in range(q):
            add(U(j, i), Lw(j, i))
            add(U(j, i + 1), Lw(j, i))
    for j in range(nz - 1):
        for i in range(q):
            add(U(j + 1, i), Lw(j, i))
    g = lambda a, b: bid[(a, b)]
    hexb = [[g(U(j, i + 1), Lw(j, i)), g(U(j, i + 1), Lw(j, i + 1)), g(U(j + 1, i + 1), Lw(j, i + 1)),
             g(U(j + 1, i + 1), Lw(j + 1, i)), g(U(j + 1, i), Lw(j + 1, i)), g(U(j + 1, i), Lw(j, i))]
            for j in range(nz - 1) for i in range(q)]
    chains = [[x for i in range(q) for x in (g(U(j, i), Lw(j, i)), g(U(j, i + 1), Lw(j, i)))] for j in range(nz)]
    BA = np.array(B)
    d = V[BA[:, 1]] - V[BA[:, 0]]
    d[:, 0] -= Lx * np.round(d[:, 0] / Lx)
    pos = V[BA[:, 0]] + d / 2
    deg = np.bincount(BA.ravel(), minlength=nV)
    return dict(nz=nz, q=q, V=V, sub=sub, BA=BA, e=d, pos=pos, Lx=Lx, hexb=np.array(hexb),
                chains=np.array(chains), deg=deg, top=[Lw(0, i) for i in range(q)],
                bot=[U(nz - 1, i) for i in range(q)], nB=len(B), nV=nV, H=1.5 * (nz - 1) - 0.5)


def spin_strip_J(S, ell, M=40):
    """Pair couplings with periodic images along x (constant self-image terms dropped)."""
    p, e, nB = S["pos"], S["e"], S["nB"]
    J = np.zeros((nB, nB))
    sh = np.array([S["Lx"], 0.0])
    for n in range(-M, M + 1):
        if ell == 0:
            d = p[:, None, :] - p[None, :, :] + n * sh
            r = np.linalg.norm(d, axis=2)
            if n == 0:
                np.fill_diagonal(r, 1.0)
            rh = d / r[:, :, None]
            T = (e @ e.T - 3 * np.einsum("ijk,ik->ij", rh, e) * np.einsum("ijk,jk->ij", rh, e)) / (r / RNN) ** 3
        else:
            T = np.zeros((nB, nB))
            for a in (1, -1):
                for b in (1, -1):
                    d = (p + a * ell / 2 * e)[:, None, :] - (p + b * ell / 2 * e)[None, :, :] + n * sh
                    r = np.linalg.norm(d, axis=2)
                    if n == 0:
                        np.fill_diagonal(r, 1.0)
                    T += a * b / r
            T *= RNN ** 3 / ell ** 2
        np.fill_diagonal(T, 0.0)
        J += T
    return J


def find_spin_config(S, Qt, rng, sweeps=600):
    """Any spin state with vertex charges Qt, or None if the search fails."""
    nB = S["nB"]
    s = rng.choice([-1.0, 1.0], nB)
    Q = charges(S, s)
    A, Bv = S["BA"][:, 0], S["BA"][:, 1]
    for sw in range(sweeps):
        T = 0.5 * (1 - sw / sweeps) + 0.02
        for i in rng.integers(0, nB, nB):
            a, b = A[i], Bv[i]
            da, db = -2 * s[i], 2 * s[i]
            dC = ((Q[a] + da - Qt[a]) ** 2 - (Q[a] - Qt[a]) ** 2
                  + (Q[b] + db - Qt[b]) ** 2 - (Q[b] - Qt[b]) ** 2)
            if dC <= 0 or rng.random() < np.exp(-dC / T):
                s[i] = -s[i]
                Q[a] += da
                Q[b] += db
        if np.abs(Q - Qt).max() == 0:
            return s
    return None


def anneal_fixed_charges(S, J, s0, rng, eps, sweeps=1200):
    """Minimise at fixed vertex charges: hexagon flips and chain loops around the strip."""
    hexb, ch = S["hexb"], S["chains"]
    nH = len(hexb)
    altc = np.tile([1.0, -1.0], S["q"])
    Jsub = [J[np.ix_(hb, hb)] for hb in hexb]
    Jcol = [J[:, hb] for hb in hexb]
    Jsc = [J[np.ix_(c, c)] for c in ch]
    s = s0.copy()
    f = J @ s
    E = 0.5 * s @ f
    best = (E, s.copy())
    for T in 4 * eps * 0.025 ** (np.arange(sweeps) / (sweeps - 1)):
        for h, u in zip(rng.integers(0, nH, nH), rng.random(nH)):
            hb = hexb[h]
            sh = s[hb]
            if abs(sh @ ALT) != 6:
                continue
            dE = -2 * sh @ f[hb] + 2 * sh @ Jsub[h] @ sh
            if dE <= 0 or u < np.exp(-dE / T):
                s[hb] = -sh
                f -= 2 * (Jcol[h] @ sh)
                E += dE
        for c in range(len(ch)):
            cb = ch[c]
            sc = s[cb]
            if abs(sc @ altc) != len(cb):
                continue
            dE = -2 * sc @ f[cb] + 2 * sc @ Jsc[c] @ sc
            if dE <= 0 or rng.random() < np.exp(-dE / T):
                s[cb] = -sc
                f -= 2 * (J[:, cb] @ sc)
                E += dE
        if E < best[0] - 1e-9:
            best = (E, s.copy())
    return best


def enumerate_fixed(S, Qt, cap=3_000_000):
    """All spin states of the strip with vertex charges Qt (bonds visited row by row)."""
    nB, BA = S["nB"], S["BA"]
    order = np.lexsort((S["pos"][:, 0], -S["pos"][:, 1]))
    target = np.where(S["sub"] == 0, Qt, -Qt).astype(int)        # required sum of sigma at each vertex
    rem = np.bincount(BA.ravel(), minlength=S["nV"]).astype(int)
    part = np.zeros(S["nV"], int)
    s = np.zeros(nB, np.int8)
    out = []
    ends = [(int(BA[b, 0]), int(BA[b, 1])) for b in order]

    def rec(k):
        if k == nB:
            out.append(s.copy())
            if len(out) > cap:
                raise OverflowError
            return
        b = order[k]
        u, v = ends[k]
        rem[u] -= 1
        rem[v] -= 1
        for val in (1, -1):
            part[u] += val
            part[v] += val
            if abs(target[u] - part[u]) <= rem[u] and abs(target[v] - part[v]) <= rem[v]:
                s[b] = val
                rec(k + 1)
            part[u] -= val
            part[v] -= val
        rem[u] += 1
        rem[v] += 1

    rec(0)
    return np.array(out, dtype=np.int8)


def armchair_strip(nrows, q):
    """Spin strip with armchair edges along x: nrows rows of vertices spaced sqrt(3)/2 in y, period 3q along x.
    Each row holds one A and one B vertex per period, joined by a horizontal bond; the edge rows are two-coordinated."""
    Lx = 3.0 * q
    vid, V, sub = {}, [], []
    for k in range(nrows):
        off = 1.5 * (k % 2)
        for m in range(q):
            for t in (0, 1):                                   # t = 0: A, t = 1: B
                vid[(k, m, t)] = len(V)
                V.append((off + 3 * m + t, -k * S3 / 2))
                sub.append(t)
    V, sub = np.array(V), np.array(sub)
    B = []
    for k in range(nrows):
        for m in range(q):
            a = vid[(k, m, 0)]
            B.append((a, vid[(k, m, 1)]))                      # horizontal bond
            for kk in (k - 1, k + 1):                          # B neighbour at x - 1/2 in the rows above and below
                if 0 <= kk < nrows:
                    mm = (m - 1) % q if k % 2 == 0 else m      # B of row kk sits at x_A - 1/2
                    B.append((a, vid[(kk, mm, 1)]))
    BA = np.array(B)
    d = V[BA[:, 1]] - V[BA[:, 0]]
    d[:, 0] -= Lx * np.round(d[:, 0] / Lx)
    assert np.allclose(np.linalg.norm(d, axis=1), 1.0)
    pos = V[BA[:, 0]] + d / 2
    deg = np.bincount(BA.ravel(), minlength=len(V))
    return dict(nrows=nrows, q=q, V=V, sub=sub, BA=BA, e=d, pos=pos, Lx=Lx, deg=deg, nB=len(BA), nV=len(V),
                H=(nrows - 1) * S3 / 2)
