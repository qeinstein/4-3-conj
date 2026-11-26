"""
Chain-composition engine (float search only).

Gadget: graph G_S on vertices 0..m-1, edges E, path-LP point x (degree 1 at s,t, 2 elsewhere,
x(delta(U)) >= 1 for s-t separating U, >= 2 for U avoiding s,t).  Chain k copies cyclically, t_i -- s_{i+1}
by a link of length lam (x=1).  Every link pair is a 2-edge cut, so a connected spanning Eulerian multigraph
either uses every link once (each copy: Hamiltonian s-t path, cost P) or omits one link and doubles the rest
(each copy: closed cover with every component containing s or t, cost T2).  As k -> infinity:

    gap_inf = max_{l >= 0, lam >= 0}  min(P(l) + lam, T2(l) + 2 lam) / (x.l + lam)

Exceeds 4/3 iff for some l:  2P + T2 > 4 x.l   (optimal lam = P - T2).
"""
import ctypes
import os

import numpy as np
from scipy.optimize import linprog

import core

HERE = os.path.dirname(os.path.abspath(__file__))
_sl = ctypes.CDLL(os.path.join(HERE, "libsubsets.so"))
_sl.subset_tours.restype = ctypes.c_int
_sl.subset_tours.argtypes = [ctypes.c_int, ctypes.POINTER(ctypes.c_int64), ctypes.c_int,
                             ctypes.POINTER(ctypes.c_int64)]
SCALE = 10 ** 7


def subset_tours(ci, r):
    m = ci.shape[0]
    a = np.ascontiguousarray(ci, dtype=np.int64)
    f = np.zeros(1 << m, dtype=np.int64)
    rc = _sl.subset_tours(m, a.ctypes.data_as(ctypes.POINTER(ctypes.c_int64)), r,
                          f.ctypes.data_as(ctypes.POINTER(ctypes.c_int64)))
    if rc:
        raise MemoryError
    return f


def _cycle_edges(ci, verts):
    """optimal closed tour on verts (list) as list of vertex pairs (multi)"""
    if len(verts) == 1:
        return []
    if len(verts) == 2:
        return [(verts[0], verts[1])] * 2
    sub = ci[np.ix_(verts, verts)]
    _, t = core.tsp_int(sub)
    return [(verts[t[i]], verts[t[(i + 1) % len(t)]]) for i in range(len(t))]


def oracles(m, E, l, s, t):
    """returns (P, rowP, T2, rowT2) with rows = multiplicity vectors over E."""
    d, pred = core.closure(m, E, l)
    ci = np.rint(d * SCALE).astype(np.int64)
    eid = {}
    for k, (u, v) in enumerate(E):
        eid[(u, v)] = k
        eid[(v, u)] = k

    def row_of(pairs):
        r = np.zeros(len(E))
        for (a, b) in pairs:
            for (p, q) in core.path_edges(pred, a, b):
                r[eid[(p, q)]] += 1
        return r

    # P: Hamiltonian s-t path = tour with s-t edge forced
    BIG = 10 ** 12
    c2 = ci + BIG
    c2[s, t] = c2[t, s] = 0
    np.fill_diagonal(c2, 0)
    val, tour = core.tsp_int(c2)
    pairs = [(tour[i], tour[(i + 1) % m]) for i in range(m)]
    pairs = [p for p in pairs if set(p) != {s, t}] if m > 2 else [(s, t)]
    rowP = row_of(pairs)
    P = float(rowP @ l)
    # T2
    fs = subset_tours(ci, s)
    ft = subset_tours(ci, t)
    full = (1 << m) - 1
    rowTc = row_of(_cycle_edges(ci, list(range(m))))
    best, bestA = fs[full], full
    sb, tb = 1 << s, 1 << t
    for A in range(1 << m):
        if (A & sb) and not (A & tb):
            v = fs[A] + ft[full ^ A]
            if v < best:
                best, bestA = v, A
    A = [i for i in range(m) if bestA >> i & 1]
    B = [i for i in range(m) if not bestA >> i & 1]
    pairs = _cycle_edges(ci, A) + (_cycle_edges(ci, B) if B else [])
    rowT = row_of(pairs)
    T2 = float(rowT @ l)
    return P, rowP, T2, rowT, rowTc


def chain_gap(m, E, x, s, t, max_iter=3000, tol=1e-9, verbose=False):
    ne = len(E)
    x = np.asarray(x, float)
    rows, kinds = [], []
    l = np.ones(ne) / (x.sum() + 1)
    lam = 1.0 / (x.sum() + 1)
    best = (0.0, None, None)
    ub = np.inf
    for it in range(max_iter):
        P, rP, T2, rT, _ = oracles(m, E, l, s, t)
        val = min(P + lam, T2 + 2 * lam)
        if val > best[0]:
            best = (val, l.copy(), lam)
        rows += [np.r_[rP, 1.0], np.r_[rT, 2.0]]
        R = np.array(rows)
        # vars: l (ne), lam, z.  max z: z - R.[l,lam] <= 0 ; x.l + lam = 1
        Aub = np.hstack([-R, np.ones((len(R), 1))])
        Aeq = np.r_[x, 1.0, 0.0][None, :]
        res = linprog(np.r_[np.zeros(ne + 1), -1.0], A_ub=Aub, b_ub=np.zeros(len(R)), A_eq=Aeq, b_eq=[1.0],
                      bounds=[(0, None)] * (ne + 1) + [(None, None)], method="highs")
        ub = -res.fun
        l, lam = res.x[:ne], res.x[ne]
        if verbose:
            print(f"it {it} lb {best[0]:.6f} ub {ub:.6f}")
        if ub - best[0] < tol:
            break
    return best[0], ub, best[1], best[2]


def prism_rho(m, E, x, s, t, max_iter=3000, tol=1e-9, verbose=False, series=False, law=None):
    """rho = max_l min(2P + T2, T + 2 T2) / x.l .  rho > 4  ==> counterexample (3 gadgets in a prism).
    series=True: sigma = max_l min(2P + T, 3T)/x.l  (unit repeated in series along each prism arm)."""
    ne = len(E)
    x = np.asarray(x, float)
    RP, RT2, RT = [], [], []
    l = np.ones(ne) / x.sum()
    best = (0.0, None)
    ub = np.inf
    for it in range(max_iter):
        P, rP, T2, rT2, rT = oracles(m, E, l, s, t)
        T = float(rT @ l)
        if series:
            T2 = T
            rT2 = rT
        val = min(2 * P + T2, T + 2 * T2)
        if law == 'P':
            val = P
        elif law == 'law2':
            val = 2 * P + T2
        elif law == 'law2p':
            val = 2 * P + T
        if val > best[0]:
            best = (val, l.copy())
        RP.append(rP); RT2.append(rT2); RT.append(rT)
        # vars: l(ne), p, q, r, z
        nv = ne + 4
        A, b = [], []
        for R, k in ((RP, ne), (RT2, ne + 1), (RT, ne + 2)):
            for row in R:
                a = np.zeros(nv); a[:ne] = -row; a[k] = 1; A.append(a); b.append(0)
        if law == 'P':
            a = np.zeros(nv); a[ne + 3] = 1; a[ne] = -1; A.append(a); b.append(0)
        elif law == 'law2p':
            a = np.zeros(nv); a[ne + 3] = 1; a[ne] = -2; a[ne + 2] = -1; A.append(a); b.append(0)
        else:
            a = np.zeros(nv); a[ne + 3] = 1; a[ne] = -2; a[ne + 1] = -1; A.append(a); b.append(0)
            if law is None:
                a = np.zeros(nv); a[ne + 3] = 1; a[ne + 2] = -1; a[ne + 1] = -2; A.append(a); b.append(0)
        Aeq = np.r_[x, 0, 0, 0, 0][None, :]
        cobj = np.zeros(nv); cobj[-1] = -1
        res = linprog(cobj, A_ub=np.array(A), b_ub=b, A_eq=Aeq, b_eq=[1.0],
                      bounds=[(0, None)] * ne + [(None, None)] * 4, method="highs")
        ub = -res.fun
        l = res.x[:ne]
        if verbose:
            print(f"it {it} lb {best[0]:.6f} ub {ub:.6f}")
        if ub - best[0] < tol:
            break
    return best[0], ub, best[1]
