#!/usr/bin/env python3
"""Exact-metric composites of 4-terminal children (float search via engine/core.py gap_of_point).
Parents (all copies use the same child; boundary edges x = 1/2):
  pair2 <perm>  : two copies, terminal t of copy 0 glued to terminal perm[t] of copy 1 (4 parallel parent edges)
  tri2  <sigma> : three copies on a doubled triangle; copy i sends terminals sigma[0],sigma[1] to copy i+1,
                  where they meet sigma[2],sigma[3] of copy i+1 (cyclic symmetry)
  k5    <sigma> : five copies on K5; copy i terminal sigma[d-1] joins copy i+d terminal sigma[4-d] (d=1..4)
Checks SEP feasibility (exact degrees, Stoer-Wagner min cut >= 2) before computing the gap."""
import itertools
import json
import os
import sys
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "engine"))
import core  # noqa: E402

H = Fraction(1, 2)


def parent_edges(kind, perm):
    if kind == "pair2":
        return 2, [(0, t, 1, perm[t]) for t in range(4)]
    if kind == "tri2":
        return 3, [(i, perm[a], (i + 1) % 3, perm[a + 2]) for i in range(3) for a in (0, 1)]
    if kind == "k5":
        out = []
        for i in range(5):
            for d in (1, 2):  # each unordered pair once: d=1,2 cover all 10 edges of K5
                out.append((i, perm[d - 1], (i + d) % 5, perm[4 - d]))
        return 5, out
    raise ValueError(kind)


def build(child, kind, perm):
    m = child["m"]
    k, PE = parent_edges(kind, perm)
    E, X, typ = [], [], []
    for c in range(k):
        for (u, v), w in zip(child["E"], child["x"]):
            E.append((c * m + u, c * m + v))
            X.append(Fraction(w))
            typ.append(("in", c, len(typ) % len(child["E"])))
    T = child["terms"]
    for (i, ti, j, tj) in PE:
        E.append((i * m + T[ti], j * m + T[tj]))
        X.append(H)
        typ.append(("bd",))
    return k * m, E, X, typ


def check_sep(n, E, X):
    deg = [Fraction(0)] * n
    for (u, v), w in zip(E, X):
        deg[u] += w
        deg[v] += w
    if any(d != 2 for d in deg):
        return False, "degree"
    W = np.zeros((n, n))
    for (u, v), w in zip(E, X):
        W[u, v] += float(w)
        W[v, u] += float(w)
    val, _ = core.mincut_float(n, W)
    return val >= 2 - 1e-9, f"mincut {val:.6f}"


def composite_gap(child, kind, perm, seed_l=None, seed_b=None, max_iter=2000):
    n, E, X, typ = build(child, kind, perm)
    ok, why = check_sep(n, E, X)
    if not ok:
        return dict(ok=False, why=why)
    init = None
    if seed_l is not None:
        ne = len(child["E"])
        init = [seed_l[t[2]] if t[0] == "in" else seed_b for t in typ]
        init = [max(v, 1e-6) for v in init]
    g, l, rows = core.gap_of_point(n, E, [float(w) for w in X], max_iter=max_iter, init_l=init)
    ub = lp_ub(E, X, rows)
    # value at the symmetric seed lengths (exact TSP of the composite metric)
    sv = None
    if init is not None:
        li = np.asarray(init, float)
        li = li / (li @ np.array([float(w) for w in X]))
        d, _ = core.closure(n, E, li)
        sv, _ = core.tsp(d)
    return dict(ok=True, n=n, gap=g, ub=ub, seed_val=sv, l=[float(t) for t in l], E=E, x=[str(w) for w in X])


def lp_ub(E, X, rows):
    from scipy.optimize import linprog
    R = np.array(rows)
    m = len(E)
    x = np.array([float(w) for w in X])
    res = linprog(np.r_[np.zeros(m), -1.0], A_ub=np.hstack([-R, np.ones((len(R), 1))]), b_ub=np.zeros(len(R)),
                  A_eq=np.r_[x, 0.0][None, :], b_eq=[1.0], bounds=[(0, None)] * m + [(None, None)], method="highs")
    return -res.fun


def orbits_of(child, kind, perm):
    """orbit id per composite edge under the cyclic copy shift (valid for tri2 / k5 builds; pair2: Z2 swap
    needs perm to be an involution, so pair2 uses per-terminal orbits only as a lower bound):
    internal edge e of any copy -> orbit e; boundary edges grouped by parent offset class."""
    n, E, X, typ = build(child, kind, perm)
    ne = len(child["E"])
    k, PE = parent_edges(kind, perm)
    orb = []
    bi = 0
    for t in typ:
        if t[0] == "in":
            orb.append(t[2])
        else:
            i, ti, j, tj = PE[bi]
            bi += 1
            d = (j - i) % k
            if kind == "k5":
                orb.append(ne + min(d, k - d) - 1)
            elif kind == "tri2":
                orb.append(ne + (bi - 1) % 2)
            else:
                orb.append(ne + ti)
    return n, E, X, orb


def gap_sym(n, E, X, orb, init=None, max_iter=400, tol=1e-7, verbose=False):
    """Engine A restricted to orbit-invariant lengths. Equals the true gap when the orbits are those of an
    automorphism group of (support, x): OPT(l) is concave, so the group average of an optimal l is optimal."""
    from scipy.optimize import linprog
    no = max(orb) + 1
    O = np.zeros((len(E), no))
    for k, o in enumerate(orb):
        O[k, o] = 1
    x = np.array([float(w) for w in X])
    xo = x @ O
    lam = np.ones(no) / xo.sum() if init is None else np.asarray(init, float) / (np.asarray(init, float) @ xo)
    eid = {}
    for k, (u, v) in enumerate(E):
        eid[(u, v)] = k
        eid[(v, u)] = k
    rows = []
    best, lbest = 0.0, lam.copy()
    alpha, ub, ev = 0.5, np.inf, lam
    for it in range(max_iter):
        l = O @ ev
        d, nxt = core.closure(n, E, l)
        opt, tour = core.tsp(d)
        mult = np.zeros(len(E))
        for i in range(n):
            for (p, q) in core.path_edges(nxt, tour[i], tour[(i + 1) % n]):
                mult[eid[(p, q)]] += 1
        rows.append(mult @ O)
        if opt > best:
            best, lbest = opt, ev.copy()
        R = np.array(rows)
        res = linprog(np.r_[np.zeros(no), -1.0], A_ub=np.hstack([-R, np.ones((len(R), 1))]), b_ub=np.zeros(len(R)),
                      A_eq=np.r_[xo, 0.0][None, :], b_eq=[1.0], bounds=[(0, None)] * no + [(None, None)],
                      method="highs")
        ub = -res.fun
        lp = res.x[:no]
        if verbose:
            print(it, best, ub, flush=True)
        if ub - best < tol:
            break
        if len(rows) > 1 and rows[-1] @ lp >= ub - 1e-9:
            alpha = min(1.0, alpha * 1.5 + 0.1)
        else:
            alpha = max(0.3, alpha * 0.9)
        ev = alpha * lp + (1 - alpha) * lbest
    return best, ub, O @ lbest
