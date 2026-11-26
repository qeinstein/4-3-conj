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
