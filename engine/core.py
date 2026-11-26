"""
Search engine core (floating point; NEVER used for verification -- see gate/verify.py).

- tsp(cmat)                 exact TSP via C Held-Karp on integer-scaled costs (n <= ~20)
- sep(cmat)                 subtour LP value + x via cutting planes (HiGHS)
- gap_of_point(n, E, x)     engine A: worst-case lengths l on support graph for fixed SEP point x
                            max min_H l(H) s.t. l.x = 1, l >= 0, H = connected spanning Eulerian
                            multigraph of the support graph (= shortcut tours), by row generation.
- closure(n, E, l)          shortest-path metric of (G, l)
"""
import ctypes
import os
import subprocess
from fractions import Fraction

import numpy as np
from scipy.optimize import linprog

HERE = os.path.dirname(os.path.abspath(__file__))
_lib = None


def _load():
    global _lib
    if _lib is None:
        so = os.path.join(HERE, "libhk.so")
        src = os.path.join(HERE, "hk.c")
        if not os.path.exists(so) or os.path.getmtime(so) < os.path.getmtime(src):
            subprocess.check_call(["gcc", "-O3", "-march=native", "-shared", "-fPIC", "-o", so, src])
        _lib = ctypes.CDLL(so)
        _lib.hk.restype = ctypes.c_int64
        _lib.hk.argtypes = [ctypes.c_int, ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int)]
    return _lib


def tsp_int(cint):
    """Exact TSP for integer matrix (numpy int64). Returns (opt, tour list)."""
    lib = _load()
    n = cint.shape[0]
    a = np.ascontiguousarray(cint, dtype=np.int64)
    tour = (ctypes.c_int * n)()
    v = lib.hk(n, a.ctypes.data_as(ctypes.POINTER(ctypes.c_int64)), tour)
    if v < 0:
        raise MemoryError("hk alloc failed")
    return int(v), list(tour)


def tsp(cmat, scale=10 ** 7):
    c = np.asarray(cmat, dtype=float)
    if c.shape[0] > 19:
        import concorde
        sc = min(scale, int(2 ** 30 / max(1e-12, c.max())))
        ci = np.rint(c * sc).astype(np.int64)
        v, t, _ = concorde.solve(ci)
    else:
        ci = np.rint(c * scale).astype(np.int64)
        v, t = tsp_int(ci)
    n = len(t)
    true = sum(c[t[i], t[(i + 1) % n]] for i in range(n))
    return true, t


def closure(n, E, l):
    """Shortest-path metric of (G,l) via Dijkstra; returns (d, pred) with pred[s, v] = predecessor of v
    on a shortest s-v path (a genuine tree per source, robust to zero lengths)."""
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import shortest_path
    rows = [u for u, v in E] + [v for u, v in E]
    cols = [v for u, v in E] + [u for u, v in E]
    w = np.maximum(np.asarray(l, float), 1e-12)
    W = csr_matrix((np.r_[w, w], (rows, cols)), shape=(n, n))
    d, pred = shortest_path(W, method="D", directed=False, return_predecessors=True)
    return d, pred


def path_edges(pred, u, v):
    """edges of the stored shortest u-v path"""
    out = []
    while v != u:
        p = int(pred[u, v])
        if p < 0:
            raise ValueError("disconnected")
        out.append((p, v))
        v = p
    return out


def mincut_float(n, w):
    """Stoer-Wagner on float matrix. returns (value, side list)."""
    w = w.copy()
    groups = [[i] for i in range(n)]
    active = list(range(n))
    best, side = np.inf, None
    while len(active) > 1:
        act = np.array(active)
        a0 = active[0]
        conn = w[a0, act].copy()
        used = np.zeros(len(act), bool)
        used[0] = True
        order = [0]
        for _ in range(len(act) - 1):
            cand = np.where(used, -np.inf, conn)
            k = int(np.argmax(cand))
            used[k] = True
            order.append(k)
            last_val = conn[k]
            conn += w[act[k], act]
        s, t = act[order[-2]], act[order[-1]]
        if last_val < best:
            best, side = last_val, list(groups[t])
        groups[s] += groups[t]
        w[s, :] += w[t, :]
        w[:, s] += w[:, t]
        w[s, s] = 0
        active.remove(t)
    return best, side


def sep(cmat, max_iter=500):
    """Subtour LP: returns (value, x matrix)."""
    c = np.asarray(cmat, float)
    n = c.shape[0]
    iu = np.triu_indices(n, 1)
    m = len(iu[0])
    cost = c[iu]
    eidx = {(int(a), int(b)): k for k, (a, b) in enumerate(zip(*iu))}
    Aeq = np.zeros((n, m))
    for k, (a, b) in enumerate(zip(*iu)):
        Aeq[a, k] = 1
        Aeq[b, k] = 1
    beq = np.full(n, 2.0)
    cuts = []
    for _ in range(max_iter):
        Aub = np.array(cuts) if cuts else None
        bub = np.full(len(cuts), -2.0) if cuts else None
        r = linprog(cost, A_ub=Aub, b_ub=bub, A_eq=Aeq, b_eq=beq, bounds=(0, 1), method="highs")
        xv = r.x
        X = np.zeros((n, n))
        X[iu] = xv
        X = X + X.T
        val, side = mincut_float(n, X)
        if val >= 2 - 1e-9:
            return r.fun, X
        S = set(side)
        row = np.zeros(m)
        for (a, b), k in eidx.items():
            if (a in S) != (b in S):
                row[k] = -1
        cuts.append(row)
    raise RuntimeError("sep did not converge")


def gap_of_point(n, E, x, max_iter=2000, tol=1e-9, verbose=False, init_tours=None, init_l=None):
    """Engine A. E: list of edges (u,v) = support of x, x: list of floats.
    Returns (gap, lengths l (normalized l.x=1), list of multigraph rows)."""
    m = len(E)
    x = np.asarray(x, float)
    rows = []  # each row: multiplicity vector over E (connected Eulerian spanning multigraph)

    def tour_to_row(tour, nxt):
        mult = np.zeros(m)
        eid = {}
        for k, (u, v) in enumerate(E):
            eid[(u, v)] = k
            eid[(v, u)] = k
        for i in range(n):
            a, b = tour[i], tour[(i + 1) % n]
            for (p, q) in path_edges(nxt, a, b):
                mult[eid[(p, q)]] += 1
        return mult

    # initial lengths: all equal (or given)
    l = np.ones(m) / x.sum() if init_l is None else np.asarray(init_l, float) / float(np.asarray(init_l) @ x)
    best_lb, l_best = 0.0, l.copy()
    alpha = 0.5          # in-out stabilisation: separate at alpha*l_LP + (1-alpha)*l_best
    ub = np.inf
    l_eval = l
    for it in range(max_iter):
        d, nxt = closure(n, E, l_eval)
        opt, tour = tsp(d)
        row = tour_to_row(tour, nxt)
        rows.append(row)
        if opt > best_lb:
            best_lb, l_best = opt, l_eval.copy()
        R = np.array(rows)
        Aub = np.hstack([-R, np.ones((len(rows), 1))])
        bub = np.zeros(len(rows))
        Aeq = np.hstack([x, [0.0]])[None, :]
        res = linprog(np.r_[np.zeros(m), -1.0], A_ub=Aub, b_ub=bub, A_eq=Aeq, b_eq=[1.0],
                      bounds=[(0, None)] * m + [(None, None)], method="highs")
        ub = -res.fun
        l_lp = res.x[:m]
        if verbose:
            print(f"  it {it}: lb {best_lb:.6f} ub {ub:.6f}", flush=True)
        if ub - best_lb < tol:
            break
        # if the last cut did not separate the previous LP point, move toward the LP point (mis-pricing guard)
        if len(rows) > 1 and row @ l_lp >= ub - 1e-9:
            alpha = min(1.0, alpha * 1.5 + 0.1)
        else:
            alpha = max(0.3, alpha * 0.9)
        l_eval = alpha * l_lp + (1 - alpha) * l_best
    return best_lb, l_best, rows


def to_cert(n, E, x_frac, l_int):
    """Build an exact certificate from integer edge lengths and rational x (Fractions)."""
    INF = None
    d = [[0 if i == j else INF for j in range(n)] for i in range(n)]
    for (u, v), w in zip(E, l_int):
        w = int(w)
        if d[u][v] is None or w < d[u][v]:
            d[u][v] = d[v][u] = w
    for k in range(n):
        for i in range(n):
            if d[i][k] is None:
                continue
            for j in range(n):
                if d[k][j] is None:
                    continue
                s = d[i][k] + d[k][j]
                if d[i][j] is None or s < d[i][j]:
                    d[i][j] = s
    xl = [[int(u), int(v), str(Fraction(xv))] for (u, v), xv in zip(E, x_frac) if Fraction(xv) != 0]
    return {"n": n, "cost": d, "x": xl}
