"""Helpers: primitivity test, SEP vertex generation with a forced s-t edge."""
import os
import sys
import itertools
import numpy as np
from scipy.optimize import linprog
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', '..', 'engine'))
import core  # noqa: E402


def _comps(n, E):
    p = list(range(n))

    def f(a):
        while p[a] != a:
            p[a] = p[p[a]]; a = p[a]
        return a
    for a, b in E:
        p[f(a)] = f(b)
    return len({f(v) for v in range(n)}), f


def is_primitive(n, E, x, tol=1e-7):
    """SEP point (closed, incl. the s-t edge). False if some nontrivial cut consists of exactly two x=1 edges
    (then the point is a series substitution of a smaller 2-terminal gadget).  Degree-2 vertices of x=1 paths are
    suppressed first (arm subdivision is not structure)."""
    ones = [i for i, v in enumerate(x) if v > 1 - tol]
    # side sizes after removing two x=1 edges; count only 'real' vertices (not interior of x=1 paths)
    deg1 = np.zeros(n, int)
    for i in ones:
        a, b = E[i]; deg1[a] += 1; deg1[b] += 1
    real = [v for v in range(n) if deg1[v] < 2]
    for i, j in itertools.combinations(ones, 2):
        E2 = [e for k, e in enumerate(E) if k not in (i, j)]
        nc, f = _comps(n, E2)
        if nc < 2:
            continue
        side = {v for v in range(n) if f(v) == f(E[i][0])}
        r1 = sum(1 for v in real if v in side)
        r2 = len(real) - r1
        if r1 >= 2 and r2 >= 2:
            return False
    return True


def sep_vertex(C, max_iter=400):
    """SEP vertex minimising C (dual simplex => basic). returns (E, x) with x snapped to small denominators."""
    n = C.shape[0]
    iu = np.triu_indices(n, 1)
    m = len(iu[0])
    cost = C[iu]
    Aeq = np.zeros((n, m))
    for k, (a, b) in enumerate(zip(*iu)):
        Aeq[a, k] = 1; Aeq[b, k] = 1
    cuts = []
    for _ in range(max_iter):
        r = linprog(cost, A_ub=np.array(cuts) if cuts else None, b_ub=np.full(len(cuts), -2.0) if cuts else None,
                    A_eq=Aeq, b_eq=np.full(n, 2.0), bounds=(0, 1), method='highs-ds')
        X = np.zeros((n, n)); X[iu] = r.x; X = X + X.T
        val, side = core.mincut_float(n, X)
        if val >= 2 - 1e-9:
            break
        S = set(side)
        cuts.append(np.array([-1.0 if ((a in S) != (b in S)) else 0.0 for a, b in zip(*iu)]))
    else:
        raise RuntimeError('sep')
    E, x = [], []
    for k, (a, b) in enumerate(zip(*iu)):
        v = r.x[k]
        if v > 1e-7:
            # snap to denominator <= 60
            best = min(((round(v * d) / d, d) for d in range(1, 61)), key=lambda t: abs(t[0] - v) + 1e-12 * t[1])
            E.append((int(a), int(b))); x.append(best[0] if abs(best[0] - v) < 1e-6 else float(v))
    return E, x


def read_templates(path):
    for line in open(path):
        if line.startswith('#') or not line.strip():
            continue
        a, b, c = line.split(';')
        n0 = int(a)
        E = [tuple(map(int, e.split('-'))) for e in b.split()]
        M = set(map(int, c.split()))
        x = [1.0 if i in M else 0.5 for i in range(len(E))]
        yield n0, E, x


def series_cuts(g, tol=1e-7):
    """Nontrivial s-t cuts of x-value <= 1 in the gadget (series decompositions).  Nontrivial = both sides contain
    >= 2 'real' non-terminal vertices (not interior vertices of x=1 paths).  Returns list of sides (vertex sets)."""
    n, E, x, s, t = g.n, g.E, g.x, g.s, g.t
    deg1 = np.zeros(n, int)
    for (a, b), v in zip(E, x):
        if v > 1 - tol:
            deg1[a] += 1; deg1[b] += 1
    real = np.array([(deg1[v] < 2 and v not in (s, t)) for v in range(n)])
    others = [v for v in range(n) if v not in (s, t)]
    k = len(others)
    masks = np.arange(1 << k, dtype=np.int64)
    side = np.zeros((1 << k, n), bool)
    for i, v in enumerate(others):
        side[:, v] = (masks >> i) & 1
    side[:, s] = True
    val = np.zeros(1 << k)
    for (a, b), v in zip(E, x):
        val += v * (side[:, a] != side[:, b])
    rs = (side & real).sum(1)
    rt = real.sum() - rs
    hit = np.where((val <= 1 + tol) & (rs >= 2) & (rt >= 2))[0]
    return [set(np.where(side[h])[0].tolist()) for h in hit[:5]]


def interior_mask(g, tol=1e-7):
    """1 for fractional edges crossing NO s-t cut of x-value 1 (incl. delta(s), delta(t)); such cuts are series
    joints, length on them is the (on-line) path corner."""
    n, E, x, s, t = g.n, g.E, g.x, g.s, g.t
    others = [v for v in range(n) if v not in (s, t)]
    k = len(others)
    masks = np.arange(1 << k, dtype=np.int64)
    side = np.zeros((1 << k, n), bool)
    for i, v in enumerate(others):
        side[:, v] = (masks >> i) & 1
    side[:, s] = True
    cr = np.zeros((1 << k, len(E)), bool)
    val = np.zeros(1 << k)
    for j, ((a, b), v) in enumerate(zip(E, x)):
        cr[:, j] = side[:, a] != side[:, b]
        val += v * cr[:, j]
    narrow = cr[val <= 1 + tol].any(0)
    return np.array([0.0 if (narrow[j] or x[j] > 1 - tol) else 1.0 for j in range(len(E))])
