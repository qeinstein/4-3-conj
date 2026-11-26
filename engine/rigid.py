"""
Rigid-arm template engine (float search only).

Template: graph G on n0 vertices, edge list E, x values; RIGID = set of edge indices with x_e = 1 that are
subdivided into arbitrarily long paths ("arms").  In the limit of long arms an arm costs
   len_e   if traversed an odd number of times (once),
   2 len_e otherwise (covered from both ends / walked out and back; in the limit this also connects its ends).
Non-rigid edges cost len_f * multiplicity (multiplicity in {0,1,2}).

gap_inf(template) = max_{len >= 0, x.len = 1} min_{H} cost(H), H = parity-feasible connected structure.
Separation is a small MILP (HiGHS) with lazy connectivity cuts.
"""
import numpy as np
from scipy.optimize import linprog, milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix


def _components(n0, pairs):
    p = list(range(n0))

    def f(a):
        while p[a] != a:
            p[a] = p[p[a]]
            a = p[a]
        return a
    for a, b in pairs:
        ra, rb = f(a), f(b)
        if ra != rb:
            p[ra] = rb
    comps = {}
    for v in range(n0):
        comps.setdefault(f(v), []).append(v)
    return list(comps.values())


class Template:
    def __init__(self, n0, E, x, rigid):
        self.n0, self.E, self.x = n0, list(E), np.asarray(x, float)
        self.rigid = set(rigid)
        self.R = [i for i in range(len(E)) if i in self.rigid]
        self.N = [i for i in range(len(E)) if i not in self.rigid]
        self.cuts = []  # list of sets of non-rigid edge indices (connectivity cuts), persistent across calls

    def min_tour(self, ln):
        """min cost structure for lengths ln. returns (cost, o (dict rigid->0/1), y (dict nonrigid->mult))"""
        E, R, N, n0 = self.E, self.R, self.N, self.n0
        nR, nN = len(R), len(N)
        # variable layout: o (nR) | y (nN) | u (nN) | k (n0)
        nv = nR + 2 * nN + n0
        io = {e: i for i, e in enumerate(R)}
        iy = {e: nR + i for i, e in enumerate(N)}
        iu = {e: nR + nN + i for i, e in enumerate(N)}
        ik = lambda v: nR + 2 * nN + v  # noqa: E731
        c = np.zeros(nv)
        const = 0.0
        for e in R:
            const += 2 * ln[e]
            c[io[e]] = -ln[e]
        for f in N:
            c[iy[f]] = ln[f]
            c[iu[f]] = 1e-9  # tiny tie-break
        lb = np.zeros(nv)
        ub = np.zeros(nv)
        ub[:nR] = 1
        ub[nR:nR + nN] = 2
        ub[nR + nN:nR + 2 * nN] = 1
        ub[nR + 2 * nN:] = 3
        integrality = np.ones(nv)
        while True:
            rows, lo, hi = [], [], []
            A = lil_matrix((n0 + nN + len(self.cuts), nv))
            r = 0
            for v in range(n0):
                for ei, (a, b) in enumerate(E):
                    if a == v or b == v:
                        if ei in io:
                            A[r, io[ei]] += 1
                        else:
                            A[r, iy[ei]] += 1
                A[r, ik(v)] = -2
                lo.append(0); hi.append(0); r += 1
            for f in N:  # u_f <= y_f
                A[r, iu[f]] = 1
                A[r, iy[f]] = -1
                lo.append(-np.inf); hi.append(0); r += 1
            for cut in self.cuts:
                for f in cut:
                    A[r, iu[f]] = 1
                lo.append(1); hi.append(np.inf); r += 1
            res = milp(c, constraints=LinearConstraint(A.tocsr(), lo, hi), integrality=integrality,
                       bounds=Bounds(lb, ub))
            if res.status != 0:
                raise RuntimeError("milp failed: " + str(res.message))
            sol = np.rint(res.x).astype(int)
            pairs = [E[e] for e in R] + [E[f] for f in N if sol[iy[f]] >= 1]
            comps = _components(n0, pairs)
            if len(comps) == 1:
                o = {e: int(sol[io[e]]) for e in R}
                y = {f: int(sol[iy[f]]) for f in N}
                cost = sum(ln[e] * (2 - o[e]) for e in R) + sum(ln[f] * y[f] for f in N)
                return cost, o, y
            for comp in comps:
                S = set(comp)
                cut = frozenset(f for f in N if (E[f][0] in S) != (E[f][1] in S))
                if not cut:
                    raise RuntimeError("template disconnected")
                if cut not in self.cuts:
                    self.cuts.append(cut)

    def row(self, o, y):
        r = np.zeros(len(self.E))
        for e, v in o.items():
            r[e] = 2 - v
        for f, v in y.items():
            r[f] = v
        return r

    def gap(self, max_iter=500, tol=1e-7, verbose=False, init=None, min_frac_share=0.0):
        m = len(self.E)
        ln = np.ones(m) / self.x.sum() if init is None else np.asarray(init, float)
        fr = np.array([0.0 if i in self.rigid else self.x[i] for i in range(m)])
        if min_frac_share > 0 and init is None:
            # feasible start: put exactly the required share on fractional edges, uniformly
            ar = np.array([self.x[i] if i in self.rigid else 0.0 for i in range(m)])
            ln = np.where(fr > 0, min_frac_share / max(fr.sum(), 1e-12), (1 - min_frac_share) / max(ar.sum(), 1e-12))
            if ar.sum() == 0:
                ln = np.where(fr > 0, 1.0 / fr.sum(), 0.0)
        rows = []
        best, bestl, ub = 0.0, None, np.inf
        for it in range(max_iter):
            cost, o, y = self.min_tour(ln)
            feasible = (min_frac_share <= 0) or (fr @ ln >= min_frac_share - 1e-7)
            if feasible and cost > best:
                best, bestl = cost, ln.copy()
            rows.append(self.row(o, y))
            Rm = np.array(rows)
            Aub = np.hstack([-Rm, np.ones((len(rows), 1))])
            bub = np.zeros(len(rows))
            if min_frac_share > 0:
                fr = np.array([0.0 if i in self.rigid else self.x[i] for i in range(m)])
                Aub = np.vstack([Aub, np.r_[-fr, 0.0][None, :]])
                bub = np.r_[bub, -min_frac_share]
            res = linprog(np.r_[np.zeros(m), -1.0], A_ub=Aub, b_ub=bub,
                          A_eq=np.r_[self.x, 0.0][None, :], b_eq=[1.0],
                          bounds=[(0, None)] * m + [(None, None)], method="highs")
            ub = -res.fun
            ln = res.x[:m]
            if verbose:
                print(f"  it {it} lb {best:.6f} ub {ub:.6f}")
            if ub - best < tol:
                break
        return best, ub, bestl


def from_cubic_matching(n0, E, M, theta=None):
    """cubic template, M = perfect matching (edge indices, rigid, x=1), rest x = theta (default 1/2)."""
    x = [1.0 if i in M else (0.5 if theta is None else theta[i]) for i in range(len(E))]
    return Template(n0, E, x, M)


def sep_on_template(t, ln, fixed_one=True, max_iter=200):
    """min ln.x over SEP points supported on the template (rigid edges forced to 1). returns (value, x)."""
    import core
    E, n0, m = t.E, t.n0, len(t.E)
    Aeq = np.zeros((n0, m))
    for i, (a, b) in enumerate(E):
        Aeq[a, i] += 1
        Aeq[b, i] += 1
    bounds = [(1, 1) if (fixed_one and i in t.rigid) else (0, 1) for i in range(m)]
    cuts = []
    for _ in range(max_iter):
        res = linprog(ln, A_ub=np.array(cuts) if cuts else None, b_ub=-2 * np.ones(len(cuts)) if cuts else None,
                      A_eq=Aeq, b_eq=2 * np.ones(n0), bounds=bounds, method="highs")
        if res.status != 0:
            return None, None
        x = res.x
        X = np.zeros((n0, n0))
        for i, (a, b) in enumerate(E):
            X[a, b] += x[i]
            X[b, a] += x[i]
        val, side = core.mincut_float(n0, X)
        if val >= 2 - 1e-9:
            return res.fun, x
        S = set(side)
        cuts.append(np.array([-1.0 if (a in S) != (b in S) else 0.0 for (a, b) in E]))
    raise RuntimeError("sep_on_template no convergence")


def refine(t, rounds=10, verbose=False):
    """alternate: lengths <- worst case for x ; x <- SEP-optimal for lengths. returns (gap, x, ln)."""
    best = (0, None, None)
    for r in range(rounds):
        lb, ub, ln = t.gap()
        cost, _, _ = t.min_tour(ln)
        val, x = sep_on_template(t, ln)
        g = cost / val
        if verbose:
            print(f"  round {r}: gap(fixed x) {lb:.6f}  after x-reopt {g:.6f}")
        if g > best[0] + 1e-9:
            best = (g, x.copy(), ln.copy())
        if g <= lb + 1e-9:
            break
        keep = [i for i in range(len(t.E)) if x[i] > 1e-9]
        newrig = {j for j, i in enumerate(keep) if i in t.rigid}
        t = Template(t.n0, [t.E[i] for i in keep], [x[i] for i in keep], newrig)
    return best
