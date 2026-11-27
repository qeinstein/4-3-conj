"""Fast exact rigid-arm law evaluation for 2-terminal gadgets (gadget hunt).

Gadget: vertex set range(n), support E, values x (path-LP point: deg(s)=deg(t)=1), rigid = set of edge indices
(x=1 edges stretched to infinitely long arms), terminals s,t.
Oracles (joracle.c, exact, T-join enumeration over the cycle space + Kruskal):
  P  = cheapest connected structure with s,t odd, others even  (Hamiltonian s-t pass)
  T  = cheapest connected even structure                       (closed tour)
  T2 = cheapest even structure whose components each contain s or t.
Generic concave objective  f(l) = a.(P,T,T2) + mu * min(0, b.(P,T,T2) - beta)   with x.l = 1, l >= 0,
maximised by row generation (exact oracles => lb = true value at an l, ub = LP bound).
"""
import ctypes
import os
import numpy as np
from scipy.optimize import linprog

HERE = os.path.dirname(os.path.abspath(__file__))
_lib = ctypes.CDLL(os.path.join(HERE, 'libjoracle.so'))
_lib.joracle.restype = ctypes.c_double
_P = ctypes.POINTER
_lib.joracle.argtypes = [ctypes.c_int, ctypes.c_int, _P(ctypes.c_int), _P(ctypes.c_int), _P(ctypes.c_double),
                         ctypes.c_uint64, ctypes.c_uint64, ctypes.c_int, _P(ctypes.c_uint64), ctypes.c_int,
                         ctypes.c_int, ctypes.c_int, _P(ctypes.c_int), _P(ctypes.c_int)]


class Gadget:
    def __init__(self, n, E, x, rigid, s, t):
        self.n, self.E, self.x = n, [tuple(map(int, e)) for e in E], np.asarray(x, float)
        self.rigid = set(rigid)
        self.s, self.t = int(s), int(t)
        m = self.m = len(E)
        assert m <= 64
        self.eu = (ctypes.c_int * m)(*[a for a, b in self.E])
        self.ev = (ctypes.c_int * m)(*[b for a, b in self.E])
        self.rmask = sum(1 << e for e in self.rigid)
        # spanning tree (BFS) and fundamental cycles
        adj = {v: [] for v in range(n)}
        for i, (a, b) in enumerate(self.E):
            adj[a].append((b, i)); adj[b].append((a, i))
        par = {0: (None, None)}
        q = [0]
        for v in q:
            for w, i in adj[v]:
                if w not in par:
                    par[w] = (v, i); q.append(w)
        if len(par) != n:
            raise ValueError('disconnected support')
        tree = {par[v][1] for v in par if par[v][1] is not None}

        def path_mask(u, v):
            # tree path u-v as edge mask
            anc_u = []
            a = u
            while a is not None:
                anc_u.append(a); a = par[a][0]
            depth = {a: k for k, a in enumerate(anc_u)}
            mask = 0
            b = v
            while b not in depth:
                mask ^= 1 << par[b][1]; b = par[b][0]
            a = u
            while a != b:
                mask ^= 1 << par[a][1]; a = par[a][0]
            return mask
        basis = []
        for i, (a, b) in enumerate(self.E):
            if i not in tree:
                basis.append(path_mask(a, b) | (1 << i))
        self.c = len(basis)
        self.basis = (ctypes.c_uint64 * max(1, self.c))(*basis)
        self.J0P = path_mask(self.s, self.t)
        self.mult = (ctypes.c_int * m)()

    def oracle(self, l, mode):
        l = np.ascontiguousarray(l, dtype=float)
        order = (ctypes.c_int * self.m)(*np.argsort(l, kind='stable').tolist())
        lp = l.ctypes.data_as(_P(ctypes.c_double))
        J0 = self.J0P if mode == 'P' else 0
        z = 1 if mode == 'T2' else 0
        v = _lib.joracle(self.n, self.m, self.eu, self.ev, lp, self.rmask, J0, self.c, self.basis, z,
                         self.s, self.t, order, self.mult)
        return v, np.array(self.mult[:], dtype=float)

    def values(self, l):
        return {k: self.oracle(l, k) for k in ('P', 'T', 'T2')}

    def maximize(self, a=(2, 1, 0), b=None, beta=0.0, mu=0.0, max_iter=400, tol=1e-7, init=None, share=0.0, floor=0.0, share_mask=None):
        """max_l a.(P,T,T2) + mu*min(0, b.(P,T,T2) - beta), x.l = 1, sum_{non-rigid} x_f l_f >= share.
        Returns (lb, ub, l_best, vals_best)."""
        a = np.asarray(a, float)
        bvec = np.zeros(3) if b is None else np.asarray(b, float)
        keys = ('P', 'T', 'T2')
        need = [k for i, k in enumerate(keys) if a[i] != 0 or (mu and bvec[i] != 0)]
        m = self.m
        rows = {k: [] for k in keys}
        fr = np.array([0.0 if e in self.rigid else 1.0 for e in range(m)]) * self.x
        if share_mask is not None:
            fr = np.asarray(share_mask, float) * self.x
        ln = np.ones(m) if init is None else np.asarray(init, float)
        ln = ln / (self.x @ ln)
        if share > 0 and fr @ ln < share - 1e-9:
            ln = ln + fr * (1.0 if fr.sum() == 0 else 1e3)
            ln = ln / (self.x @ ln)
        if floor > 0:
            ln = floor / self.x.sum() + (1 - floor) * ln
        best, bl, bv = -np.inf, None, None
        ub = np.inf
        lq = ln
        for it in range(max_iter):
            vals = {}
            for k in need:
                v, r = self.oracle(lq, k)
                vals[k] = v
                rows[k].append(r)
            V = np.array([vals.get(k, 0.0) for k in keys])
            f = a @ V + (mu * min(0.0, bvec @ V - beta) if mu else 0.0)
            if f > best:
                best, bl, bv = f, lq.copy(), V
            # LP: vars l (m), p, t, t2, u ; maximise a.(p,t,t2) + mu u
            nv = m + 4
            A, bb = [], []
            for i, k in enumerate(keys):
                for r in rows[k]:
                    row = np.zeros(nv); row[:m] = -r; row[m + i] = 1; A.append(row); bb.append(0.0)
            if mu:
                row = np.zeros(nv); row[m + 3] = 1; row[m:m + 3] = -bvec; A.append(row); bb.append(-beta)
            if share > 0:
                row = np.zeros(nv); row[:m] = -fr; A.append(row); bb.append(-share)
            cobj = np.zeros(nv); cobj[m:m + 3] = -a; cobj[m + 3] = -mu
            bnds = [(floor / self.x.sum(), None)] * m + [(None if k in need else 0, None if k in need else 0) for k in keys] + \
                   [(None, 0) if mu else (0, 0)]
            # bound the unused / initial vars to keep the LP bounded
            for i, k in enumerate(keys):
                if k in need:
                    bnds[m + i] = (0, 10.0)
            res = linprog(cobj, A_ub=np.array(A), b_ub=bb, A_eq=np.r_[self.x, np.zeros(4)][None, :], b_eq=[1.0],
                          bounds=bnds, method='highs')
            if res.status != 0:
                raise RuntimeError('lp ' + res.message)
            ub = -res.fun
            ln = res.x[:m]
            if ub - best < tol:
                break
            lq = 0.5 * ln + 0.5 * bl if it % 5 != 4 else ln
        return best, ub, bl, dict(zip(keys, bv))


def gadget_from_sep(n, E, x, k, tol=1e-7):
    """SEP point (n,E,x) and index k of an x=1 edge -> Gadget with s,t its ends, other x=1 edges rigid."""
    E2 = [e for i, e in enumerate(E) if i != k]
    x2 = [v for i, v in enumerate(x) if i != k]
    rig = {i for i, v in enumerate(x2) if v > 1 - tol}
    return Gadget(n, E2, x2, rig, E[k][0], E[k][1])


def standard_scores(g, quick=False):
    """dict of law values: law2p = max 2P+T, law2 = max 2P+T2, Pmax = max P, PT1 = max P s.t. T>=1,
    fr(p0) = max 2P+T s.t. P >= p0 (penalty mu=20), fr2(p0) same with T2."""
    out = {}
    lb, ub, l, v = g.maximize(a=(2, 1, 0)); out['law2p'] = (lb, ub)
    lb, ub, l, v = g.maximize(a=(2, 0, 1)); out['law2'] = (lb, ub)
    if quick:
        return out
    lb, ub, l, v = g.maximize(a=(1, 0, 0)); out['Pmax'] = (lb, ub)
    lb, ub, l, v = g.maximize(a=(1, 0, 0), b=(0, 1, 0), beta=1.0, mu=20.0); out['PT1'] = (lb, ub)
    for p0 in (1.15, 1.3):
        lb, ub, l, v = g.maximize(a=(2, 1, 0), b=(1, 0, 0), beta=p0, mu=20.0); out[f'fr{p0}'] = (lb, ub)
    return out
