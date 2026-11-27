"""Exact rigid-arm 4-port gluing engine using libporacle4.so.

Glues two 4-terminal pieces A and B across 4 port edges (A.terms[i] -- B.terms[perm[i]])
of weights port_x[0..3] (rigid if port_x[i] == 1).
Computes exact rigid-limit gap of A +_perm B by row generation over all valid glued tours.
"""
import ctypes
import itertools
import os
import sys
from fractions import Fraction
import numpy as np
from scipy.optimize import linprog

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'engine'))
import core  # noqa: E402

_lib = ctypes.CDLL(os.path.join(HERE, 'libporacle4.so'))
_lib.poracle4.restype = ctypes.c_double
_P = ctypes.POINTER
_lib.poracle4.argtypes = [
    ctypes.c_int, ctypes.c_int, _P(ctypes.c_int), _P(ctypes.c_int), _P(ctypes.c_double),
    ctypes.c_uint64, ctypes.c_uint64, ctypes.c_int, _P(ctypes.c_uint64),
    _P(ctypes.c_int), ctypes.c_int, ctypes.c_int, _P(ctypes.c_int),
    _P(ctypes.c_int), _P(ctypes.c_int)
]


def _all_partitions(elems):
    """Yield all partitions of list elems as tuples of bitmasks (over elems indices 0..3)."""
    if not elems:
        yield ()
        return
    first = elems[0]
    for p in _all_partitions(elems[1:]):
        for i in range(len(p)):
            yield p[:i] + (p[i] | (1 << first),) + p[i + 1:]
        yield ((1 << first),) + p


def _join_is_full(p1, p2, full_mask):
    """Check if join of partitions p1 and p2 of A_act is the single block full_mask."""
    blocks = list(p1) + list(p2)
    cur = blocks[0]
    changed = True
    while changed:
        changed = False
        for b in blocks:
            if (cur & b) and (cur | b) != cur:
                cur |= b
                changed = True
    return cur == full_mask


def _precompute_gluing_table():
    """For each valid (O_mask, A_mask), list all minimal compatible (sig_A, sig_B) pairs."""
    table = []
    for A_mask in range(1, 16):
        elems = [i for i in range(4) if A_mask >> i & 1]
        parts = list(_all_partitions(elems))
        # partial order: p <= q (p refines q) iff every block of p is subset of some block of q
        def refines(p, q):
            return all(any((bp & bq) == bp for bq in q) for bp in p)

        compat = []
        for p1 in parts:
            for p2 in parts:
                if _join_is_full(p1, p2, A_mask):
                    compat.append((p1, p2))
        # Keep only minimal pairs (p1, p2) under refinement (smaller blocks = strictly looser constraint)
        minimal = []
        for p1, p2 in compat:
            dominated = False
            for q1, q2 in compat:
                if (q1, q2) != (p1, p2) and refines(q1, p1) and refines(q2, p2):
                    dominated = True
                    break
            if not dominated:
                minimal.append((p1, p2))

        for O_mask in range(16):
            if (O_mask & ~A_mask) or bin(O_mask).count('1') % 2 == 1:
                continue
            table.append((O_mask, A_mask, minimal))
    return table


GLUE_TABLE = _precompute_gluing_table()


class Piece4:
    def __init__(self, n, E, x, terms, tol=1e-7):
        self.n = int(n)
        self.E = [tuple(map(int, e)) for e in E]
        self.x = np.asarray(x, float)
        self.terms = [int(t) for t in terms]
        self.m = len(self.E)
        assert self.m <= 64 and self.n <= 14
        self.rigid = {i for i, v in enumerate(self.x) if v > 1.0 - tol}
        self.rmask = sum(1 << i for i in self.rigid)
        self.eu = (ctypes.c_int * self.m)(*[a for a, b in self.E])
        self.ev = (ctypes.c_int * self.m)(*[b for a, b in self.E])
        self.c_terms = (ctypes.c_int * 4)(*self.terms)
        self.mult = (ctypes.c_int * self.m)()

        # Cycle basis and connected components (for T-join J0 feasibility)
        adj = [[] for _ in range(self.n)]
        for ei, (a, b) in enumerate(self.E):
            adj[a].append((b, ei))
            adj[b].append((a, ei))
        comp_id = [-1] * self.n
        par = {}
        tree = set()
        cid = 0
        for s in range(self.n):
            if comp_id[s] != -1:
                continue
            comp_id[s] = cid
            par[s] = (None, None)
            q = [s]
            for v in q:
                for w, ei in adj[v]:
                    if comp_id[w] == -1:
                        comp_id[w] = cid
                        par[w] = (v, ei)
                        tree.add(ei)
                        q.append(w)
            cid += 1
        self.comp_id = comp_id

        def path_mask(u, v):
            anc_u = []
            a = u
            while a is not None:
                anc_u.append(a)
                a = par[a][0]
            depth = {a: k for k, a in enumerate(anc_u)}
            mask = 0
            b = v
            while b not in depth:
                mask ^= 1 << par[b][1]
                b = par[b][0]
            a = u
            while a != b:
                mask ^= 1 << par[a][1]
                a = par[a][0]
            return mask

        basis = [path_mask(a, b) | (1 << ei) for ei, (a, b) in enumerate(self.E) if ei not in tree]
        self.c = len(basis)
        self.basis = (ctypes.c_uint64 * max(1, self.c))(*basis)

        # J0 for each of the 8 even O_masks
        self.J0 = {}
        for O_mask in range(16):
            if bin(O_mask).count('1') % 2 == 1:
                continue
            by_comp = {}
            for ti in range(4):
                if O_mask >> ti & 1:
                    by_comp.setdefault(comp_id[self.terms[ti]], []).append(self.terms[ti])
            if any(len(vs) % 2 == 1 for vs in by_comp.values()):
                self.J0[O_mask] = None
            else:
                j0 = 0
                for vs in by_comp.values():
                    for i in range(0, len(vs), 2):
                        j0 ^= path_mask(vs[i], vs[i + 1])
                self.J0[O_mask] = j0

        # Unique (O_mask, A_mask, sigma) queries needed
        self.all_queries = set()
        for O_mask, A_mask, pairs in GLUE_TABLE:
            for p1, p2 in pairs:
                self.all_queries.add((O_mask, A_mask, p1))
                self.all_queries.add((O_mask, A_mask, p2))

    def eval_all(self, l):
        """Return dict (O_mask, A_mask, sigma) -> (cost, mult_array)."""
        l = np.ascontiguousarray(l, dtype=float)
        order = (ctypes.c_int * self.m)(*np.argsort(l, kind='stable').tolist())
        lp = l.ctypes.data_as(_P(ctypes.c_double))
        out = {}
        for (O_mask, A_mask, sigma) in self.all_queries:
            j0 = self.J0[O_mask]
            if j0 is None:
                continue
            nb = len(sigma)
            bm = (ctypes.c_int * 4)(*sigma, *([0] * (4 - nb)))
            v = _lib.poracle4(
                self.n, self.m, self.eu, self.ev, lp, self.rmask, j0, self.c, self.basis,
                self.c_terms, A_mask, nb, bm, order, self.mult
            )
            if v < 1e200:
                out[(O_mask, A_mask, sigma)] = (v, np.array(self.mult[:], dtype=float))
        return out


def _perm_mask(mask, perm):
    """Map bitmask over A's slots 0..3 to B's slots perm[0..3]."""
    out = 0
    for i in range(4):
        if mask >> i & 1:
            out |= 1 << perm[i]
    return out


def _perm_part(sigma, perm):
    return tuple(sorted(_perm_mask(b, perm) for b in sigma))


def glued_min_tour(pA, pB, perm, pweights, lA, lB, lP):
    """Exact minimum cost glued tour and combined multiplicity row [lA | lB | lP]."""
    resA = pA.eval_all(lA)
    resB = pB.eval_all(lB)
    port_rigid_mask = sum(1 << i for i, w in enumerate(pweights) if w > 1.0 - 1e-7)

    best = 1e290
    best_row = None
    for O_mask, A_mask, pairs in GLUE_TABLE:
        # Check rigid ports: if port i is rigid, i must be in A_mask
        if (port_rigid_mask & ~A_mask) != 0:
            continue
        # Port edge cost: m_i = 1 if i in O_mask, 2 if i in A_mask \ O_mask, else 0
        pmult = [1.0 if (O_mask >> i & 1) else (2.0 if (A_mask >> i & 1) else 0.0) for i in range(4)]
        pcost = sum(pmult[i] * lP[i] for i in range(4))
        Ob = _perm_mask(O_mask, perm)
        Ab = _perm_mask(A_mask, perm)
        for sA, sB in pairs:
            # Canonicalize sA (order of blocks in sA doesn't affect query, but keep sorted)
            sA_key = tuple(sorted(sA))
            if (O_mask, A_mask, sA_key) not in resA:
                continue
            sB_key = _perm_part(sB, perm)
            if (Ob, Ab, sB_key) not in resB:
                continue
            vA, mA = resA[(O_mask, A_mask, sA_key)]
            vB, mB = resB[(Ob, Ab, sB_key)]
            tot = vA + vB + pcost
            if tot < best:
                best = tot
                best_row = np.concatenate([mA, mB, np.array(pmult, dtype=float)])
    return best, best_row


def gap(pA, pB, perm, pweights, max_iter=400, tol=1e-7, min_frac_share=0.0):
    """Exact rigid-limit gap of A +_perm B by row generation."""
    x_all = np.concatenate([pA.x, pB.x, np.asarray(pweights, float)])
    m = len(x_all)
    mA, mB = pA.m, pB.m
    is_rig = np.zeros(m, dtype=bool)
    for i in pA.rigid:
        is_rig[i] = True
    for i in pB.rigid:
        is_rig[mA + i] = True
    for i, w in enumerate(pweights):
        if w > 1.0 - 1e-7:
            is_rig[mA + mB + i] = True
    fr = np.where(is_rig, 0.0, x_all)
    ar = np.where(is_rig, x_all, 0.0)

    rows = []
    if min_frac_share > 0 and fr.sum() > 0:
        if ar.sum() > 0:
            l = np.where(fr > 0, min_frac_share / fr.sum(), (1.0 - min_frac_share) / ar.sum())
        else:
            l = np.where(fr > 0, 1.0 / fr.sum(), 0.0)
    else:
        l = np.ones(m) / x_all.sum()
    best_lb, l_best = 0.0, l.copy()
    ub = np.inf
    alpha = 0.5
    l_eval = l
    for it in range(max_iter):
        v, row = glued_min_tour(pA, pB, perm, pweights, l_eval[:mA], l_eval[mA:mA + mB], l_eval[mA + mB:])
        rows.append(row)
        feasible = (min_frac_share <= 0) or (fr @ l_eval >= min_frac_share - 1e-7)
        if feasible and v > best_lb:
            best_lb, l_best = v, l_eval.copy()
        R = np.array(rows)
        Aub = np.hstack([-R, np.ones((len(rows), 1))])
        bub = np.zeros(len(rows))
        if min_frac_share > 0 and fr.sum() > 0:
            Aub = np.vstack([Aub, np.r_[-fr, 0.0][None, :]])
            bub = np.r_[bub, -min_frac_share]
        Aeq = np.hstack([x_all, [0.0]])[None, :]
        res = linprog(np.r_[np.zeros(m), -1.0], A_ub=Aub, b_ub=bub, A_eq=Aeq, b_eq=[1.0],
                      bounds=[(0, None)] * m + [(None, None)], method='highs')
        ub = -float(res.fun)
        l_lp = res.x[:m]
        if ub - best_lb < tol:
            break
        if len(rows) > 1 and row @ l_lp >= ub - 1e-9:
            alpha = min(1.0, alpha * 1.5 + 0.1)
        else:
            alpha = max(0.3, alpha * 0.9)
        l_eval = alpha * l_lp + (1.0 - alpha) * l_best
    return best_lb, ub, l_best


def build_composite_graph(pA, pB, perm, pweights):
    """Return (n, E, x, rigid) for the glued instance (for direct verification vs rigid.Template)."""
    n = pA.n + pB.n
    E = list(pA.E) + [(u + pA.n, v + pA.n) for u, v in pB.E] + [
        (pA.terms[i], pB.terms[perm[i]] + pA.n) for i in range(4)
    ]
    x = list(pA.x) + list(pB.x) + list(pweights)
    rigid = {i for i, w in enumerate(x) if w > 1.0 - 1e-7}
    return n, E, x, rigid
