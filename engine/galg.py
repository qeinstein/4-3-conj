"""
General k-terminal gadget algebra with linear cost tracking (float search; exact min-plus).

A gadget G has an ordered list of terminals (open arm-ends).  A state is (par, part):
  par  = tuple of bits, parity of the (future) arm at each terminal (= parity of the internal degree there)
  part = canonical partition of terminal indices into internal connectivity classes
cost[state] = (value, coef-vector over global length parameters), minimal value.
Validity: every internal component contains at least one terminal (unless the gadget is 'closed').

Operations:
  vertex_gadget(net, ln, nterm)          single vertex carrying nterm arm-ends (all connected; parity sum even)
  graph_gadget(net, ln, nv, edges, terms) explicit small graph; edges=[(u,v,p)], multiplicity 0..2 enumerated
  union(A, B)                             disjoint union (terminals concatenated)
  arm(G, i, j, p, rigid)                  join terminals i and j by an x=1 arm with length param p
  closed_value(G)                         value of the closed instance (no terminals left)
"""
import itertools

import numpy as np

INF = float("inf")


def canon(groups):
    return tuple(sorted(tuple(sorted(g)) for g in groups if g))


class G:
    def __init__(self, nterm, cost):
        self.nterm = nterm
        self.cost = cost  # dict (par, part) -> (val, coef)


def _put(d, st, val, coef):
    cur = d.get(st)
    if cur is None or val < cur[0] - 1e-15:
        d[st] = (val, coef)


def vertex_gadget(net, ln, nterm):
    d = {}
    for par in itertools.product((0, 1), repeat=nterm):
        if sum(par) % 2 == 0:
            d[(par, (tuple(range(nterm)),))] = (0.0, np.zeros(net.np))
    return G(nterm, d)


def graph_gadget(net, ln, nv, edges, terms):
    """terms: list of vertices (terminal i sits at vertex terms[i]); vertices with no terminal are interior."""
    d = {}
    nt = len(terms)
    for mult in itertools.product(range(3), repeat=len(edges)):
        deg = [0] * nv
        p = list(range(nv))

        def f(a):
            while p[a] != a:
                p[a] = p[p[a]]
                a = p[a]
            return a
        for (u, v, _), k in zip(edges, mult):
            deg[u] += k
            deg[v] += k
            if k:
                p[f(u)] = f(v)
        # each vertex's parity must be matched by the arm parities of terminals at it.
        # terminals at the same vertex: enumerate parity assignments consistent with vertex parity
        tv = {}
        for i, v in enumerate(terms):
            tv.setdefault(v, []).append(i)
        ok = True
        for v in range(nv):
            if v not in tv and deg[v] % 2:
                ok = False
                break
        if not ok:
            continue
        # every component must contain a terminal vertex (components = vertices with deg>0 or terminal vertices)
        comps = {}
        for v in range(nv):
            comps.setdefault(f(v), []).append(v)
        termv = set(terms)
        if any(not (set(c) & termv) for c in comps.values()):
            continue
        val = sum(ln[e[2]] * k for e, k in zip(edges, mult))
        coef = np.zeros(net.np)
        for e, k in zip(edges, mult):
            coef[e[2]] += k
        groups = {}
        for i, v in enumerate(terms):
            groups.setdefault(f(v), []).append(i)
        part = canon(groups.values())
        verts = sorted(tv)
        opts = []
        for v in verts:
            ts = tv[v]
            opts.append([bits for bits in itertools.product((0, 1), repeat=len(ts)) if sum(bits) % 2 == deg[v] % 2])
        for choice in itertools.product(*opts):
            par = [0] * nt
            for v, bits in zip(verts, choice):
                for i, b in zip(tv[v], bits):
                    par[i] = b
            _put(d, (tuple(par), part), val, coef)
    return prune(G(nt, d))


def union(A, B):
    d = {}
    off = A.nterm
    for (pa, qa), (va, ca) in A.cost.items():
        for (pb, qb), (vb, cb) in B.cost.items():
            part = canon(list(qa) + [tuple(i + off for i in g) for g in qb])
            _put(d, (pa + pb, part), va + vb, ca + cb)
    return prune(G(A.nterm + B.nterm, d))


def arm(Gd, i, j, p, ln, rigid=True):
    """join terminals i<j by arm (param p). Resulting terminals: the others, order preserved."""
    if i > j:
        i, j = j, i
    lam = ln[p]
    remap = {}
    k = 0
    for t in range(Gd.nterm):
        if t not in (i, j):
            remap[t] = k
            k += 1
    d = {}
    closed = {}
    for (par, part), (val, coef) in Gd.cost.items():
        if par[i] != par[j]:
            continue
        if par[i] == 1:
            modes = [(lam, 1, True)]
        else:
            modes = [(2 * lam, 2, True), ((2 * lam) if rigid else 0.0, 2 if rigid else 0, False)]
        for (mv, mc, conn) in modes:
            groups = [set(g) for g in part]
            if conn:
                gi = next(g for g in groups if i in g)
                gj = next(g for g in groups if j in g)
                if gi is not gj:
                    gi |= gj
                    groups.remove(gj)
            newg = []
            bad = False
            for g in groups:
                g2 = [remap[t] for t in g if t not in (i, j)]
                if not g2:
                    if len(groups) == 1 and k == 0:
                        newg = None
                        break
                    bad = True
                    break
                newg.append(g2)
            if bad:
                continue
            c2 = coef.copy()
            c2[p] += mc
            if newg is None:
                _put(closed, "closed", val + mv, c2)
                continue
            npar = tuple(par[t] for t in range(Gd.nterm) if t not in (i, j))
            _put(d, (npar, canon(newg)), val + mv, c2)
    if k == 0:
        return G(0, closed)
    return prune(G(k, d))


def closed_value(Gd):
    return Gd.cost["closed"]


def _coarser(P, Q):
    """True if partition P is coarser-or-equal than Q (every class of Q inside a class of P)."""
    where = {}
    for k, cls in enumerate(P):
        for t in cls:
            where[t] = k
    return all(len({where[t] for t in cls}) == 1 for cls in Q)


def prune(Gd):
    """drop states dominated by a coarser-or-equal partition with the same parities and <= cost."""
    if Gd.nterm == 0:
        return Gd
    by = {}
    for (par, part), vc in Gd.cost.items():
        by.setdefault(par, []).append((vc[0], part, vc))
    d = {}
    for par, lst in by.items():
        lst.sort(key=lambda z: (z[0], len(z[1])))
        kept = []
        for val, part, vc in lst:
            if any(kv <= val + 1e-12 and _coarser(kp, part) for kv, kp in kept):
                continue
            kept.append((val, part))
            d[(par, part)] = vc
    return G(Gd.nterm, d)
