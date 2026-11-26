#!/usr/bin/env python3
"""Grammar search over nested 2-terminal gadgets, exact via the gadget algebra (engine/galg.py).

Gadget expressions:  E (rigid x=1 edge) | S(A,B) series (A.t -- rigid arm -- B.s) |
                     H(A,B) theta: s -- T1 = (A || B) = T2 -- t, T1/T2 are 1/2-triangles.
For a 2-terminal gadget: P = odd/connected, T = even/connected, T2 = min even (split allowed), L = LP.
rho = max_l min(2P+T2, T+2T2)/L  > 4  ==> counterexample (prism of 3 copies, long arms).
sigma = max_l min(2P+T, 3T)/L    > 4  ==> counterexample (prism with long series chains as arms)."""
import itertools
import os
import sys

import numpy as np
from scipy.optimize import linprog

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'engine'))
import galg as A  # noqa: E402
from hubopt import Net  # noqa: E402

RIGID = True


def allocate(expr, net):
    """allocate parameters; returns a tree with param indices."""
    kind = expr[0]
    if kind == 'E':
        return ('E', net.param(1.0))
    if kind == 'S':
        return ('S', allocate(expr[1], net), allocate(expr[2], net), net.param(1.0))
    if kind == 'H':
        t1 = [net.param(0.5) for _ in range(3)]
        t2 = [net.param(0.5) for _ in range(3)]
        arms = [net.param(1.0) for _ in range(6)]   # s-a, b-A.s, A.t-b', c-B.s, B.t-c', a'-t
        return ('H', allocate(expr[1], net), allocate(expr[2], net), t1, t2, arms)
    if kind == 'Q':
        q1 = [net.param(0.5) for _ in range(4)]
        q2 = [net.param(0.5) for _ in range(4)]
        arms = [net.param(1.0) for _ in range(8)]   # s-q0, q1-A.s, q2-B.s, q3-C.s, A.t-q1', B.t-q2', C.t-q3', q0'-t
        return ('Q', allocate(expr[1], net), allocate(expr[2], net), allocate(expr[3], net), q1, q2, arms)
    raise ValueError(kind)


def build(tree, net, ln):
    """returns a galg gadget with 2 terminals (arm-ends at s and t)."""
    kind = tree[0]
    if kind == 'E':
        g = A.union(A.vertex_gadget(net, ln, 2), A.vertex_gadget(net, ln, 2))   # terms: s_int, s_ext, t_int, t_ext
        g = A.arm(g, 0, 2, tree[1], ln, RIGID)                                  # -> terms: s_ext, t_ext
        return g
    if kind == 'S':
        a = build(tree[1], net, ln)
        b = build(tree[2], net, ln)
        g = A.union(a, b)            # a.s, a.t, b.s, b.t
        return A.arm(g, 1, 2, tree[3], ln, RIGID)   # -> a.s, b.t
    if kind == 'H':
        ga = build(tree[1], net, ln)
        gb = build(tree[2], net, ln)
        t1, t2, arms = tree[3], tree[4], tree[5]
        T1 = A.graph_gadget(net, ln, 3, [(0, 1, t1[0]), (1, 2, t1[1]), (0, 2, t1[2])], [0, 1, 2])
        T2 = A.graph_gadget(net, ln, 3, [(0, 1, t2[0]), (1, 2, t2[1]), (0, 2, t2[2])], [0, 1, 2])
        # s-vertex and t-vertex: each a vertex with 2 arm-ends (internal arm to triangle, external)
        sv = A.vertex_gadget(net, ln, 2)
        tv = A.vertex_gadget(net, ln, 2)
        names = []
        g = sv; names += ['s_int', 's_ext']
        g = A.union(g, T1); names += ['a', 'b', 'c']

        def join(x, y, p):
            nonlocal g, names
            i, j = names.index(x), names.index(y)
            g = A.arm(g, i, j, p, ln, RIGID)
            names = [n for n in names if n not in (x, y)]
        join('s_int', 'a', arms[0])
        g = A.union(g, ga); names += ['As', 'At']
        join('b', 'As', arms[1])
        g = A.union(g, gb); names += ['Bs', 'Bt']
        join('c', 'Bs', arms[3])
        g = A.union(g, T2); names += ["a'", "b'", "c'"]
        join('At', "b'", arms[2])
        join('Bt', "c'", arms[4])
        g = A.union(g, tv); names += ['t_int', 't_ext']
        join("a'", 't_int', arms[5])
        assert names == ['s_ext', 't_ext'], names
        return g
    if kind == 'Q':
        kids = [build(tree[i], net, ln) for i in (1, 2, 3)]
        q1, q2, arms = tree[4], tree[5], tree[6]
        sq = lambda p: A.graph_gadget(net, ln, 4, [(0, 1, p[0]), (1, 2, p[1]), (2, 3, p[2]), (0, 3, p[3])], [0, 1, 2, 3])
        names = []
        g = A.vertex_gadget(net, ln, 2); names += ['s_int', 's_ext']
        g = A.union(g, sq(q1)); names += ['q0', 'q1', 'q2', 'q3']

        def join(x, y, p):
            nonlocal g, names
            i, j = names.index(x), names.index(y)
            g = A.arm(g, i, j, p, ln, RIGID)
            names = [n for n in names if n not in (x, y)]
        join('s_int', 'q0', arms[0])
        for k in range(3):
            g = A.union(g, kids[k]); names += ['K%ds' % k, 'K%dt' % k]
            join('q%d' % (k + 1), 'K%ds' % k, arms[1 + k])
        g = A.union(g, sq(q2)); names += ["p0", "p1", "p2", "p3"]
        for k in range(3):
            join('K%dt' % k, 'p%d' % (k + 1), arms[4 + k])
        g = A.union(g, A.vertex_gadget(net, ln, 2)); names += ['t_int', 't_ext']
        join('p0', 't_int', arms[7])
        assert names == ['s_ext', 't_ext'], names
        return g
    raise ValueError(kind)


def ptt(g):
    """extract (P, T, T2) as (value, coef) pairs."""
    P = T = T2 = None
    for (par, part), vc in g.cost.items():
        conn = len(part) == 1
        if par == (1, 1) and conn:
            P = vc if P is None or vc[0] < P[0] else P
        if par == (0, 0):
            if conn:
                T = vc if T is None or vc[0] < T[0] else T
            T2 = vc if T2 is None or vc[0] < T2[0] else T2
    return P, T, T2


def score(expr, mode='rho', max_iter=300, tol=1e-9):
    net = Net()
    tree = allocate(expr, net)
    npar = net.np
    xc = np.array(net.xcoef)
    ln = np.ones(npar) / xc.sum()
    RP, RT, RT2 = [], [], []
    best, ub = 0.0, np.inf
    for it in range(max_iter):
        g = build(tree, net, ln)
        (P, cP), (T, cT), (T2, cT2) = ptt(g)
        val = min(2 * P + T2, T + 2 * T2) if mode == 'rho' else min(2 * P + T, 3 * T)
        best = max(best, val)
        RP.append(cP); RT.append(cT); RT2.append(cT2)
        nv = npar + 4
        Aub, b = [], []
        for R, k in ((RP, npar), (RT, npar + 1), (RT2, npar + 2)):
            for row in R:
                a = np.zeros(nv); a[:npar] = -row; a[k] = 1; Aub.append(a); b.append(0)
        z = npar + 3
        if mode == 'rho':
            for cp, ct, ct2 in ((2, 0, 1), (0, 1, 2)):
                a = np.zeros(nv); a[z] = 1; a[npar] = -cp; a[npar + 1] = -ct; a[npar + 2] = -ct2; Aub.append(a); b.append(0)
        else:
            for cp, ct in ((2, 1), (0, 3)):
                a = np.zeros(nv); a[z] = 1; a[npar] = -cp; a[npar + 1] = -ct; Aub.append(a); b.append(0)
        c = np.zeros(nv); c[z] = -1
        res = linprog(c, A_ub=np.array(Aub), b_ub=b, A_eq=np.r_[xc, 0, 0, 0, 0][None, :], b_eq=[1.0],
                      bounds=[(0, None)] * npar + [(None, None)] * 4, method='highs')
        ub = -res.fun
        ln = res.x[:npar]
        if ub - best < tol:
            break
    return best, ub


def exprs(depth):
    levels = [[('E',)]]
    for d in range(1, depth + 1):
        new = []
        prev = [e for lv in levels for e in lv]
        for a, b in itertools.combinations_with_replacement(prev, 2):
            if a in levels[-1] or b in levels[-1]:
                new.append(('S', a, b))
        for a, b, c in itertools.combinations_with_replacement(prev, 3):
            if a in levels[-1] or b in levels[-1] or c in levels[-1]:
                new.append(('Q', a, b, c))
        levels.append(new)
    return levels


def show(e):
    return e[0] if e[0] == 'E' else f"{e[0]}(" + ",".join(show(c) for c in e[1:]) + ")"


if __name__ == '__main__':
    depth = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    for d, lv in enumerate(exprs(depth)):
        for e in lv:
            r = score(e, 'rho')
            s = score(e, 'sigma')
            flag = '  <<<<< ABOVE 4' if max(r[0], s[0]) > 4 + 1e-7 else ''
            print(f"depth {d} {show(e):40s} rho {r[0]:.6f} (ub {r[1]:.6f})  sigma {s[0]:.6f}{flag}", flush=True)
