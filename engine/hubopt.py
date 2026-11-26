"""
Gadget algebra with linear cost tracking + worst-case length LP (row generation).  Float search only.

Parameters: global vector of lengths ln (index p).  Base pieces:
  tri(p01, p12, p02)         1/2-triangle on terminals 0,1,2 (x = 1/2 on each edge)
Assemblies: compose(children, arms=[((k,i),(k2,i2),p)], outs=[(k,i)]*3)  -> 3-terminal gadget
Instances:  close(children, arms) with no outs (every child terminal used by an arm) -> tour cost
Arms are x=1 edges; RIGID (long paths) unless rigid=False.
"""
import itertools

import numpy as np
from scipy.optimize import linprog

from hubalg import STATES, PIDX, UF, canon_part, INF


class Net:
    def __init__(self):
        self.np = 0
        self.xcoef = []   # LP coefficient per parameter

    def param(self, x):
        self.xcoef.append(x)
        self.np += 1
        return self.np - 1


def tri(net, ln, ps):
    E = [(0, 1), (1, 2), (0, 2)]
    cost = {}
    for m in itertools.product(range(3), repeat=3):
        deg = [0, 0, 0]
        uf = UF(3)
        for (a, b), k in zip(E, m):
            deg[a] += k
            deg[b] += k
            if k:
                uf.u(a, b)
        O = frozenset(v for v in range(3) if deg[v] % 2)
        groups = {}
        for v in range(3):
            groups.setdefault(uf.f(v), []).append(v)
        st = (O, PIDX[canon_part(groups.values())])
        coef = np.zeros(net.np)
        for p, k in zip(ps, m):
            coef[p] += k
        val = float(coef @ ln)
        if st not in cost or val < cost[st][0] - 1e-15:
            cost[st] = (val, coef)
    return cost


def _arm_modes(p, ln, par, rigid):
    lam = ln[p]
    if par == 1:
        return [(lam, 1, True)]
    out = [(2 * lam, 2, True)]
    out.append((2 * lam, 2, False) if rigid else (0.0, 0, False))
    return out


def compose(net, ln, children, arms, outs, rigid=True):
    nodes = [(k, i) for k in range(len(children)) for i in range(3)]
    nid = {v: j for j, v in enumerate(nodes)}
    best = {}
    states = [list(ch.items()) for ch in children]
    for combo in itertools.product(*states):
        par = {}
        val = 0.0
        for k, ((O, P), (c, _)) in enumerate(combo):
            val += c
            for i in range(3):
                par[(k, i)] = 1 if i in O else 0
        if any(par[u] != par[v] for (u, v, p) in arms):
            continue
        ach_lists = [_arm_modes(p, ln, par[u], rigid) for (u, v, p) in arms]
        for ach in itertools.product(*ach_lists):
            v2 = val + sum(a[0] for a in ach)
            uf = UF(len(nodes))
            for k, ((O, P), _) in enumerate(combo):
                for cls in P:
                    for a in cls[1:]:
                        uf.u(nid[(k, cls[0])], nid[(k, a)])
            for (u, v, p), a in zip(arms, ach):
                if a[2]:
                    uf.u(nid[u], nid[v])
            if outs:
                roots = {uf.f(nid[o]) for o in outs}
                if any(uf.f(nid[v]) not in roots for v in nodes):
                    continue
                O = frozenset(j for j, o in enumerate(outs) if par[o])
                groups = {}
                for j, o in enumerate(outs):
                    groups.setdefault(uf.f(nid[o]), []).append(j)
                st = (O, PIDX[canon_part(groups.values())])
            else:
                if len({uf.f(j) for j in range(len(nodes))}) != 1:
                    continue
                st = "closed"
            if st not in best or v2 < best[st][0] - 1e-15:
                coef = sum(c[1] for (_, c) in combo)
                coef = coef.copy() if isinstance(coef, np.ndarray) else np.zeros(net.np)
                for (u, v, p), a in zip(arms, ach):
                    coef[p] += a[1]
                best[st] = (v2, coef)
    return best


def worst_case(build, net, max_iter=500, tol=1e-9, verbose=False, rigid=True):
    """build(ln) -> (tour_value, coef) using the netlist; returns (gap_lb, gap_ub, ln)."""
    P = net.np
    xc = np.array(net.xcoef)
    ln = np.ones(P) / xc.sum()
    rows = []
    best, bestl, ub = 0.0, None, np.inf
    for it in range(max_iter):
        v, coef = build(ln)
        if v > best:
            best, bestl = v, ln.copy()
        rows.append(coef)
        R = np.array(rows)
        res = linprog(np.r_[np.zeros(P), -1.0], A_ub=np.hstack([-R, np.ones((len(R), 1))]), b_ub=np.zeros(len(R)),
                      A_eq=np.r_[xc, 0.0][None, :], b_eq=[1.0], bounds=[(0, None)] * P + [(None, None)],
                      method="highs")
        ub = -res.fun
        ln = res.x[:P]
        if verbose:
            print(f"  it {it} lb {best:.6f} ub {ub:.6f}")
        if ub - best < tol:
            break
    return best, ub, bestl
