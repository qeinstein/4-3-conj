#!/usr/bin/env python3
"""Twisted ladder prisms: 3 ladders (rungs x=1 rigid, rails x=1/2) between two hubs; each hub is a 1/2-matching on the
6 rail-ends (no pair inside one ladder).  Rung counts s_A,s_B,s_C control zigzag exit parity.  Cubic template ->
exact rigid-limit gap (engine/rigid.py, lengths free on ALL edges) + theta refinement.
usage: thick_prism.py sA sB sC"""
import itertools
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'engine'))
import numpy as np  # noqa: E402
import core  # noqa: E402
import rigid  # noqa: E402


def matchings6(ladder_of):
    pts = list(range(6))
    out = []

    def rec(rem, cur):
        if not rem:
            out.append(list(cur))
            return
        a = rem[0]
        for b in rem[1:]:
            if ladder_of[a] != ladder_of[b]:
                rec([r for r in rem if r not in (a, b)], cur + [(a, b)])
    rec(pts, [])
    return out


def build(s, m1, m2):
    E, x, rig = [], [], set()
    ends_L, ends_R = [], []
    base = 0
    for k in range(3):
        top = [base + i for i in range(s[k])]
        bot = [base + s[k] + i for i in range(s[k])]
        base += 2 * s[k]
        for i in range(s[k]):
            rig.add(len(E)); E.append((top[i], bot[i])); x.append(1.0)
        for i in range(s[k] - 1):
            E.append((top[i], top[i + 1])); x.append(0.5)
            E.append((bot[i], bot[i + 1])); x.append(0.5)
        ends_L += [top[0], bot[0]]
        ends_R += [top[-1], bot[-1]]
    for (a, b) in m1:
        E.append((ends_L[a], ends_L[b])); x.append(0.5)
    for (a, b) in m2:
        E.append((ends_R[a], ends_R[b])); x.append(0.5)
    return base, E, x, rig


if __name__ == "__main__":
    s = list(map(int, sys.argv[1:4]))
    lad = [0, 0, 1, 1, 2, 2]
    Ms = matchings6(lad)
    seen = set()
    best = 0
    for m1, m2 in itertools.product(Ms, Ms):
        key = (tuple(m1), tuple(m2))
        n, E, x, rig = build(s, m1, m2)
        W = np.zeros((n, n))
        for (a, b), v in zip(E, x):
            W[a, b] += v
            W[b, a] += v
        if core.mincut_float(n, W)[0] < 2 - 1e-9:
            continue
        g, ub, l = rigid.Template(n, E, x, rig).gap(max_iter=300)
        fr = sum(v for v, xx in zip(l, x) if xx < 1)
        best = max(best, g)
        print(f"s={s} hub1={m1} hub2={m2}: gap {g:.6f} (ub {ub:.6f}) frac-length-share {fr:.3f}", flush=True)
    print("best", best)
