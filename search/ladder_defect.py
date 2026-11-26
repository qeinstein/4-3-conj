#!/usr/bin/env python3
"""Ladder prism + connectivity defects.
Base: 1/2-triangle hubs A, B; three ladders (s rigid rungs x=1, rails x=1/2); ladder ends attach to hub vertices by two
1/2-edges.  Tight at 4/3 with length on the FRACTIONAL rails (unlike the plain prism) -> repairs of defects cost length.
Defect = swap endpoints of two rail edges lying in different ladders (degrees preserved).  Exact rigid-limit gap.
usage: ladder_defect.py s samples maxswaps seed"""
import os
import random
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'engine'))
import numpy as np  # noqa: E402
import core  # noqa: E402
import rigid  # noqa: E402


def base(s):
    E, x, rig, lad = [], [], set(), []
    A, B = [0, 1, 2], [3, 4, 5]
    for H in (A, B):
        for a, b in ((0, 1), (1, 2), (0, 2)):
            E.append((H[a], H[b])); x.append(0.5); lad.append(-1)
    v = 6
    for k in range(3):
        t = list(range(v, v + s)); u = list(range(v + s, v + 2 * s)); v += 2 * s
        for i in range(s):
            rig.add(len(E)); E.append((t[i], u[i])); x.append(1.0); lad.append(k)
        for i in range(s - 1):
            E.append((t[i], t[i + 1])); x.append(0.5); lad.append(k)
            E.append((u[i], u[i + 1])); x.append(0.5); lad.append(k)
        for (h, e1, e2) in ((A[k], t[0], u[0]), (B[k], t[-1], u[-1])):
            E.append((h, e1)); x.append(0.5); lad.append(k)
            E.append((h, e2)); x.append(0.5); lad.append(k)
    return v, E, x, rig, lad


def feasible(n, E, x):
    W = np.zeros((n, n))
    for (a, b), w in zip(E, x):
        if a == b:
            return False
        W[a, b] += w
        W[b, a] += w
    if (W > 1 + 1e-9).any():
        return False
    return np.allclose(W.sum(1), 2) and core.mincut_float(n, W)[0] >= 2 - 1e-9


if __name__ == "__main__":
    s, samples, maxsw, seed = map(int, sys.argv[1:5])
    rng = random.Random(seed)
    n, E0, x0, rig0, lad0 = base(s)
    t = rigid.Template(n, E0, x0, rig0)
    print(f"BASE s={s} n0={n}: gap {t.gap()[0]:.6f}  share0.5 {t.gap(min_frac_share=0.5)[0]:.6f}  "
          f"share0.8 {t.gap(min_frac_share=0.8)[0]:.6f}", flush=True)
    rails = [i for i in range(len(E0)) if x0[i] == 0.5 and lad0[i] >= 0]
    best = 0
    for it in range(samples):
        E, x = list(E0), list(x0)
        k = rng.randint(1, maxsw)
        for _ in range(k):
            i, j = rng.sample(rails, 2)
            if lad0[i] == lad0[j]:
                continue
            (p, q), (r, w) = E[i], E[j]
            if rng.random() < 0.5:
                E[i], E[j] = (p, w), (r, q)
            else:
                E[i], E[j] = (p, r), (q, w)
        if len(set(tuple(sorted(e)) for e in E)) < len(E) or not feasible(n, E, x):
            continue
        tt = rigid.Template(n, E, x, rig0)
        g0 = tt.gap(max_iter=300)[0]
        g5 = tt.gap(max_iter=300, min_frac_share=0.5)[0]
        if g0 > best:
            best = g0
        flag = "  <<<<< ABOVE 4/3" if g0 > 4 / 3 + 1e-6 else ""
        print(f"it {it} swaps {k}: gap {g0:.6f}  share0.5 {g5:.6f}{flag}", flush=True)
    print("best", best)
