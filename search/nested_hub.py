#!/usr/bin/env python3
"""Nested-chord hub family: prism with hub A = 1/2-triangle and hub B = 1/2-cycle of length 3+2j whose terminals sit at
positions 0, 1, 2j+2 and whose remaining 2j vertices (positions 2..2j+1) are paired by NESTED rigid chords
(2,2j+1),(3,2j),...  Also both hubs nested.  Exact rigid-limit gap vs fractional share."""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'engine'))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rigid
from chorded_hubs import build
def nested(j):
    L = 3 + 2 * j
    T = (0, 1, j + 2)                        # middle terminal at the centre of the nest
    M = [(2 + i, 2 * j + 2 - i) for i in range(j)]
    return (L, T, M)
for both in (False, True):
    for j in range(0, 6):
        hA = nested(j) if both else nested(0)
        n, E, x, rig = build(hA, nested(j))
        import numpy as np, core
        W = np.zeros((n, n))
        for (a, b), v in zip(E, x): W[a, b] += v; W[b, a] += v
        assert np.allclose(W.sum(1), 2) and core.mincut_float(n, W)[0] >= 2 - 1e-9, "infeasible"
        t = rigid.Template(n, E, x, rig)
        vals = [t.gap(max_iter=400, min_frac_share=s)[0] for s in (0, 0.3, 0.5, 0.7)]
        print(f"{'both' if both else 'one '} j={j} n0={n}: " + "  ".join(f"s={s}:{v:.6f}" for s, v in zip((0, .3, .5, .7), vals)), flush=True)
