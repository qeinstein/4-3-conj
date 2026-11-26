#!/usr/bin/env python3
"""Chorded-cycle hubs (generalising the 7-cycle hub found by the shaped reverse search).
Hub = 1/2-cycle of length 3+2j; 3 terminal positions carry the prism arms (rigid, x=1); the other 2j cycle vertices are
paired by rigid x=1 chords (all perfect matchings of them, = all chord patterns).  Prism = hub A -- 3 arms -- hub B.
Score: rigid-limit gap at fractional share s (exact; lb = ub checked).  Slope of the curve measures how hard the
fractional part is for tours (prism hubs: 1/3; found 7-cycle hub: 1/6; slope 0 = tight with positive fractional lengths).
usage: chorded_hubs.py jA jB"""
import itertools
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'engine'))
import numpy as np  # noqa: E402
import core  # noqa: E402
import rigid  # noqa: E402


def matchings(pts):
    if not pts:
        yield []
        return
    a = pts[0]
    for b in pts[1:]:
        rest = [p for p in pts if p not in (a, b)]
        for m in matchings(rest):
            yield [(a, b)] + m


def hub_variants(j):
    L = 3 + 2 * j
    out = []
    for terms in itertools.combinations(range(1, L), 2):
        T = (0,) + terms
        others = [p for p in range(L) if p not in T]
        for M in matchings(others):
            out.append((L, T, M))
    return out


def build(hA, hB):
    E, x, rig = [], [], set()
    base = 0
    terms = []
    for (L, T, M) in (hA, hB):
        for i in range(L):
            E.append((base + i, base + (i + 1) % L)); x.append(0.5)
        for (a, b) in M:
            rig.add(len(E)); E.append((base + a, base + b)); x.append(1.0)
        terms.append([base + t for t in T])
        base += L
    for k in range(3):
        rig.add(len(E)); E.append((terms[0][k], terms[1][k])); x.append(1.0)
    return base, E, x, rig


if __name__ == "__main__":
    jA, jB = int(sys.argv[1]), int(sys.argv[2])
    seen, results = set(), []
    for hA in hub_variants(jA):
        for hB in hub_variants(jB):
            n, E, x, rig = build(hA, hB)
            W = np.zeros((n, n))
            for (a, b), v in zip(E, x):
                W[a, b] += v
                W[b, a] += v
            if not np.allclose(W.sum(1), 2) or core.mincut_float(n, W)[0] < 2 - 1e-9:
                continue
            key = (hA[1], tuple(hA[2]), hB[1], tuple(hB[2]))
            if key in seen:
                continue
            seen.add(key)
            t = rigid.Template(n, E, x, rig)
            g0 = t.gap(max_iter=300)[0]
            g3 = t.gap(max_iter=300, min_frac_share=0.3)[0]
            g5 = t.gap(max_iter=300, min_frac_share=0.5)[0]
            results.append((g3, g5, g0, hA, hB))
            print(f"A={hA[1]},{hA[2]} B={hB[1]},{hB[2]}: s=0 {g0:.6f}  s=0.3 {g3:.6f}  s=0.5 {g5:.6f}", flush=True)
    results.sort(key=lambda r: (-r[0], -r[1]))
    print("TOP by s=0.3:")
    for r in results[:5]:
        print(f"  s0.3 {r[0]:.6f} s0.5 {r[1]:.6f} s0 {r[2]:.6f}  A={r[3][1]},{r[3][2]}  B={r[4][1]},{r[4][2]}")
