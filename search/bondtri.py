#!/usr/bin/env python3
"""'Bond + triple' square-point design (Boyd–Carr class, theta=1/2, rigid arms).
Squares S_0..S_{s-1}; square i has vertices 4i+0..4i+3 in cyclic order, A-strands (0,1) and (2,3), B = (1,2),(3,0).
Strand (0,1) of each square is BONDED to strand (0,1) of its partner (two arms 0-0', 1-1').
Strand (2,3) of each square lies in a 3-circuit with two other squares: X.3 - Y.2, Y.3 - Z.2, Z.3 - X.2.
All-A 2-factor then has s/2 + s/3 = 5s/6 cycles.
usage: bondtri.py s seed"""
import os
import random
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'engine'))
import numpy as np  # noqa: E402
import core  # noqa: E402
import rigid  # noqa: E402


def design(s, rng):
    sq = list(range(s))
    rng.shuffle(sq)
    bonds = [(sq[2 * i], sq[2 * i + 1]) for i in range(s // 2)]
    # triples must avoid putting bonded partners together (keeps it 'non-ring'); retry
    for _ in range(1000):
        t = list(range(s))
        rng.shuffle(t)
        triples = [t[3 * i:3 * i + 3] for i in range(s // 3)]
        bp = {a: b for a, b in bonds} | {b: a for a, b in bonds}
        if all(bp[x] not in tr for tr in triples for x in tr):
            break
    E, rig = [], set()
    for i in range(s):
        b = 4 * i
        E += [(b, b + 1), (b + 1, b + 2), (b + 2, b + 3), (b, b + 3)]
    for (p, q) in bonds:
        for v in (0, 1):
            rig.add(len(E))
            E.append((4 * p + v, 4 * q + v))
    for (X, Y, Z) in triples:
        for (u, w) in ((X, Y), (Y, Z), (Z, X)):
            rig.add(len(E))
            E.append((4 * u + 3, 4 * w + 2))
    x = [1.0 if i in rig else 0.5 for i in range(len(E))]
    return 4 * s, E, x, rig, bonds, triples


if __name__ == "__main__":
    s, seed = int(sys.argv[1]), int(sys.argv[2])
    n0, E, x, rig, bonds, triples = design(s, random.Random(seed))
    X = np.zeros((n0, n0))
    for (a, b), v in zip(E, x):
        X[a, b] += v
        X[b, a] += v
    print("bonds", bonds, "triples", triples, "mincut", core.mincut_float(n0, X)[0])
    t = rigid.Template(n0, E, x, rig)
    lb, ub, ln = t.gap(verbose=False)
    print(f"s={s} seed={seed} n0={n0}: rigid limit gap {lb:.6f} (ub {ub:.6f})")
    print("lengths:", [round(v, 4) for v in ln])
