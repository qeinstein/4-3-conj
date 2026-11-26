#!/usr/bin/env python3
"""Certificate-directed sampling of square-point templates with k squares (rigid arms, theta=1/2).
Random arm matchings -> SEP-feasible -> clean-1/3 certificate; only UNCERTIFIED ones are solved exactly (rigid MILP).
usage: square_sample.py k samples seed out.tsv"""
import os
import random
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'engine'))
import numpy as np  # noqa: E402
import clean_cert  # noqa: E402
import core  # noqa: E402
import rigid  # noqa: E402
from square_enum import build  # noqa: E402

k, samples, seed, out = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
rng = random.Random(seed)
n0 = 4 * k
best, ncert, nunc = 0.0, 0, 0
with open(out, "a") as fo:
    for it in range(samples):
        vs = list(range(n0))
        rng.shuffle(vs)
        M = [(vs[2 * i], vs[2 * i + 1]) for i in range(n0 // 2)]
        if any(a // 4 == b // 4 for a, b in M):
            continue
        E, rig = build(k, M)
        X = np.zeros((n0, n0))
        rs = set(rig)
        for i, (a, b) in enumerate(E):
            X[a, b] += 1.0 if i in rs else 0.5
            X[b, a] = X[a, b]
        if core.mincut_float(n0, X)[0] < 2 - 1e-9:
            continue
        cm, npm, _ = clean_cert.clean_mass(n0, E, rig)
        if cm is not None and cm >= 1 - 1e-9:
            ncert += 1
            continue
        nunc += 1
        lb, ub, l = rigid.Template(n0, E, [1.0 if i in rs else 0.5 for i in range(len(E))], rs).gap(max_iter=300)
        fo.write(f"{it}\t{lb:.9f}\t{ub:.9f}\t{' '.join(f'{a}-{b}' for a, b in M)}\n")
        fo.flush()
        if lb > best:
            best = lb
            print(f"it {it} uncertified gap {lb:.6f} (ub {ub:.6f}) [cert {ncert} unc {nunc}]", flush=True)
print(f"done: certified {ncert}, uncertified {nunc}, best {best}")
