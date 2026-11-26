#!/usr/bin/env python3
"""Exact rigid-model gap of a prism whose 3 arms are copies of a template with one arm (s,t) cut open.
usage: prism_of_units.py templates.txt idx armindex"""
import os, sys, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'engine'))
import numpy as np, core, rigid
lines = open(sys.argv[1]).read().splitlines()
k, ai = int(sys.argv[2]), int(sys.argv[3])
n0, es, ms = [p.strip() for p in lines[k].split(';')]; n0 = int(n0)
E = [tuple(map(int, e.split('-'))) for e in es.split()]; M = set(map(int, ms.split()))
cut = sorted(M)[ai]; s, t = E[cut]
EE, X, R = [], [], set()
for c in range(3):
    off = c * n0
    for i, (a, b) in enumerate(E):
        if i == cut: continue
        if i in M: R.add(len(EE))
        EE.append((a + off, b + off)); X.append(1.0 if i in M else 0.5)
T1, T2 = 3 * n0, 3 * n0 + 3
for base in (T1, T2):
    for (a, b) in ((0, 1), (1, 2), (0, 2)):
        EE.append((base + a, base + b)); X.append(0.5)
for c in range(3):
    R.add(len(EE)); EE.append((T1 + c, c * n0 + s)); X.append(1.0)
    R.add(len(EE)); EE.append((c * n0 + t, T2 + c)); X.append(1.0)
N = 3 * n0 + 6
W = np.zeros((N, N))
for (a, b), v in zip(EE, X): W[a, b] += v; W[b, a] += v
print("n0", N, "edges", len(EE), "mincut", core.mincut_float(N, W)[0], "deg ok", np.allclose(W.sum(1), 2), flush=True)
t0 = time.time()
lb, ub, l = rigid.Template(N, EE, X, R).gap(max_iter=400)
print(f"prism of units (template {k}, cut arm {E[cut]}): gap {lb:.6f} (ub {ub:.6f}) {time.time()-t0:.0f}s", flush=True)
