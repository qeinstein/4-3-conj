#!/usr/bin/env python3
"""Polish a discovered instance: take its SEP-optimal x, then engine A finds the worst-case lengths on supp(x).
usage: polish.py best.json"""
import json, os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'engine'))
import numpy as np, core
d = json.load(open(sys.argv[1])); n = d["n"]; C = np.array(d["cost"], float)
sep, X = core.sep(C)
opt, _ = core.tsp_int(np.rint(C).astype(np.int64))
E = [(i, j) for i in range(n) for j in range(i + 1, n) if X[i, j] > 1e-7]
x = [X[i, j] for i, j in E]
g, l, rows = core.gap_of_point(n, E, x)
print(f"instance score {opt/sep:.6f}; support |E|={len(E)} (n+{len(E)-n}); polished worst-case gap {g:.6f}")
print("x values:", sorted(set(round(v, 4) for v in x)))
