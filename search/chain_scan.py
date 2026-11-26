#!/usr/bin/env python3
"""For every vertex in a list and every edge with x_e=1: cut it, chain copies; compute limit gap."""
import sys, os, json
from fractions import Fraction
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "engine"))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import chain
from run_bonndata import parse_boyd, iter_vertices

path, out = sys.argv[1], sys.argv[2]
best = 0
with open(out, "w") as fo:
    for idx, line in iter_vertices(path):
        n, E, x = parse_boyd(line)
        if all(v == 1 for v in x):
            continue
        for k, (e, xv) in enumerate(zip(E, x)):
            if xv != 1:
                continue
            s, t = e
            E2 = E[:k] + E[k + 1:]
            x2 = [float(v) for v in x[:k] + x[k + 1:]]
            lb, ub, l, lam = chain.chain_gap(n, E2, x2, s, t)
            fo.write(f"{idx}\t{e}\t{lb:.9f}\t{ub:.9f}\n"); fo.flush()
            if lb > best:
                best = lb
                print(f"idx {idx} edge {e} limit gap {lb:.6f}", flush=True)
print("best", best)
