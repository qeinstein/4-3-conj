#!/usr/bin/env python3
"""Rigid limit of every SEP vertex in a bonndata list: all x=1 edges become infinitely subdivided paths with free lengths
(sup of the gap over all path-stretchings, since stretching never lowers the gap, VVBM Lemma 3).
A value > 4/3 => counterexample by finite stretching.  Exact rigid-limit tour model (engine/rigid.py, MILP).
usage: rigid_limit_scan.py list out start step"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'engine'))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rigid  # noqa: E402
from run_bonndata import parse_boyd, iter_vertices  # noqa: E402

path, out, start, step = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
only_excess = int(sys.argv[5]) if len(sys.argv) > 5 else None
done = set()
if os.path.exists(out):
    done = {int(l.split('\t')[0]) for l in open(out)}
best = 0.0
with open(out, 'a') as fo:
    for idx, line in iter_vertices(path):
        if idx % step != start or idx in done:
            continue
        n, E, x = parse_boyd(line)
        rig = {i for i, v in enumerate(x) if v == 1}
        if not rig or len(rig) == len(E):
            continue
        excess = len(E) - n
        if only_excess is not None and excess != only_excess:
            continue
        t = rigid.Template(n, E, [float(v) for v in x], rig)
        lb, ub, l = t.gap(max_iter=400)
        fo.write(f"{idx}\t{excess}\t{len(rig)}\t{lb:.9f}\t{ub:.9f}\n")
        fo.flush()
        if lb > best + 1e-9:
            best = lb
            print(f"idx {idx} excess {excess} rigid-limit gap {lb:.6f} (ub {ub:.6f})", flush=True)
        if lb > 4 / 3 + 1e-6:
            print(f"!!! ABOVE 4/3: idx {idx} gap {lb:.9f}", flush=True)
print('best', best)
