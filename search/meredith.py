#!/usr/bin/env python3
"""Meredith-type graphs with x = 1/2: each vertex of a 4-regular outer multigraph -> K_{4,3}
(a-side takes the 4 outer edges).  Engine A (worst-case lengths), Concorde separation.
usage: meredith.py petersen|k5 out.json"""
import json
import os
import sys
import time

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'engine'))
import numpy as np  # noqa: E402
import core  # noqa: E402


def meredith(outer_edges, nv):
    E = [(7 * v + i, 7 * v + 4 + j) for v in range(nv) for i in range(4) for j in range(3)]
    slot = [0] * nv
    for (u, v) in outer_edges:
        E.append((7 * u + slot[u], 7 * v + slot[v]))
        slot[u] += 1
        slot[v] += 1
    assert all(s == 4 for s in slot)
    return 7 * nv, E, [0.5] * len(E)


PET = [(i, (i + 1) % 5) for i in range(5)] + [(5 + i, 5 + (i + 2) % 5) for i in range(5)] + [(i, i + 5) for i in range(5)] * 2
K5 = [(i, j) for i in range(5) for j in range(i + 1, 5)]

if __name__ == "__main__":
    which, out = sys.argv[1], sys.argv[2]
    outer, nv = (PET, 10) if which == "petersen" else (K5, 5)
    n, E, x = meredith(outer, nv)
    X = np.zeros((n, n))
    for (a, b), v in zip(E, x):
        X[a, b] += v
        X[b, a] += v
    print("n", n, "|E|", len(E), "mincut", core.mincut_float(n, X)[0], flush=True)
    t0 = time.time()
    g, l, rows = core.gap_of_point(n, E, x, max_iter=400, tol=1e-6, verbose=True)
    print(f"{which}: gap {g:.6f}  rows {len(rows)}  time {time.time()-t0:.0f}s", flush=True)
    json.dump({"which": which, "gap": g, "E": E, "l": list(map(float, l))}, open(out, "w"))
