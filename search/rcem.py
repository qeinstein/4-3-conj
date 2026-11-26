#!/usr/bin/env python3
"""REVERSE discovery: search the LP side instead of the cost side.
Sample an objective w, take x = SEP vertex minimising w.x, score x by its RIGID LIMIT (worst metric AND worst path
stretching, exact rigid-arm model), learn a Gaussian distribution over w toward high-scoring vertices (cross-entropy).
usage: rcem.py n iters batch seed out_prefix"""
import json
import os
import sys
import time

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'engine'))
import numpy as np  # noqa: E402
import core  # noqa: E402
import rigid  # noqa: E402

n, iters, batch, seed, outp = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
FRAC = float(sys.argv[6]) if len(sys.argv) > 6 else 0.0
rng = np.random.default_rng(seed)
iu = np.triu_indices(n, 1)
m = len(iu[0])
mu = np.zeros(m)
sd = np.ones(m)
best = 0.0
seen = {}


def vertex(w):
    C = np.zeros((n, n))
    C[iu] = w - w.min() + 0.05          # nonnegative objective; SEP minimiser is a vertex
    C = C + C.T
    _, X = core.sep(C)
    E, x = [], []
    for i, j in zip(*iu):
        if X[i, j] > 1e-7:
            E.append((int(i), int(j)))
            x.append(float(X[i, j]))
    return E, x


def score(E, x):
    key = tuple(E) + tuple(round(v, 6) for v in x)
    if key in seen:
        return seen[key]
    rig = {k for k, v in enumerate(x) if v > 1 - 1e-7}
    if not rig or len(rig) == len(E):
        s = 1.0 if len(rig) == len(E) else core.gap_of_point(n, E, x, max_iter=300, tol=1e-7)[0]
    else:
        s = rigid.Template(n, E, x, rig).gap(max_iter=300, min_frac_share=FRAC)[0]
    seen[key] = s
    return s


log = open(outp + ".log", "a")
for it in range(iters):
    t0 = time.time()
    W = mu + sd * rng.standard_normal((batch, m))
    res = []
    for w in W:
        try:
            E, x = vertex(w)
            s = score(E, x)
        except Exception as ex:  # noqa: BLE001
            s, E, x = 0.0, [], []
        res.append(s)
        if s > best + 1e-9:
            best = s
            json.dump({"n": n, "E": E, "x": x, "score": s}, open(outp + "_best.json", "w"))
        if s > 4 / 3 + 1e-6:
            json.dump({"n": n, "E": E, "x": x, "score": s}, open(f"{outp}_ABOVE_{it}.json", "w"))
            print(f"!!! ABOVE 4/3: {s:.6f}", flush=True)
    res = np.array(res)
    k = max(2, batch // 5)
    el = W[np.argsort(-res)[:k]]
    mu = 0.7 * mu + 0.3 * el.mean(0)
    sd = np.maximum(0.7 * sd + 0.3 * el.std(0), 0.05)
    line = f"it {it} best {best:.6f} batch-max {res.max():.6f} mean {res.mean():.4f} {time.time()-t0:.0f}s"
    print(line, flush=True)
    log.write(line + "\n")
    log.flush()
