#!/usr/bin/env python3
"""Model-free discovery (Wagner-style cross-entropy method) of metric TSP instances with large SEP gap.
An instance = weighted graph on n vertices (each edge absent or length in {1..K}); metric = shortest paths.
Score = OPT / SEP (exact Held-Karp OPT, cutting-plane SEP; float, search only).  The distribution over edge states is
learned from the elite samples; no human mechanism is built in.  Elites above 4/3 are dumped for the exact gate.
usage: cem.py n K iters batch seed out_prefix"""
import json
import os
import sys
import time

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'engine'))
import numpy as np  # noqa: E402
import core  # noqa: E402

n, K, iters, batch, seed, outp = (int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]),
                                  int(sys.argv[5]), sys.argv[6])
rng = np.random.default_rng(seed)
iu = np.triu_indices(n, 1)
m = len(iu[0])
S = K + 1                      # state 0 = absent, k = length k
P = np.full((m, S), 1.0 / S)
P[:, 0] = 0.7
P[:, 1:] = 0.3 / K
best_score, best_inst = 0.0, None
elite_frac, alpha = 0.1, 0.25


def score(states):
    W = np.zeros((n, n))
    W[iu] = states
    W = W + W.T
    A = np.where(W > 0, W, np.inf)
    np.fill_diagonal(A, 0)
    for k in range(n):                       # Floyd-Warshall
        A = np.minimum(A, A[:, k:k + 1] + A[k:k + 1, :])
    if not np.isfinite(A).all():
        return 0.0, None
    try:
        sep, _ = core.sep(A)
        opt, _ = core.tsp_int(np.rint(A).astype(np.int64))
    except Exception:
        return 0.0, None
    return opt / sep, A


log = open(outp + ".log", "a")
for it in range(iters):
    t0 = time.time()
    samples = np.array([[rng.choice(S, p=P[e]) for e in range(m)] for _ in range(batch)])
    scores = []
    for s in samples:
        sc, A = score(s)
        scores.append(sc)
        if sc > best_score + 1e-9:
            best_score, best_inst = sc, A
            json.dump({"n": n, "cost": A.astype(int).tolist(), "score_float": sc}, open(outp + "_best.json", "w"))
        if sc > 4 / 3 + 1e-6:
            json.dump({"n": n, "cost": A.astype(int).tolist(), "score_float": sc},
                      open(f"{outp}_ABOVE_{it}_{len(scores)}.json", "w"))
            print(f"!!! ABOVE 4/3 (float): {sc:.6f}", flush=True)
    scores = np.array(scores)
    k = max(2, int(elite_frac * batch))
    elite = samples[np.argsort(-scores)[:k]]
    newP = np.zeros_like(P)
    for st in range(S):
        newP[:, st] = (elite == st).mean(0)
    P = (1 - alpha) * P + alpha * newP
    P = np.maximum(P, 0.002)
    P /= P.sum(1, keepdims=True)
    line = (f"it {it} best {best_score:.6f} batch-max {scores.max():.6f} mean {scores.mean():.4f} "
            f"edges~{(1 - P[:, 0]).sum():.1f} {time.time() - t0:.0f}s")
    print(line, flush=True)
    log.write(line + "\n")
    log.flush()
