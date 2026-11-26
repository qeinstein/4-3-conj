#!/usr/bin/env python3
"""Enumerate square-point templates (k squares = 4-cycles with x=1/2, perfect matching M of x=1 arms between squares)
up to isomorphism by random sampling + nauty canonical labelling (coupon collector; stops when no new classes appear).
Writes template lines 'n0 ; edges ; M' (same format as search/templates.py).
usage: square_enum.py k max_samples stall out.txt"""
import os
import random
import subprocess
import sys

import networkx as nx
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'engine'))
import core  # noqa: E402

ENG = os.path.join(HERE, '..', 'engine')


def build(k, M):
    E = []
    for q in range(k):
        b = 4 * q
        E += [(b, b + 1), (b + 1, b + 2), (b + 2, b + 3), (b, b + 3)]
    rig = []
    for (a, c) in M:
        rig.append(len(E))
        E.append((min(a, c), max(a, c)))
    return E, rig


def main():
    k, maxs, stall, out = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    n0 = 4 * k
    rng = random.Random(12345)
    seen = {}
    since_new = 0
    batch = []
    tried = 0

    def flush():
        nonlocal since_new
        if not batch:
            return
        inp = b"\n".join(b[0] for b in batch) + b"\n"
        canon = subprocess.run([os.path.join(ENG, 'labelg'), '-q'], input=inp, capture_output=True).stdout.split()
        for cf, (_, E, rig) in zip(canon, batch):
            if cf not in seen:
                seen[cf] = (E, rig)
                since_new = 0
            else:
                since_new += 1
        batch.clear()

    while tried < maxs and since_new < stall:
        tried += 1
        vs = list(range(n0))
        rng.shuffle(vs)
        M = [(vs[2 * i], vs[2 * i + 1]) for i in range(n0 // 2)]
        if any(a // 4 == b // 4 for a, b in M):
            continue
        E, rig = build(k, M)
        X = np.zeros((n0, n0))
        rs = set(rig)
        for i, (a, b) in enumerate(E):
            v = 1.0 if i in rs else 0.5
            X[a, b] += v
            X[b, a] += v
        if core.mincut_float(n0, X)[0] < 2 - 1e-9:
            continue
        H = nx.Graph()
        H.add_nodes_from(range(n0))
        nxt = n0
        for i, (a, b) in enumerate(E):
            if i in rs:
                H.add_edge(a, nxt)
                H.add_edge(nxt, b)
                nxt += 1
            else:
                H.add_edge(a, b)
        batch.append((nx.to_graph6_bytes(H, header=False).strip(), E, rig))
        if len(batch) >= 500:
            flush()
            print(f"tried {tried} classes {len(seen)} since_new {since_new}", flush=True)
    flush()
    with open(out, "w") as f:
        for E, rig in seen.values():
            f.write(f"{n0} ; " + " ".join(f"{a}-{b}" for a, b in E) + " ; " + " ".join(map(str, rig)) + "\n")
    print(f"k={k}: {len(seen)} classes after {tried} samples (since_new={since_new})")


if __name__ == "__main__":
    main()
