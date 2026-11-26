#!/usr/bin/env python3
"""Extract 4-terminal children from bonndata SEP vertices.
Child: S (3<=|S|<=n-3) with delta(S) = exactly four edges, each x=1/2, distinct endpoints in S.
Output JSON list: {src, S, m, E (local), x (str Fractions), terms (4 local idx), key (WL hash)}."""
import json
import os
import sys
from fractions import Fraction

import networkx as nx
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
from run_bonndata import parse_boyd, iter_vertices  # noqa: E402

DATA = os.path.join(HERE, "..", "..", "data", "bonndata", "vertices")


def children_of(n, E, x):
    masks = np.arange(1 << n, dtype=np.int64)
    cnt = np.zeros(1 << n, dtype=np.int64)
    xs = np.zeros(1 << n)
    allhalf = np.ones(1 << n, dtype=bool)
    for (u, v), w in zip(E, x):
        cr = ((masks >> u) & 1) != ((masks >> v) & 1)
        cnt += cr
        xs += cr * float(w)
        if w != Fraction(1, 2):
            allhalf &= ~cr
    sz = np.array([bin(int(m)).count("1") for m in masks]) if n <= 12 else None
    ok = (cnt == 4) & allhalf & (sz >= 3) & (sz <= n - 3)
    out = []
    for M in np.nonzero(ok)[0]:
        M = int(M)
        S = [i for i in range(n) if M >> i & 1]
        ends = []
        for (u, v) in E:
            if (M >> u & 1) != (M >> v & 1):
                ends.append(u if M >> u & 1 else v)
        if len(set(ends)) != 4:
            continue
        loc = {v: k for k, v in enumerate(S)}
        LE, LX = [], []
        for (u, v), w in zip(E, x):
            if u in loc and v in loc:
                LE.append((loc[u], loc[v]))
                LX.append(w)
        terms = [loc[e] for e in ends]
        out.append((S, LE, LX, terms))
    return out


def key_of(m, LE, LX, terms):
    G = nx.Graph()
    for i in range(m):
        G.add_node(i, t=str(i in terms))
    for (u, v), w in zip(LE, LX):
        G.add_edge(u, v, w=str(w))
    return nx.weisfeiler_lehman_graph_hash(G, node_attr="t", edge_attr="w", iterations=4)


def main():
    seen = {}
    stats = {}
    for n in map(int, sys.argv[1:]):
        tot = 0
        for idx, line in iter_vertices(os.path.join(DATA, f"vertices{n}.txt")):
            _, E, x = parse_boyd(line, n)
            for S, LE, LX, terms in children_of(n, E, x):
                tot += 1
                m = len(S)
                k = key_of(m, LE, LX, terms)
                if k in seen:
                    continue
                seen[k] = dict(src=[n, idx], S=S, m=m, E=LE, x=[str(w) for w in LX], terms=terms, key=k)
        stats[n] = tot
        print(f"n={n}: {tot} child occurrences, {len(seen)} distinct so far", flush=True)
    with open(os.path.join(HERE, "out", "children.json"), "w") as f:
        json.dump(list(seen.values()), f)
    from collections import Counter
    print("by m:", sorted(Counter(c["m"] for c in seen.values()).items()))


if __name__ == "__main__":
    main()
