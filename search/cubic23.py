#!/usr/bin/env python3
"""Engine A on x = 2/3 uniform over 3-edge-connected cubic graphs (graph6 input)."""
import sys, os, json
import networkx as nx
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "engine"))
import core
path, out = sys.argv[1], sys.argv[2]
best = 0
with open(out, "w") as fo:
    for k, line in enumerate(open(path)):
        g = nx.from_graph6_bytes(line.strip().encode())
        if nx.edge_connectivity(g) < 3:
            continue
        n = g.number_of_nodes(); E = [tuple(sorted(e)) for e in g.edges()]
        gap, l, rows = core.gap_of_point(n, E, [2 / 3] * len(E))
        fo.write(f"{k}\t{line.strip()}\t{gap:.9f}\t{json.dumps([round(v, 6) for v in l])}\n"); fo.flush()
        if gap > best:
            best = gap; print(f"#{k} n={n} gap {gap:.6f}", flush=True)
print("best", best)
