#!/usr/bin/env python3
"""Engine A (worst-case lengths, Concorde separation) for x = 2/3 on a cubic 3-edge-connected graph.
usage: tutte23.py tutte|<graph6> out.json"""
import json, os, sys, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'engine'))
import numpy as np, networkx as nx, core
which, out = sys.argv[1], sys.argv[2]
G = nx.tutte_graph() if which == 'tutte' else nx.from_graph6_bytes(which.encode())
G = nx.convert_node_labels_to_integers(G)
n = G.number_of_nodes(); E = [tuple(sorted(e)) for e in G.edges()]
assert all(d == 3 for _, d in G.degree()), "not cubic"
print("n", n, "edge-connectivity", nx.edge_connectivity(G), flush=True)
rng = np.random.default_rng(0)
t0 = time.time()
g, l, rows = core.gap_of_point(n, E, [2/3] * len(E), max_iter=600, tol=1e-6, verbose=True,
                               init_l=1 + 0.05 * rng.random(len(E)))
print(f"{which}: gap {g:.6f} rows {len(rows)} time {time.time()-t0:.0f}s", flush=True)
json.dump({"n": n, "E": E, "gap": g, "l": list(map(float, l))}, open(out, "w"))
