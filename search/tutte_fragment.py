#!/usr/bin/env python3
"""Extract a Tutte fragment (3-terminal gadget) from nx.tutte_graph and test which terminal pairs admit a Hamiltonian
path through all fragment vertices (entering at one terminal edge, leaving at another)."""
import itertools, sys
import networkx as nx
import numpy as np

G = nx.convert_node_labels_to_integers(nx.tutte_graph())
n = G.number_of_nodes()
center = None
# fragments: components after removing a vertex whose removal leaves 3 big pieces joined by single edges
best = None
for c in G.nodes():
    H = G.copy(); H.remove_node(c)
    # find 3-edge cuts isolating 15-vertex pieces: use edge cuts of size 2 in H (since c contributed 1 edge each)
    for S in nx.connected_components(H):
        pass
    cuts = []
    for e in list(H.edges()):
        pass
# simpler: search all 3-edge cuts by checking connected sets of size 15 via edge-connectivity structure
def fragments(G):
    found = []
    for u, v in itertools.combinations(G.edges(), 2):
        H = G.copy(); H.remove_edges_from([u, v])
        for w in G.edges():
            if w in (u, v): continue
            H2 = H.copy(); H2.remove_edge(*w)
            comps = list(nx.connected_components(H2))
            if len(comps) == 2:
                small = min(comps, key=len)
                if len(small) == 15:
                    found.append((frozenset(small), (u, v, w)))
        if found: break
    return found
fr = fragments(G)
S, cut = fr[0]
print("fragment size", len(S), "cut edges", cut)
terms = [a if a in S else b for (a, b) in cut]
F = G.subgraph(S).copy()
idx = {v: i for i, v in enumerate(sorted(S))}
m = len(S)
adj = np.zeros((m, m), bool)
for a, b in F.edges(): adj[idx[a], idx[b]] = adj[idx[b], idx[a]] = True
def ham_path(s, t):
    # DP over subsets: reach[mask] bitset of endpoints
    full = (1 << m) - 1
    reach = {1 << s: {s}}
    frontier = {1 << s: 1 << s}
    dp = [0] * (1 << m)   # dp[mask] = bitset of possible end vertices
    dp[1 << s] = 1 << s
    for mask in range(1 << m):
        e = dp[mask]
        if not e: continue
        for v in range(m):
            if e >> v & 1:
                for w in range(m):
                    if adj[v, w] and not (mask >> w & 1):
                        dp[mask | 1 << w] |= 1 << w
    return bool(dp[full] >> t & 1)
T = [idx[t] for t in terms]
for i, j in itertools.combinations(range(3), 2):
    print("terminals", terms[i], terms[j], "Hamiltonian path through fragment:", ham_path(T[i], T[j]))
import json
json.dump({"S": sorted(S), "terms": terms, "edges": [list(e) for e in F.edges()]}, open('results/tutte_fragment.json', 'w'))
