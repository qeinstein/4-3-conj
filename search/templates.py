#!/usr/bin/env python3
"""Enumerate (cubic graph G, perfect matching M) up to isomorphism, with x = 1 on M and 1/2 on G-M SEP-feasible.
usage: templates.py n0 > out.txt   (lines: n0 ; edges ; M indices)"""
import sys, os, subprocess
import networkx as nx
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'engine'))
import core
ENG = os.path.join(HERE, '..', 'engine')

def perfect_matchings(n, adj):
    res = []
    def rec(used, cur):
        v = next((i for i in range(n) if not used[i]), None)
        if v is None:
            res.append(list(cur)); return
        used[v] = True
        for (u, ei) in adj[v]:
            if not used[u]:
                used[u] = True; cur.append(ei); rec(used, cur); cur.pop(); used[u] = False
        used[v] = False
    rec([False]*n, [])
    return res

n0 = int(sys.argv[1])
gs = subprocess.run([os.path.join(ENG, 'geng'), '-c', '-d3', '-D3', '-q', str(n0)], capture_output=True).stdout.split()
cands = []
for g6 in gs:
    G = nx.from_graph6_bytes(g6)
    E = [tuple(sorted(e)) for e in G.edges()]
    adj = [[] for _ in range(n0)]
    for i, (a, b) in enumerate(E):
        adj[a].append((b, i)); adj[b].append((a, i))
    for M in perfect_matchings(n0, adj):
        Ms = set(M)
        X = np.zeros((n0, n0))
        for i, (a, b) in enumerate(E):
            X[a, b] = X[b, a] = 1.0 if i in Ms else 0.5
        if core.mincut_float(n0, X)[0] < 2 - 1e-9:
            continue
        # encoding: subdivide M edges
        H = nx.Graph(); H.add_nodes_from(range(n0))
        k = n0
        for i, (a, b) in enumerate(E):
            if i in Ms:
                H.add_edge(a, k); H.add_edge(k, b); k += 1
            else:
                H.add_edge(a, b)
        cands.append((nx.to_graph6_bytes(H, header=False).strip(), E, sorted(M)))
inp = b"\n".join(c[0] for c in cands) + b"\n"
canon = subprocess.run([os.path.join(ENG, 'labelg'), '-q'], input=inp, capture_output=True).stdout.split()
assert len(canon) == len(cands)
seen = set()
for cf, (g6, E, M) in zip(canon, cands):
    if cf in seen: continue
    seen.add(cf)
    print(n0, ";", " ".join(f"{a}-{b}" for a, b in E), ";", " ".join(map(str, M)))
print(f"# n0={n0}: {len(cands)} feasible (G,M) pairs, {len(seen)} non-isomorphic", file=sys.stderr)
