#!/usr/bin/env python3
"""Extract skew 4-terminal pieces from bonndata SEP vertices (vertices8..12.txt).

Extracts:
  (a) deleting a degree-4 vertex z (all vertices n=8..12);
  (b) nontrivial tight 4-edge cuts delta(S), 3 <= |S| <= n-3, 4 distinct endpoints in S,
      sum x(delta(S)) == 2 (all vertices n=8..11; for n=12 all even-denominator non-half-integral vertices).
Skips pure (1/2, 1/2, 1/2, 1/2) ports (already exhaustively studied in lit/four_terminal.md).
Deduplicates by WL hash of (terminal slot + port weight, internal edge weights).
"""
import json
import math
import os
import sys
import time
from collections import Counter
from fractions import Fraction

import networkx as nx
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'search'))
from run_bonndata import parse_boyd, iter_vertices  # noqa: E402

DATA = os.path.join(ROOT, 'data', 'bonndata', 'vertices')
HALF = (Fraction(1, 2), Fraction(1, 2), Fraction(1, 2), Fraction(1, 2))


def lcm_denom(x):
    d = 1
    for v in x:
        d = math.lcm(d, v.denominator)
    return d


def piece_key(m, LE, LX, terms, pweights):
    G = nx.Graph()
    tslot = {t: pweights[i] for i, t in enumerate(terms)}
    for i in range(m):
        lab = f"T:{tslot[i]}" if i in tslot else "I"
        G.add_node(i, lab=lab)
    for (u, v), w in zip(LE, LX):
        G.add_edge(u, v, w=str(w))
    return nx.weisfeiler_lehman_graph_hash(G, node_attr='lab', edge_attr='w', iterations=4)


def add_piece(seen, src, m, LE, LX, terms, pweights):
    # Canonicalize terminal order by sorting (pweights[i], i)
    order = sorted(range(4), key=lambda i: (pweights[i], i))
    terms = [terms[i] for i in order]
    pweights = [pweights[i] for i in order]
    pt = tuple(pweights)
    if pt == HALF:
        return
    k = piece_key(m, LE, LX, terms, pweights)
    if k in seen:
        return
    seen[k] = {
        'src': src,
        'm': m,
        'E': LE,
        'x': [str(w) for w in LX],
        'terms': terms,
        'pweights': [str(w) for w in pweights],
        'ptype': '/'.join(str(w) for w in pweights),
        'key': k,
    }


def extract_deg4(n, E, x, src, seen):
    adj = [[] for _ in range(n)]
    for ei, (u, v) in enumerate(E):
        adj[u].append((v, x[ei]))
        adj[v].append((u, x[ei]))
    for z in range(n):
        if len(adj[z]) != 4:
            continue
        nbrs = [v for v, _ in adj[z]]
        pweights = [w for _, w in adj[z]]
        if sum(pweights) != 2:
            continue
        loc = {v: i if v < z else i for i, v in enumerate(v for v in range(n) if v != z)}
        LE, LX = [], []
        for (u, v), w in zip(E, x):
            if u != z and v != z:
                LE.append((loc[u], loc[v]))
                LX.append(w)
        terms = [loc[v] for v in nbrs]
        add_piece(seen, src + ['z', z], n - 1, LE, LX, terms, pweights)


def extract_cuts4(n, E, x, src, seen):
    masks = np.arange(1 << n, dtype=np.int64)
    cnt = np.zeros(1 << n, dtype=np.int64)
    xs = np.zeros(1 << n)
    for (u, v), w in zip(E, x):
        cr = ((masks >> u) & 1) != ((masks >> v) & 1)
        cnt += cr
        xs += cr * float(w)
    sz = np.array([int(m).bit_count() for m in masks])
    ok = (cnt == 4) & (np.abs(xs - 2.0) < 1e-9) & (sz >= 3) & (sz <= n - 3)
    for M in np.nonzero(ok)[0]:
        M = int(M)
        S = [i for i in range(n) if M >> i & 1]
        ends = []
        pw = []
        for (u, v), w in zip(E, x):
            if (M >> u & 1) != (M >> v & 1):
                ends.append(u if M >> u & 1 else v)
                pw.append(w)
        if len(set(ends)) != 4 or sum(pw) != 2:
            continue
        loc = {v: i for i, v in enumerate(S)}
        LE, LX = [], []
        for (u, v), w in zip(E, x):
            if u in loc and v in loc:
                LE.append((loc[u], loc[v]))
                LX.append(w)
        terms = [loc[e] for e in ends]
        add_piece(seen, src + ['S', len(S)], len(S), LE, LX, terms, pw)


def main():
    os.makedirs(os.path.join(HERE, 'out'), exist_ok=True)
    seen = {}
    t0 = time.time()
    for n in (8, 9, 10, 11, 12):
        path = os.path.join(DATA, f'vertices{n}.txt')
        for idx, line in iter_vertices(path):
            _, E, x = parse_boyd(line, n)
            src = [n, idx]
            extract_deg4(n, E, x, src, seen)
            if n <= 11:
                extract_cuts4(n, E, x, src, seen)
            else:
                # for n=12, also extract tight 4-cuts on non-half-integral even-denominator vertices
                d = lcm_denom(x)
                if d > 2 and d % 2 == 0:
                    extract_cuts4(n, E, x, src, seen)
        print(f"n={n}: total distinct skew pieces={len(seen)} ({time.time()-t0:.1f}s)", flush=True)

    pieces = list(seen.values())
    out_path = os.path.join(HERE, 'out', 'ports.json')
    with open(out_path, 'w') as f:
        json.dump(pieces, f)
    print("By ptype:", Counter(p['ptype'] for p in pieces).most_common(20))
    print("Saved", out_path)


if __name__ == '__main__':
    main()
