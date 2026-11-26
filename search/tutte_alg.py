#!/usr/bin/env python3
"""Exact worst-case gap of graphs built from Tutte fragments, x = 2/3 everywhere (non-rigid edges),
via the gadget algebra (engine/galg.py) instead of a TSP solver.
usage: tutte_alg.py tutte"""
import json
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'engine'))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import networkx as nx  # noqa: E402
import numpy as np  # noqa: E402
import galg as A  # noqa: E402
from hubopt import Net, worst_case  # noqa: E402
from designs import Assembler  # noqa: E402


def graph_assembly(G, order, ext):
    """G: graph (vertices with degree incl. external arm-ends), ext: dict vertex -> list of external arm names.
    returns (net-params for edges, builder(ln) -> gadget with terminals = external arm names in order)."""
    net = Net()
    ep = {}
    for (a, b) in G.edges():
        ep[frozenset((a, b))] = net.param(2.0 / 3.0)
    outs = [nm for v in order for nm in ext.get(v, [])]

    def build(ln, rigid=False):
        asm = Assembler(net, ln, rigid)
        placed = set()
        for v in order:
            nbrs = list(G.neighbors(v))
            names = [("e", v, u) for u in nbrs] + list(ext.get(v, []))
            asm.add(A.vertex_gadget(net, ln, len(names)), names)
            placed.add(v)
            for u in nbrs:
                if u in placed:
                    asm.join(("e", v, u), ("e", u, v), ep[frozenset((u, v))])
        assert sorted(map(str, asm.names)) == sorted(map(str, outs)), (asm.names, outs)
        return asm
    return net, build


def tutte_closed():
    G = nx.convert_node_labels_to_integers(nx.tutte_graph())
    order = list(nx.bfs_tree(G, 0))
    # vertex order with small frontier: greedy by number of placed neighbours
    placed, order = [], []
    rem = set(G.nodes())
    cur = 0
    while rem:
        if not order:
            v = cur
        else:
            v = max(rem, key=lambda u: (sum(1 for w in G.neighbors(u) if w in placed), -u))
        order.append(v); placed.append(v); rem.remove(v)
    net, build = graph_assembly(G, order, {})

    def closed(ln):
        asm = build(ln)
        return A.closed_value(asm.g)
    return net, closed, G


if __name__ == "__main__":
    net, closed, G = tutte_closed()
    import time
    t0 = time.time()
    lb, ub, ln = worst_case(closed, net, max_iter=400, tol=1e-7, verbose=True)
    print(f"Tutte graph x=2/3: gap {lb:.6f} (ub {ub:.6f})  {time.time()-t0:.0f}s", flush=True)
    E = [tuple(e) for e in G.edges()]
    json.dump({"gap": lb, "ub": ub, "l": list(map(float, ln))}, open("results/tutte_alg.json", "w"))
