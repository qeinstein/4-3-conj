"""Rigid law test (2P+T2, 2P+T vs 4L) for 2-terminal Boyd-Carr gadgets built from k squares (theta per square)
+ rigid arms (all port matchings, WL-dedup).  Boyd-Carr points are a complete class; prism/hub-graph liftings of
these gadgets are far beyond exhaustive ranges.  usage: square_gadgets.py k theta start step out"""
import sys
import itertools
import time
import networkx as nx
from common import check_sep
from gadget_law import Gadget


def matchings(items):
    if not items:
        yield []
        return
    a = items[0]
    for i in range(1, len(items)):
        b = items[i]
        rest = items[1:i] + items[i + 1:]
        for m in matchings(rest):
            yield [(a, b)] + m


def build(k, theta, s, t, M):
    E, x = [], []
    for j in range(k):
        for i in range(4):
            a, b = 4 * j + i, 4 * j + (i + 1) % 4
            E.append((min(a, b), max(a, b)))
            x.append(theta if i % 2 == 0 else 1 - theta)
    for a, b in M:
        E.append((min(a, b), max(a, b))); x.append(1.0)
    return E, x


def whash(k, E, x, s, t):
    G = nx.Graph()
    for v in range(4 * k):
        G.add_node(v, lab='s' if v == s else ('t' if v == t else 'o'))
    for e, v in zip(E, x):
        G.add_edge(*e, lab=str(round(v, 4)))
    return nx.weisfeiler_lehman_graph_hash(G, node_attr='lab', edge_attr='lab', iterations=5)


if __name__ == '__main__':
    k, theta, start, step, out = int(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
    s = 0
    seen = set(); cases = []
    for t in (1, 2, 4):
        if t >= 4 * k:
            continue
        ports = [v for v in range(4 * k) if v not in (s, t)]
        for M in matchings(ports):
            if any(a // 4 == b // 4 for a, b in M):
                continue
            E, x = build(k, theta, s, t, M)
            h = whash(k, E, x, s, t)
            if h in seen:
                continue
            seen.add(h)
            ok, mc, _ = check_sep(4 * k, E + [(min(s, t), max(s, t))], x + [1.0])
            if not ok:
                continue
            cases.append((t, M, E, x))
    print(len(cases), 'cases', flush=True)
    best = [0, 0]; t0 = time.time()
    with open(out, 'a') as fo:
        for ci, (t, M, E, x) in enumerate(cases):
            if ci % step != start:
                continue
            rig = {i for i, v in enumerate(x) if v == 1}
            g = Gadget(4 * k, E, x, rig, s, t)
            a, ua, _ = g.law('2'); b, ub_, _ = g.law('2p')
            fo.write(f"{ci}\t{t}\t{M}\t{a:.7f}\t{ua:.7f}\t{b:.7f}\t{ub_:.7f}\n"); fo.flush()
            for i, v in enumerate((a, b)):
                if v > best[i] + 1e-9:
                    best[i] = v
                    print(f"case {ci} t={t} law{'2' if i == 0 else '2p'} {v:.6f} {time.time()-t0:.0f}s", flush=True)
                if v > 4 + 1e-6:
                    print(f"!!! LAW VIOLATION case {ci} {M} {v}", flush=True)
    print('best', best, f'{time.time()-t0:.0f}s')
