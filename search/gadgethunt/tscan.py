"""Rigid law scan of gadgets from half-integral cubic templates (results/templates/t*.txt): template minus one
M-edge s-t, all other M-edges rigid arms.  Only PRIMITIVE templates (no nontrivial 2-cut of x=1 edges).
Columns: idx  s-t:law2p:law2:PT1:s50  (each lb/ub; f25 = max 2P+T with uniform floor 0.25; QUICK=1 env: law2p, law2 only; WL-dedup of s-t edges)
usage: tscan.py template_file start step out"""
import os
import sys
import time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import glaw  # noqa: E402
from util import is_primitive, read_templates  # noqa: E402
from scan import save_candidate  # noqa: E402
import networkx as nx  # noqa: E402
QUICK = os.environ.get('QUICK')


def whash(n, E, x, k):
    G = nx.Graph()
    for v in range(n):
        G.add_node(v, lab='st' if v in E[k] else 'o')
    for i, (e, v) in enumerate(zip(E, x)):
        if i != k:
            G.add_edge(*e, lab=str(v))
    return nx.weisfeiler_lehman_graph_hash(G, node_attr='lab', edge_attr='lab', iterations=4)

if __name__ == '__main__':
    path, start, step, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    done = set()
    if os.path.exists(out):
        done = {l.split('\t')[0] for l in open(out)}
    best = {}
    t0 = time.time()
    nprim = 0
    with open(out, 'a') as fo:
        for idx, (n, E, x) in enumerate(read_templates(path)):
            if idx % step != start or str(idx) in done:
                continue
            if not is_primitive(n, E, x):
                fo.write(f"{idx}\tNP\n"); continue
            nprim += 1
            rec = []
            hs = set()
            for k, xv in enumerate(x):
                if xv != 1:
                    continue
                h = whash(n, E, x, k)
                if h in hs:
                    continue
                hs.add(h)
                g = glaw.gadget_from_sep(n, E, x, k)
                r = {}
                lb, ub, l, v = g.maximize(a=(2, 1, 0)); r['law2p'] = (lb, ub, l)
                lb, ub, l, v = g.maximize(a=(2, 0, 1)); r['law2'] = (lb, ub, l)
                if not QUICK:
                    lb, ub, l, v = g.maximize(a=(1, 0, 0), b=(0, 1, 0), beta=1.0, mu=20.0); r['PT1'] = (lb, ub, l)
                    lb, ub, l, v = g.maximize(a=(2, 1, 0), floor=0.25); r['f25'] = (lb, ub, l)
                rec.append(':'.join([f"{E[k][0]}-{E[k][1]}"] + [f"{r[q][0]:.7f}/{r[q][1]:.7f}" for q in r]))
                for q in r:
                    if r[q][0] > best.get(q, -1) + 1e-9:
                        best[q] = r[q][0]
                        print(f"idx {idx} edge {E[k]} {q} {r[q][0]:.6f} (ub {r[q][1]:.6f}) {time.time()-t0:.0f}s",
                              flush=True)
                for q in ('law2p', 'law2'):
                    if r[q][0] > 4 + 1e-6:
                        print(f"!!! LAW VIOLATION {q} idx {idx} edge {E[k]}: {r[q][0]} ub {r[q][1]}", flush=True)
                        save_candidate(f"{os.path.basename(path)}_{idx}_{E[k][0]}_{E[k][1]}", g, r[q][2], r[q][0])
                if 'PT1' in r and r['PT1'][0] > 1.5 + 1e-6:
                    print(f"!!! PT1 > 1.5 idx {idx} edge {E[k]}: {r['PT1'][0]}", flush=True)
            fo.write(f"{idx}\t{' '.join(rec)}\n"); fo.flush()
    print('best', best, 'primitive', nprim, f'{time.time()-t0:.0f}s', flush=True)
