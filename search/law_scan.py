#!/usr/bin/env python3
"""Scan laws (2) 2P+T2 <= 4L and (2') 2P+T <= 4L over 2-terminal pieces = SEP vertices minus an x=1 edge.
A value > 4 => counterexample via composition (prism / cubic hub graph of copies). usage: law_scan.py list out start step"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'engine'))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import chain
from run_bonndata import parse_boyd, iter_vertices
path, out, start, step = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
done = set()
if os.path.exists(out):
    done = {l.split('\t')[0] for l in open(out)}
best = [0, 0]
with open(out, 'a') as fo:
    for idx, line in iter_vertices(path):
        if idx % step != start or str(idx) in done: continue
        n, E, x = parse_boyd(line)
        if all(v == 1 for v in x): continue
        rec = []
        for k, (e, xv) in enumerate(zip(E, x)):
            if xv != 1: continue
            E2 = E[:k] + E[k+1:]; x2 = [float(v) for v in x[:k] + x[k+1:]]
            a, _, _ = chain.prism_rho(n, E2, x2, *e, max_iter=400, law='law2')
            b, _, _ = chain.prism_rho(n, E2, x2, *e, max_iter=400, law='law2p')
            rec.append(f"{e[0]}-{e[1]}:{a:.7f}:{b:.7f}")
            for i, v in enumerate((a, b)):
                if v > best[i] + 1e-9:
                    best[i] = v
                    print(f"idx {idx} edge {e} law{'2' if i == 0 else '2p'} {v:.6f}", flush=True)
        fo.write(f"{idx}\t{' '.join(rec)}\n"); fo.flush()
print('best', best)
