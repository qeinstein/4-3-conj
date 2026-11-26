#!/usr/bin/env python3
"""rho over gadgets = SEP vertices with an x=1 edge removed. rho > 4 => counterexample."""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "engine"))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import chain
from run_bonndata import parse_boyd, iter_vertices
path, out = sys.argv[1], sys.argv[2]
start = int(sys.argv[3]) if len(sys.argv) > 3 else 0
step = int(sys.argv[4]) if len(sys.argv) > 4 else 1
done = set()
if os.path.exists(out):
    done = {l.split('\t')[0] for l in open(out)}
best = 0
SERIES = os.environ.get('SERIES') == '1'
with open(out, "a") as fo:
    for idx, line in iter_vertices(path):
        if idx % step != start or str(idx) in done: continue
        n, E, x = parse_boyd(line)
        rec = []
        seen = set()
        for k, (e, xv) in enumerate(zip(E, x)):
            if xv != 1: continue
            s, t = e
            E2 = E[:k] + E[k+1:]; x2 = [float(v) for v in x[:k] + x[k+1:]]
            lb, ub, l = chain.prism_rho(n, E2, x2, s, t, series=SERIES)
            rec.append(f"{e[0]}-{e[1]}:{lb:.9f}:{ub:.9f}")
            if lb > best:
                best = lb; print(f"idx {idx} edge {e} rho {lb:.6f} (ub {ub:.6f})", flush=True)
        fo.write(f"{idx}\t{' '.join(rec)}\n"); fo.flush()
print("best", best)
