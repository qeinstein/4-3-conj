"""Exhaustive rigid law scan of bonndata SEP vertices with the fast oracle (glaw).
Each x=1 edge (up to the automorphism orbit is NOT reduced; cheap enough) -> gadget.
Columns: idx  s-t  law2p(lb,ub)  law2(lb,ub)  Pmax  PT1  fr1.25
usage: scan.py list_file start step out [full]"""
import os
import sys
import time
import json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, '..'))
import glaw  # noqa: E402
from run_bonndata import parse_boyd, iter_vertices  # noqa: E402

ROOT = os.path.join(HERE, '..', '..')


def save_candidate(tag, g, l, val):
    p = os.path.join(ROOT, 'best_instances', f'candidate_gadget_{tag}.json')
    json.dump({'S': list(range(g.n)), 'E': g.E, 'x': g.x.tolist(), 's': g.s, 't': g.t,
               'rigid': sorted(g.rigid), 'lengths': None if l is None else list(map(float, l)), 'value': val},
              open(p, 'w'))
    print('!!! CANDIDATE saved', p, flush=True)


def evaluate(g, full=True):
    r = {}
    lb, ub, l, v = g.maximize(a=(2, 1, 0)); r['law2p'] = (lb, ub, l)
    lb, ub, l, v = g.maximize(a=(2, 0, 1)); r['law2'] = (lb, ub, l)
    if full:
        lb, ub, l, v = g.maximize(a=(1, 0, 0)); r['Pmax'] = (lb, ub, l)
        lb, ub, l, v = g.maximize(a=(1, 0, 0), b=(0, 1, 0), beta=1.0, mu=20.0); r['PT1'] = (lb, ub, l)
        lb, ub, l, v = g.maximize(a=(2, 1, 0), b=(1, 0, 0), beta=1.25, mu=20.0); r['fr'] = (lb, ub, l)
    return r


if __name__ == '__main__':
    path, start, step, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    full = len(sys.argv) > 5 and sys.argv[5] == 'full'
    done = set()
    if os.path.exists(out):
        done = {l.split('\t')[0] for l in open(out)}
    best = {}
    t0 = time.time()
    with open(out, 'a') as fo:
        for idx, line in iter_vertices(path):
            if idx % step != start or str(idx) in done:
                continue
            n, E, x = parse_boyd(line)
            x = [float(v) for v in x]
            if all(v == 1 for v in x):
                continue
            rec = []
            for k, xv in enumerate(x):
                if xv != 1:
                    continue
                g = glaw.gadget_from_sep(n, E, x, k)
                r = evaluate(g, full)
                cols = [f"{E[k][0]}-{E[k][1]}"] + [f"{r[key][0]:.7f}/{r[key][1]:.7f}" for key in r]
                rec.append(':'.join(cols))
                for key in r:
                    if r[key][0] > best.get(key, -1) + 1e-9:
                        best[key] = r[key][0]
                        print(f"idx {idx} edge {E[k]} {key} {r[key][0]:.6f} (ub {r[key][1]:.6f}) "
                              f"{time.time()-t0:.0f}s", flush=True)
                for key in ('law2p', 'law2'):
                    if r[key][0] > 4 + 1e-6:
                        print(f"!!! LAW VIOLATION {key} idx {idx} edge {E[k]}: {r[key][0]} ub {r[key][1]}", flush=True)
                        save_candidate(f"{os.path.basename(path)}_{idx}_{E[k][0]}_{E[k][1]}", g, r[key][2],
                                       r[key][0])
            fo.write(f"{idx}\t{' '.join(rec)}\n")
            fo.flush()
    print('best', best, f'{time.time()-t0:.0f}s', flush=True)
