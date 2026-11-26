#!/usr/bin/env python3
"""rigid-arm limit gap for each template line. usage: rigid_scan.py templates.txt out.tsv [start step]"""
import sys, os, json
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'engine'))
import rigid
path, out = sys.argv[1], sys.argv[2]
start = int(sys.argv[3]) if len(sys.argv) > 3 else 0
step = int(sys.argv[4]) if len(sys.argv) > 4 else 1
done = set()
if os.path.exists(out):
    done = {int(l.split('\t')[0]) for l in open(out)}
best = 0
with open(out, 'a') as fo:
    for k, line in enumerate(open(path)):
        if line.startswith('#') or k % step != start or k in done: continue
        n0, es, ms = [p.strip() for p in line.split(';')]
        E = [tuple(map(int, e.split('-'))) for e in es.split()]
        M = set(map(int, ms.split()))
        t = rigid.from_cubic_matching(int(n0), E, M)
        lb, ub, l = t.gap()
        fo.write(f"{k}\t{lb:.9f}\t{ub:.9f}\t{json.dumps([round(v, 6) for v in l])}\n"); fo.flush()
        if lb > best:
            best = lb; print(f"#{k} gap {lb:.6f} ub {ub:.6f}", flush=True)
print('best', best)
