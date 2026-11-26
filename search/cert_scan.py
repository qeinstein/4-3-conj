#!/usr/bin/env python3
"""Certificate-first template scan: clean-1/3 certificate (engine/clean_cert.py, proves gap<=4/3 for all lengths/subdivisions);
only uncertified templates go to the rigid MILP. usage: cert_scan.py templates.txt out.tsv start step [skipfiles...]
out lines: idx \t 'CERT' | gap \t ub"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'engine'))
import clean_cert, rigid
path, out, start, step = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
done = set()
for f in [out] + sys.argv[5:]:
    if os.path.exists(f):
        done |= {int(l.split('\t')[0]) for l in open(f)}
best = 0
with open(out, 'a') as fo:
    for k, line in enumerate(open(path)):
        if line.startswith('#') or k % step != start or k in done: continue
        n0, es, ms = [p.strip() for p in line.split(';')]
        E = [tuple(map(int, e.split('-'))) for e in es.split()]; M = list(map(int, ms.split()))
        cm, _, _ = clean_cert.clean_mass(int(n0), E, M)
        if cm is not None and cm >= 1 - 1e-9:
            fo.write(f"{k}\tCERT\n"); fo.flush(); continue
        lb, ub, l = rigid.from_cubic_matching(int(n0), E, set(M)).gap()
        fo.write(f"{k}\t{lb:.9f}\t{ub:.9f}\n"); fo.flush()
        if lb > best:
            best = lb; print(f"#{k} uncertified gap {lb:.6f}", flush=True)
print('best uncertified', best)
