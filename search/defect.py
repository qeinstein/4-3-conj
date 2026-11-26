#!/usr/bin/env python3
"""count nontrivial F-only tight cuts (x(delta S)=2, delta S subset of F, S and complement not a single arm+ends)"""
import sys
import numpy as np
def defect_cuts(n0, E, M):
    Ms = set(M)
    best = []
    ea = np.array([a for a, b in E]); eb = np.array([b for a, b in E])
    isF = np.array([i not in Ms for i in range(len(E))])
    xv = np.where(isF, 0.5, 1.0)
    out = []
    for mask in range(1, 1 << (n0 - 1)):
        ins = np.array([(mask >> v) & 1 for v in range(n0)], bool)
        cut = ins[ea] != ins[eb]
        if abs(xv[cut].sum() - 2) > 1e-9 or not isF[cut].all():
            continue
        k = ins.sum()
        if k <= 2 or n0 - k <= 2:
            continue
        out.append(mask)
    return out
if __name__ == '__main__':
    path, res = sys.argv[1], sys.argv[2:]
    gaps = {}
    for r in res:
        for l in open(r):
            p = l.split('\t'); gaps[int(p[0])] = float(p[1])
    from collections import defaultdict
    stats = defaultdict(list)
    for k, line in enumerate(open(path)):
        if k not in gaps: continue
        n0, es, ms = [p.strip() for p in line.split(';')]
        E = [tuple(map(int, e.split('-'))) for e in es.split()]; M = list(map(int, ms.split()))
        d = len(defect_cuts(int(n0), E, M))
        stats[d > 0].append(gaps[k])
    for key, v in stats.items():
        v = np.array(v); print('has defect cut' if key else 'no defect cut', len(v), 'max gap', v.max(), '#=4/3', (v > 4/3 - 1e-7).sum())
