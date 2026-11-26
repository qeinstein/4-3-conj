#!/usr/bin/env python3
"""rho-test of DEFECTIVE units: take uncertified templates (square donuts, uncertified n0<=16 templates), cut one arm s-t,
use the rest as a 2-terminal prism arm unit.  rho > 4  ==> counterexample (3 copies in a prism).
usage: defect_units.py templates.txt idx [idx...]"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'engine'))
import chain
lines = open(sys.argv[1]).read().splitlines()
for k in map(int, sys.argv[2:]):
    n0, es, ms = [p.strip() for p in lines[k].split(';')]
    n0 = int(n0)
    E = [tuple(map(int, e.split('-'))) for e in es.split()]; M = set(map(int, ms.split()))
    x = [1.0 if i in M else 0.5 for i in range(len(E))]
    best = (0, None)
    seen = set()
    for a in sorted(M):
        s, t = E[a]
        E2 = E[:a] + E[a+1:]; x2 = x[:a] + x[a+1:]
        rho, ub, l = chain.prism_rho(n0, E2, x2, s, t, max_iter=400)
        rs, _, _ = chain.prism_rho(n0, E2, x2, s, t, max_iter=400, series=True)
        print(f"  #{k} cut arm {E[a]}: rho {rho:.6f} (ub {ub:.6f})  sigma {rs:.6f}", flush=True)
        best = max(best, (rho, E[a]))
    print(f"#{k} best rho {best[0]:.6f} at {best[1]}", flush=True)
