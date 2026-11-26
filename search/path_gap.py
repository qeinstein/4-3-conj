#!/usr/bin/env python3
"""Path-TSP integrality gap r = max_l P/L over path-LP vertices (SEP vertices minus an x=1 edge s-t).
Chain amplifier: TSP gap >= (2P - T2)/(L + P - T2); with r > 3/2 and T2 ~ L this beats 4/3."""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'engine'))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import chain
from run_bonndata import parse_boyd, iter_vertices
path = sys.argv[1]
best = (0, None)
for idx, line in iter_vertices(path):
    n, E, x = parse_boyd(line)
    for k, (e, xv) in enumerate(zip(E, x)):
        if xv != 1: continue
        E2 = E[:k] + E[k+1:]; x2 = [float(v) for v in x[:k] + x[k+1:]]
        r, _, _ = chain.prism_rho(n, E2, x2, *e, max_iter=400, law='P')
        if r > best[0] + 1e-9:
            best = (r, (idx, e))
print(os.path.basename(path), "max path-gap P/L =", round(best[0], 6), "at", best[1])
