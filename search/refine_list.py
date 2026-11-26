#!/usr/bin/env python3
"""theta-refinement (rigid.refine) on selected template indices. usage: refine_list.py templates.txt idx1 idx2 ..."""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'engine'))
import rigid
lines = open(sys.argv[1]).read().splitlines()
for k in map(int, sys.argv[2:]):
    n0, es, ms = [p.strip() for p in lines[k].split(';')]
    E = [tuple(map(int, e.split('-'))) for e in es.split()]; M = set(map(int, ms.split()))
    g, x, l = rigid.refine(rigid.from_cubic_matching(int(n0), E, M), rounds=8)
    print(f"#{k} refined gap {g:.9f}", flush=True)
