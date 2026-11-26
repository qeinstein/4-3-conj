#!/usr/bin/env python3
"""Seed LP for children whose x=1 edges are subdivided s times (stays a SEP-vertex child; VVBM L3 direction:
stretching 1-paths never lowers gaps).  HEURISTIC per-child accounting as in seed.py.
usage: seed_sub.py <s> <child idx,...>"""
import json
import os
import sys
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from seed import seed_lp, summarize  # noqa: E402


def subdivide(c, s):
    m = c["m"]
    E, X = [], []
    nxt = m
    for (u, v), w in zip(c["E"], c["x"]):
        if Fraction(w) == 1 and s > 0:
            chain = [u] + list(range(nxt, nxt + s)) + [v]
            nxt += s
            for a, b in zip(chain, chain[1:]):
                E.append((a, b)); X.append(1.0)
        else:
            E.append((u, v)); X.append(float(Fraction(w)))
    return nxt, E, X


if __name__ == "__main__":
    s = int(sys.argv[1])
    kids = json.load(open(os.path.join(HERE, "out", "children.json")))
    with open(os.path.join(HERE, "out", f"seed_sub{s}.jsonl"), "a") as fo:
        for i in map(int, sys.argv[2].split(",")):
            c = kids[i]
            m, E, X = subdivide(c, s)
            if m > 14:
                print(i, "skip m", m); continue
            lb, ub, l, bb = seed_lp(m, E, X, c["terms"])
            sm = summarize(m, E, X, c["terms"], l, bb)
            fo.write(json.dumps(dict(i=i, s=s, m=m, lb=lb, ub=ub, b=bb, r=sm["r"], mm=sm["mm"])) + "\n"); fo.flush()
            print(f"child {i} sub{s} m={m}: seed ratio {lb:.6f} (ub {ub:.6f}) r={sm['r']:.4f} m={sm['mm']:.4f} b={bb:.4f}",
                  flush=True)
