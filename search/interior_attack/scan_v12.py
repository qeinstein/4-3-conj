#!/usr/bin/env python3
"""Scan non-half-integral even-denominator primitive gadgets in vertices12.txt,
and non-cubic half-integral primitive gadgets in half_integral_vertices13/14.txt,
specifically targeting law2p > 4, Pmax > 1.5, and breaking the 3.5-interior law (int25 > 3.875).

Usage:
  scan_v12.py v12 <out_tsv> [start] [step]
  scan_v12.py hi13 <out_tsv> [start] [step] [limit]
  scan_v12.py hi14 <out_tsv> [start] [step] [limit]
"""
import math
import os
import sys
import time
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'search'))
sys.path.insert(0, os.path.join(ROOT, 'search', 'gadgethunt'))

from run_bonndata import parse_boyd, iter_vertices  # noqa: E402
import glaw  # noqa: E402
from util import is_primitive, interior_mask  # noqa: E402
from tscan import whash  # noqa: E402


def eval_vertex(n, E, x, idx, fo, best, t0):
    hs = set()
    rec = []
    for k, xv in enumerate(x):
        if abs(xv - 1.0) > 1e-7:
            continue
        h = whash(n, E, x, k)
        if h in hs:
            continue
        hs.add(h)
        g = glaw.gadget_from_sep(n, E, x, k)
        if g.c > 16:
            # cycle space too big for 2^c Gray code
            continue
        l2p = g.maximize(a=(2, 1, 0))
        pmax = g.maximize(a=(1, 0, 0))

        for key, res in [('law2p', l2p), ('Pmax', pmax)]:
            if res[0] > best.get(key, -1.0) + 1e-7:
                best[key] = res[0]
                print(f"[{idx}] edge {E[k]} NEW BEST {key}={res[0]:.7f} (ub {res[1]:.7f}) ({time.time()-t0:.1f}s)",
                      flush=True)
        if l2p[0] > 4.0 + 1e-6 or pmax[0] > 1.5 + 1e-6:
            print(f"!!! ALERT idx={idx} edge {E[k]} law2p={l2p[0]:.7f} pmax={pmax[0]:.7f}", flush=True)
        rec.append(f"{E[k][0]}-{E[k][1]}:{l2p[0]:.6f}/{l2p[1]:.6f}:{pmax[0]:.6f}")
    if rec:
        fo.write(f"{idx}\t{' '.join(rec)}\n")


def main():
    mode = sys.argv[1]
    out_path = sys.argv[2]
    start = int(sys.argv[3]) if len(sys.argv) > 3 else 0
    step = int(sys.argv[4]) if len(sys.argv) > 4 else 1
    limit = int(sys.argv[5]) if len(sys.argv) > 5 else 10**9

    os.makedirs(os.path.dirname(os.path.abspath(out_path)), exist_ok=True)
    if mode == 'v12':
        in_path = os.path.join(ROOT, 'data', 'bonndata', 'vertices', 'vertices12.txt')
    elif mode == 'hi13':
        in_path = os.path.join(ROOT, 'data', 'bonndata', 'half_integral_vertices', 'half_integral_vertices13.txt')
    elif mode == 'hi14':
        in_path = os.path.join(ROOT, 'data', 'bonndata', 'half_integral_vertices', 'half_integral_vertices14.txt')
    else:
        raise ValueError(mode)

    done = set()
    if os.path.exists(out_path):
        with open(out_path) as f:
            for line in f:
                if not line.startswith('#') and line.strip():
                    done.add(int(line.split('\t')[0]))

    t0 = time.time()
    best = {}
    scanned = 0
    matched = 0
    with open(out_path, 'a') as fo:
        if os.path.getsize(out_path) == 0:
            fo.write("# idx\tedge:law2p:pmax:int25:int40\n")
        for idx, line in iter_vertices(in_path):
            if idx % step != start or idx in done:
                continue
            n, E, xf = parse_boyd(line)
            if mode == 'v12':
                lcm = 1
                for v in xf:
                    lcm = math.lcm(lcm, v.denominator)
                if lcm <= 2 or lcm % 2 != 0:
                    continue
                if not any(v == 1 for v in xf):
                    continue
            else:
                # non-cubic half-integral: at least two degree-4 vertices and >=1 x=1 edge
                if not any(v == 1 for v in xf):
                    continue
                deg = [0] * n
                for (u, v) in E:
                    deg[u] += 1; deg[v] += 1
                if sum(1 for d in deg if d >= 4) < 2:
                    continue
            x = [float(v) for v in xf]
            if not is_primitive(n, E, x):
                continue
            matched += 1
            if matched > limit:
                break
            eval_vertex(n, E, x, idx, fo, best, t0)
            scanned += 1
            if scanned % 200 == 0:
                fo.flush()
                print(f"[{mode} s={start}] idx={idx} scanned={scanned} best={best} ({time.time()-t0:.1f}s)", flush=True)
    print(f"DONE {mode} s={start}: scanned={scanned} best={best} ({time.time()-t0:.1f}s)", flush=True)


if __name__ == '__main__':
    main()
