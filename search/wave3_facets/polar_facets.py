#!/usr/bin/env python3
"""Workstream 3B-2(4): Polar-extracted non-template GTSP(10..12) metrics + edge stretching (n=14..19)."""
import json
import math
import os
import sys
import time
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'engine'))
sys.path.insert(0, os.path.join(ROOT, 'search'))
sys.path.insert(0, os.path.join(ROOT, 'search', 'facets'))
sys.path.insert(0, os.path.join(ROOT, 'search', 'wave2_n17_19'))

import core  # noqa: E402
from run_bonndata import parse_boyd, iter_vertices  # noqa: E402
from strength_eval import tighten, metric_closure  # noqa: E402
from lift_v12 import has_3arm_cut  # noqa: E402


def subdivide_metric(n, E, l, sub_edges, k_sub=2):
    """Subdivide selected edges (u, v) in E of length l_e into k_sub equal segments,
    keeping shortest-path closure -> metric on n + (k_sub-1)*len(sub_edges) vertices."""
    new_n = n
    adj_edges = []
    sub_set = set(sub_edges)
    for ei, (u, v) in enumerate(E):
        w = max(float(l[ei]), 1e-6)
        if ei not in sub_set:
            adj_edges.append((u, v, w))
        else:
            prev = u
            seg = w / k_sub
            for s in range(k_sub - 1):
                mid = new_n
                new_n += 1
                adj_edges.append((prev, mid, seg))
                prev = mid
            adj_edges.append((prev, v, seg))
    A = np.full((new_n, new_n), np.inf)
    np.fill_diagonal(A, 0.0)
    for u, v, w in adj_edges:
        if w < A[u, v]:
            A[u, v] = A[v, u] = w
    for k in range(new_n):
        A = np.minimum(A, A[:, k:k + 1] + A[k:k + 1, :])
    return new_n, A


def main():
    t0 = time.time()
    seeds = []
    seen_buckets = {}
    for nv in (10, 11, 12):
        p = os.path.join(ROOT, 'data', 'bonndata', 'vertices', f'vertices{nv}.txt')
        for idx, line in iter_vertices(p):
            n, E, xf = parse_boyd(line, n=nv)
            lcm = 1
            for v in xf:
                lcm = math.lcm(lcm, v.denominator)
            if lcm <= 2 or has_3arm_cut(n, E, xf):
                continue
            b = (nv, lcm)
            cap = 6 if nv <= 11 else 20
            if seen_buckets.get(b, 0) < cap:
                seen_buckets[b] = seen_buckets.get(b, 0) + 1
                seeds.append((f"v{nv}#{idx}", n, E, xf, lcm))
            if len(seeds) >= 45:
                break
        if len(seeds) >= 45:
            break
    print(f"Loaded {len(seeds)} prism-free NHI polar seeds ({time.time()-t0:.1f}s)", flush=True)

    out_dir = os.path.join(HERE, 'out')
    os.makedirs(out_dir, exist_ok=True)
    tsv_path = os.path.join(out_dir, 'polar_facets.tsv')

    rows = []
    best = 0.0
    for si, (src, n, E, xf, lcm) in enumerate(seeds):
        if time.time() - t0 > 300:
            break
        x = [float(w) for w in xf]
        gap0, l_best, _ = core.gap_of_point(n, E, x, max_iter=200, tol=1e-6)
        c0 = metric_closure(tighten(core.closure(n, E, l_best)[0]))
        sep0, _ = core.sep(c0)
        opt0, _ = core.tsp(c0)
        r0 = opt0 / sep0
        rows.append((f"{src}_base", n, lcm, opt0, sep0, r0, 0))
        if r0 > best + 1e-6:
            best = r0
            print(f"[{src}] base n={n} r={r0:.6f}", flush=True)

        # Pick longest positive edges (rigid + fractional) to stretch up to n<=19
        order_e = sorted(range(len(E)), key=lambda i: -l_best[i])
        pos_e = [i for i in order_e if l_best[i] > 1e-4]
        if not pos_e:
            continue
        max_add = 19 - n
        for tag, edges_sub, ks in [
            ('top2_k2', pos_e[:min(2, max_add)], 2),
            ('top4_k2', pos_e[:min(4, max_add)], 2),
            ('top2_k3', pos_e[:min(2, max_add // 2)], 3),
        ]:
            if not edges_sub:
                continue
            ns, A = subdivide_metric(n, E, l_best, edges_sub, k_sub=ks)
            if ns > 19:
                continue
            cs = metric_closure(tighten(A))
            seps, Xs = core.sep(cs)
            opts, _ = core.tsp(cs)
            rs = opts / seps
            is_nhi = int(np.any(np.abs(2 * Xs - np.round(2 * Xs)) > 1e-4))
            rows.append((f"{src}_{tag}", ns, lcm, opts, seps, rs, is_nhi))
            if rs > best + 1e-6:
                best = rs
                print(f"[{src}_{tag}] n={ns} NEW BEST r={rs:.6f} nhi={is_nhi}", flush=True)
            if rs > 4.0 / 3.0 + 1e-6:
                print(f"!!! ALERT POLAR FACET > 4/3: {src}_{tag} r={rs:.7f}", flush=True)
                json.dump({'src': src, 'tag': tag, 'n': ns, 'cost': np.rint(cs * 10000).astype(int).tolist(), 'ratio': rs},
                          open(os.path.join(out_dir, f'ALERT_polar_{si}_{tag}.json'), 'w'))

    rows.sort(key=lambda r: -r[5])
    with open(tsv_path, 'w') as fo:
        fo.write("# name\tn\tlcm\tOPT\tSEP\tratio\tnhi\n")
        for r in rows:
            fo.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]:.6f}\t{r[4]:.6f}\t{r[5]:.7f}\t{r[6]}\n")
    print(f"DONE polar_facets: {len(rows)} metrics in {time.time()-t0:.1f}s, best={best:.7f}", flush=True)


if __name__ == '__main__':
    main()
