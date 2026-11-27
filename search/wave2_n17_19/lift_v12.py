#!/usr/bin/env python3
"""Workstream 2D-1: Lift non-half-integral bonndata n=12 vertices to n=17,18,19 and evaluate exact metric gap."""
import json
import math
import os
import random
import sys
import time
from fractions import Fraction

import networkx as nx
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'engine'))
sys.path.insert(0, os.path.join(ROOT, 'search'))

import core  # noqa: E402
import rigid  # noqa: E402
from run_bonndata import parse_boyd, iter_vertices  # noqa: E402


def verify_sep(n, E, xf):
    deg = [Fraction(0)] * n
    for (u, v), w in zip(E, xf):
        if w <= 0 or w > 1:
            return False, f"bad weight {w}"
        deg[u] += w
        deg[v] += w
    if any(d != 2 for d in deg):
        return False, "degree != 2"
    W = np.zeros((n, n))
    for (u, v), w in zip(E, xf):
        W[u, v] += float(w)
        W[v, u] += float(w)
    mc, _ = core.mincut_float(n, W)
    if mc < 2.0 - 1e-9:
        return False, f"mincut {mc:.6f}"
    return True, "ok"


def has_3arm_cut(n, E, xf):
    """True if there is a nontrivial 3-cut of x=1 edges (possible prism attractor)."""
    ones = [i for i, w in enumerate(xf) if w == 1]
    if len(ones) < 3:
        return False
    import itertools
    for e1, e2, e3 in itertools.combinations(ones, 3):
        cut = {e1, e2, e3}
        adj = [[] for _ in range(n)]
        for i, (u, v) in enumerate(E):
            if i not in cut:
                adj[u].append(v)
                adj[v].append(u)
        seen = [False] * n
        seen[0] = True
        q = [0]
        for v in q:
            for w in adj[v]:
                if not seen[w]:
                    seen[w] = True
                    q.append(w)
        if 3 <= len(q) <= n - 3:
            return True
    return False


def blowup_deg3(n, E, xf, v):
    """Replace degree-3 vertex v (nbrs u0, u1, u2 with weights a,b,c summing to 2)
    by triangle (v, n, n+1) with internal weights (c, b, a)."""
    inc = [(i, E[i][1] if E[i][0] == v else E[i][0], xf[i]) for i in range(len(E)) if v in E[i]]
    if len(inc) != 3:
        return None
    (i0, u0, a), (i1, u1, b), (i2, u2, c) = inc
    # Check distinct neighbors & internal weights in (0, 1]
    if len({u0, u1, u2}) != 3:
        return None
    # New vertices: v gets u0 (a), v1=n gets u1 (b), v2=n+1 gets u2 (c)
    # Edges on triangle: (v, v1)=c, (v, v2)=b, (v1, v2)=a => deg(v)=a+c+b=2, etc.!
    new_E, new_x = [], []
    drop = {i0, i1, i2}
    for i, (e, w) in enumerate(zip(E, xf)):
        if i not in drop:
            new_E.append(e)
            new_x.append(w)
    v1, v2 = n, n + 1
    new_E.extend([(min(v, u0), max(v, u0)), (min(v1, u1), max(v1, u1)), (min(v2, u2), max(v2, u2)),
                  (v, v1), (v, v2), (v1, v2)])
    new_x.extend([a, b, c, c, b, a])
    return n + 2, new_E, new_x


def split_deg4_2(n, E, xf, v):
    """Split degree-4 vertex v into (v, n) joined by edge w=c+d if some partition has a+b=1 (so w=1)
    or a+b <= 1 and c+d <= 1 (w = 2-a-b = c+d <= 1, only valid if c+d==1 else cut {v, n} could be < 2... wait:
    if c+d < 1, cut separating one edge pair isn't 2; actually for {v} degree is 2 and {n} degree is 2, wait
    is mincut preserved?! Splitting a degree-4 vertex v into (v, n) joined by w = c+d keeps mincut>=2 iff
    NO subset S containing v (and not n) drops below 2. Since w=c+d equals capacity to n, moving across n
    only affects cuts separating u0,u1 from u2,u3 across S: let's ONLY do blowup_deg3 or subdivide_1edge, OR
    always verify exact mincut >= 2 afterwards!)."""
    inc = [(i, E[i][1] if E[i][0] == v else E[i][0], xf[i]) for i in range(len(E)) if v in E[i]]
    if len(inc) != 4:
        return None
    import itertools
    drop = {inc[k][0] for k in range(4)}
    cands = []
    for p in itertools.combinations(range(4), 2):
        q = [k for k in range(4) if k not in p]
        s1 = inc[p[0]][2] + inc[p[1]][2]
        s2 = inc[q[0]][2] + inc[q[1]][2]
        w = 2 - s1  # == s2
        if 0 < w <= 1:
            new_E = [e for i, e in enumerate(E) if i not in drop]
            new_x = [wv for i, wv in enumerate(xf) if i not in drop]
            v1 = n
            for k in p:
                u = inc[k][1]
                new_E.append((min(v, u), max(v, u)))
                new_x.append(inc[k][2])
            for k in q:
                u = inc[k][1]
                new_E.append((min(v1, u), max(v1, u)))
                new_x.append(inc[k][2])
            new_E.append((v, v1))
            new_x.append(w)
            ok, _ = verify_sep(n + 1, new_E, new_x)
            if ok:
                cands.append((n + 1, new_E, new_x))
    return cands


def blowup_deg4_cycle(n, E, xf, v):
    """Replace degree-4 vertex v by 4-cycle if alternating condition allows 4 weights in (0,1]."""
    inc = [(i, E[i][1] if E[i][0] == v else E[i][0], xf[i]) for i in range(len(E)) if v in E[i]]
    if len(inc) != 4:
        return None
    # Try pairing: v gets u0, v1 gets u1, v2 gets u2, v3 gets u3
    # w01 + w30 = 2 - a0, w01 + w12 = 2 - a1, w12 + w23 = 2 - a2, w23 + w30 = 2 - a3 => needs a0+a2 == a1+a3 (both 1)
    import itertools
    drop = {inc[k][0] for k in range(4)}
    for perm in itertools.permutations(range(4)):
        if perm[0] != 0:
            continue
        a = [inc[k][2] for k in perm]
        if a[0] + a[2] != 1:
            continue
        # w01 = 1 - a1? check: try w01 = a2? Let's parametrize w30 = 1 - a0 + t -> simplest:
        # w01 = a2, w12 = a3, w23 = a0, w30 = a1 -> w01+w30 = a2+a1; since a0+a2=1 and a1+a3=1, need a2+a1 = 2-a0 => works only if a1=a3? No:
        # Take w01 = 1 - a0 (so w30 = 1), wait then w12 = 2 - a1 - (1 - a0) = 1 + a0 - a1. Try all simple grid offsets:
        w30_try = [Fraction(1, 2), a[1], a[3], 1 - a[0]]
        for w30 in w30_try:
            w01 = 2 - a[0] - w30
            w12 = 2 - a[1] - w01
            w23 = 2 - a[2] - w12
            ws = [w01, w12, w23, w30]
            if all(0 < w <= 1 for w in ws):
                vs = [v, n, n + 1, n + 2]
                new_E = [e for i, e in enumerate(E) if i not in drop]
                new_x = [wv for i, wv in enumerate(xf) if i not in drop]
                for idx_k, k in enumerate(perm):
                    u = inc[k][1]
                    new_E.append((min(vs[idx_k], u), max(vs[idx_k], u)))
                    new_x.append(inc[k][2])
                for j in range(4):
                    a_, b_ = vs[j], vs[(j + 1) % 4]
                    new_E.append((min(a_, b_), max(a_, b_)))
                    new_x.append(ws[j])
                ok, _ = verify_sep(n + 3, new_E, new_x)
                if ok:
                    return n + 3, new_E, new_x
    return None


def main():
    denom4 = '--denom4' in sys.argv
    t0 = time.time()
    rng = random.Random(2027 if denom4 else 2026)
    p12 = os.path.join(ROOT, 'data', 'bonndata', 'vertices', 'vertices12.txt')

    # Pick diverse NHI vertices with |E| >= 19 and no 3-arm cut
    seeds = []
    seen_denoms = {}
    for idx, line in iter_vertices(p12):
        n, E, xf = parse_boyd(line, n=12)
        if len(E) < 19:
            continue
        lcm = 1
        for v in xf:
            lcm = math.lcm(lcm, v.denominator)
        if denom4:
            if lcm < 4 or lcm % 2 != 0:
                continue
        else:
            if lcm <= 2:
                continue
        if has_3arm_cut(n, E, xf):
            continue
        # bucket by (lcm, len(E))
        b = (lcm, len(E))
        if seen_denoms.get(b, 0) < 4:
            seen_denoms[b] = seen_denoms.get(b, 0) + 1
            seeds.append((idx, n, E, xf, lcm))
        if len(seeds) >= 60:
            break
    print(f"Selected {len(seeds)} diverse {'denom4' if denom4 else 'NHI'} prism-free n=12 seeds ({time.time()-t0:.1f}s)", flush=True)

    max_pts = 30 if denom4 else 36
    lifted = []
    seen_hash = set()
    for sidx, n0, E0, xf0, lcm in seeds:
        added_seed = 0
        for trial in range(10):
            if denom4 and added_seed >= 2:
                break
            n, E, xf = n0, list(E0), list(xf0)
            target = rng.choice([17, 18] if denom4 else [17, 17, 18, 18, 19])
            steps = 0
            while n < target and steps < 10:
                steps += 1
                deg = [0] * n
                for u, v in E:
                    deg[u] += 1; deg[v] += 1
                # Pick random vertex to expand
                rem = target - n
                cands = []
                if rem >= 3:
                    for v in range(n):
                        if deg[v] == 4:
                            res = blowup_deg4_cycle(n, E, xf, v)
                            if res is not None:
                                cands.append(res)
                                break
                if rem >= 2:
                    d3 = [v for v in range(n) if deg[v] == 3]
                    rng.shuffle(d3)
                    for v in d3[:3]:
                        res = blowup_deg3(n, E, xf, v)
                        if res is not None:
                            cands.append(res)
                if rem >= 1:
                    d4 = [v for v in range(n) if deg[v] == 4]
                    rng.shuffle(d4)
                    for v in d4[:3]:
                        cands.extend(split_deg4_2(n, E, xf, v) or [])
                if not cands:
                    break
                n, E, xf = rng.choice(cands)
            allowed_n = (17, 18) if denom4 else (17, 18, 19)
            if n not in allowed_n:
                continue
            if has_3arm_cut(n, E, xf):
                continue
            ok, _ = verify_sep(n, E, xf)
            if not ok:
                continue
            G = nx.Graph()
            for (u, v), w in zip(E, xf):
                G.add_edge(u, v, w=str(w))
            h = nx.weisfeiler_lehman_graph_hash(G, edge_attr='w', iterations=4)
            if h in seen_hash:
                continue
            seen_hash.add(h)
            lifted.append((f"v12#{sidx}", n, E, xf, lcm))
            added_seed += 1
            if len(lifted) >= max_pts:
                break
        if len(lifted) >= max_pts:
            break

    print(f"Generated {len(lifted)} unique prism-free lifted SEP points ({time.time()-t0:.1f}s)", flush=True)

    out_dir = os.path.join(HERE, 'out')
    os.makedirs(out_dir, exist_ok=True)
    tsv_path = os.path.join(out_dir, 'lift_v12_d4.tsv' if denom4 else 'lift_v12.tsv')

    best = 0.0
    rows = []
    cap_s = 300 if denom4 else 360
    for li, (src, n, E, xf, lcm) in enumerate(lifted):
        if time.time() - t0 > cap_s:
            print(f"[lift_v12] {cap_s}s time cap reached at {li}/{len(lifted)}", flush=True)
            break
        t_one = time.time()
        x = [float(w) for w in xf]
        mi = 150 if denom4 else (85 if n == 19 else 110)
        tl = 1e-5 if denom4 else 1e-4
        g, l_best, _ = core.gap_of_point(n, E, x, max_iter=mi, tol=tl)
        n_rig = sum(1 for w in xf if w == 1)
        frac_share = sum(x[i] * l_best[i] for i in range(len(E)) if xf[i] < 1)
        dt = time.time() - t_one
        if g > best + 1e-6:
            best = g
            print(f"[{li}/{len(lifted)}] {src} -> n={n} m={len(E)} lcm={lcm} NEW BEST gap={g:.6f} fs={frac_share:.3f} ({dt:.1f}s)", flush=True)
        if g > 4.0 / 3.0 + 1e-6:
            print(f"!!! ABOVE 4/3 IN LIFT_V12: {src} n={n} gap={g:.7f}", flush=True)
            json.dump({'src': src, 'n': n, 'E': E, 'x': [str(w) for w in xf], 'l': list(map(float, l_best)), 'gap': g},
                      open(os.path.join(out_dir, f'ABOVE_lift_{li}.json'), 'w'))
        rows.append((g, src, n, len(E), lcm, n_rig, frac_share, E, xf, l_best))
        if (li + 1) % 10 == 0:
            print(f"progress {li+1}/{len(lifted)} ({time.time()-t0:.1f}s) best={best:.6f}", flush=True)

    rows.sort(key=lambda r: -r[0])
    # Polish top 5
    polished = []
    for r in rows[:5]:
        g, src, n, m, lcm, n_rig, fs, E, xf, l_best = r
        x = [float(w) for w in xf]
        gp, lp, _ = core.gap_of_point(n, E, x, max_iter=250 if denom4 else 160, tol=1e-7 if denom4 else 1e-6, init_l=l_best)
        fsp = sum(x[i] * lp[i] for i in range(len(E)) if xf[i] < 1)
        polished.append((gp, src, n, m, lcm, n_rig, fsp, E, xf, lp))
    with open(tsv_path, 'w') as fo:
        fo.write("# src\tn\tm\tlcm\tnrig\tgap\tfrac_share\n")
        for r in rows:
            fo.write(f"{r[1]}\t{r[2]}\t{r[3]}\t{r[4]}\t{r[5]}\t{r[0]:.6f}\t{r[6]:.4f}\n")
    top_json = [
        {'src': r[1], 'n': r[2], 'E': r[7], 'x': [str(w) for w in r[8]], 'l': list(map(float, r[9])), 'gap': r[0], 'frac_share': r[6]}
        for r in polished
    ]
    json.dump(top_json, open(os.path.join(out_dir, 'top_lifted_d4.json' if denom4 else 'top_lifted.json'), 'w'))
    print(f"DONE lift_v12{'_d4' if denom4 else ''}: {len(lifted)} points in {time.time()-t0:.1f}s, best={max(best, max(r[0] for r in polished) if polished else 0):.6f}", flush=True)


if __name__ == '__main__':
    main()
