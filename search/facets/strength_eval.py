#!/usr/bin/env python3
"""Exact metric-gap & facet strength evaluator (Goemans 1995 TT form + metric closure).

Evaluates OPT(c) / SEP(c) for:
  - calibration checks: crown k=2 (11/10), 3-path n=9 (7/6), 3-path n=15 (11/9);
  - binested cut-metric constructions (two crossing nested handle chains + teeth);
  - multi-handle GDP / non-tree bipartition / ladder-style constructions;
  - coordinate ascent over cut-metric weights c = sum w_S delta(S) seeded from 3-path.
"""
import itertools
import os
import random
import sys
import time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'engine'))

import core  # noqa: E402


def cutcoef(n, weighted_sets):
    a = np.zeros((n, n), dtype=float)
    for w, S in weighted_sets:
        S = set(S)
        for i in range(n):
            for j in range(i + 1, n):
                if (i in S) != (j in S):
                    a[i, j] += w
                    a[j, i] += w
    return a


def tighten(a):
    """Tight triangular (TT) shift via degree multiples. Preserves OPT - SEP gap for valid STSP facets."""
    n = len(a)
    lam = np.zeros(n)
    for v in range(n):
        best = np.inf
        for i in range(n):
            if i == v:
                continue
            for k in range(i + 1, n):
                if k == v:
                    continue
                val = a[i, v] + a[v, k] - a[i, k]
                if val < best:
                    best = val
        lam[v] = -0.5 * best
    a2 = a + lam[:, None] + lam[None, :]
    np.fill_diagonal(a2, 0.0)
    return a2


def metric_closure(a):
    """Floyd-Warshall metric closure of nonnegative symmetric matrix a."""
    n = len(a)
    d = np.maximum(np.asarray(a, float), 0.0).copy()
    np.fill_diagonal(d, 0.0)
    for k in range(n):
        d = np.minimum(d, d[:, k:k + 1] + d[k:k + 1, :])
    return d


def eval_metric_gap(c):
    """Exact OPT(c) / SEP(c) for metric c (using hk.c for n<=19, concorde for n>=20)."""
    c = np.asarray(c, float)
    c = 0.5 * (c + c.T)
    np.fill_diagonal(c, 0.0)
    sep_val, _ = core.sep(c)
    opt_val, _ = core.tsp(c)
    return opt_val / sep_val, opt_val, sep_val


def crown_k2():
    """Goemans crown k=2, n=8 (strength 11/10)."""
    n = 8
    a = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            d = min(abs(i - j), n - abs(i - j))
            w = 2 if d == 4 else (2 + d)
            a[i, j] = a[j, i] = w
    return a


def path_3reg(p):
    """p-regular 3-path configuration on n = 3*p vertices (Goemans cut-metric representation):
    weight 1/(p-1) on each full path set, and weight 1/(p-1) on each cross-path level prefix L_m."""
    n = 3 * p
    sets = []
    w = 1.0 / (p - 1)
    for i in range(3):
        verts = {i * p + j for j in range(p)}
        sets.append((w, verts))
    for m in range(1, p):
        Lm = {i * p + j for i in range(3) for j in range(m)}
        sets.append((w, Lm))
    return cutcoef(n, sets)


def calibrate():
    checks = [
        ("crown_k2_n8", crown_k2(), 11 / 10),
        ("3path_n9", path_3reg(3), 7 / 6),
        ("3path_n15", path_3reg(5), 11 / 9),
    ]
    for name, a, expected in checks:
        c = metric_closure(tighten(a))
        ratio, opt_v, sep_v = eval_metric_gap(c)
        diff = abs(ratio - expected)
        print(f"[cal] {name:12s}: opt={opt_v:.6f} sep={sep_v:.6f} ratio={ratio:.7f} expected={expected:.7f}", flush=True)
        assert diff < 1e-6, (name, ratio, expected)


def binested_instances():
    """Construct crossing nested handle chains H1..Hp and K1..Kq + teeth/cells."""
    out = []
    # Grid of p x q cells, each cell has c nodes; H_i = rows 0..i, K_j = cols 0..j
    for p, q, cell_sz in [(3, 3, 2), (4, 3, 2), (3, 3, 3)]:
        n = p * q * cell_sz
        def cell(r, c):
            off = (r * q + c) * cell_sz
            return list(range(off, off + cell_sz))
        for w_mode in ('uniform', 'skew', 'with_teeth'):
            sets = []
            for r in range(p - 1):
                H = [v for rr in range(r + 1) for c in range(q) for v in cell(rr, c)]
                w = 1.0 if w_mode != 'skew' else float(r + 1)
                sets.append((w, H))
            for c in range(q - 1):
                K = [v for r in range(p) for cc in range(c + 1) for v in cell(r, cc)]
                w = 1.0 if w_mode != 'skew' else float(c + 1)
                sets.append((w, K))
            if w_mode == 'with_teeth':
                for r in range(p):
                    for c in range(q):
                        sets.append((1.0, cell(r, c)))
                # add diagonal and boundary teeth
                for i in range(min(p, q)):
                    T = cell(i, i) + cell((i + 1) % p, i)
                    sets.append((1.0, T))
            a = metric_closure(tighten(cutcoef(n, sets)))
            out.append((f"binest_{p}x{q}x{cell_sz}_{w_mode}", a))
    return out


def gdp_and_bipartition_instances():
    """Multi-handle non-tree bipartition / GDP / ladder-negative-cross instances (n=16..24)."""
    out = []
    # 1) K4 handle-tooth skeleton: 4 handles, 6 pairwise nondegenerate teeth (1 vertex per H_i cap T_e + 1 outside)
    # Wait: K4 handles (4) + 6 teeth (2 intersections each -> 12) + 6 outside -> 18 vertices!
    n = 18
    H = [set() for _ in range(4)]
    T = [set() for _ in range(6)]
    pairs = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    v = 0
    for ti, (a, b) in enumerate(pairs):
        H[a].add(v); T[ti].add(v); v += 1
        H[b].add(v); T[ti].add(v); v += 1
        T[ti].add(v); v += 1  # outside vertex
    sets = [(1.0, h) for h in H] + [(1.0, t) for t in T]
    out.append(("bip_K4_nondeg_18", metric_closure(tighten(cutcoef(n, sets)))))

    # Variant with negative cross-terms (ladder-style) and degenerate teeth (weight 2)
    sets_deg = [(1.0, h) for h in H] + [(2.0 if i < 2 else 1.0, t) for i, t in enumerate(T)]
    a_lad = cutcoef(n, sets_deg)
    # subtract 2 on edges between H0\T and H1\T? Use pairs[0] endpoints
    u0, u1 = 0, 1
    a_lad[u0, u1] = max(0.0, a_lad[u0, u1] - 2.0)
    a_lad[u1, u0] = a_lad[u0, u1]
    out.append(("gdp_K4_deg_lad_18", metric_closure(tighten(a_lad))))

    # 2) Petersen 10-vertex skeleton as handle-tooth incidence (or 5 handles, 5 edges -> 2-regular)
    # Use 4 handles, 3-regular K4+doubled (each handle meets 3 or 5 teeth): K4 + 4 pendant teeth
    # 4 handles, 6 shared teeth + 4 pendant teeth (each handle meets 3+1=4? Wait: need odd! So 6 shared + 0 pendant -> 3 each!)
    # Wait: K4 already has degree 3 at each handle! Let's also build prism (6 handles, 9 teeth -> n=18 or degenerate n=18)
    # Prism of 6 handles, 9 teeth (2 intersections + 0 outside = 18 vertices, weight 2 on teeth):
    prism_edges = [(0, 1), (1, 2), (0, 2), (3, 4), (4, 5), (3, 5), (0, 3), (1, 4), (2, 5)]
    Hp = [set() for _ in range(6)]
    Tp = [set() for _ in range(9)]
    v = 0
    for ti, (a, b) in enumerate(prism_edges):
        Hp[a].add(v); Tp[ti].add(v); v += 1
        Hp[b].add(v); Tp[ti].add(v); v += 1
    sets_p = [(1.0, h) for h in Hp] + [(2.0, t) for t in Tp]
    out.append(("bip_prism_deg_18", metric_closure(tighten(cutcoef(18, sets_p)))))

    # 3) Asymmetric/twisted 3-path + cross-handles (n=18: 3 paths of 6)
    a3 = path_3reg(6)
    cross_sets = [(1.0, {0, 1, 6, 7, 12, 13}), (1.0, {2, 3, 8, 9, 14, 15}), (1.0, {4, 5, 10, 11, 16, 17})]
    out.append(("path3_cross3_18", metric_closure(tighten(a3 + cutcoef(18, cross_sets)))))
    out.append(("path3_halfcross_18", metric_closure(tighten(a3 + 0.5 * cutcoef(18, cross_sets)))))
    return out


def optimize_cut_metric(n=18, steps=120, seed=0):
    """Coordinate/random ascent over cut-metric weights c = sum w_S delta(S), w_S >= 0,
    seeded from the 3-path configuration on n vertices (n divisible by 3)."""
    rng = random.Random(seed)
    p = n // 3
    # Build candidate cut library: all singleton/path segments, all path prefixes, random 2- and 3-path cross cuts
    cuts = []
    weights = []
    # Seed from exact Goemans 3-path cuts
    w = 1.0 / (p - 1)
    for i in range(3):
        verts = [i * p + j for j in range(p)]
        cuts.append(set(verts))
        weights.append(w)
        for j in range(p):
            cuts.append({verts[j]})
            weights.append(0.0)
        for a in range(p):
            for b in range(a + 2, p + 1):
                S = set(verts[a:b])
                if len(S) < p:
                    cuts.append(S)
                    weights.append(0.0)
    for m in range(1, p):
        cuts.append({i * p + j for i in range(3) for j in range(m)})
        weights.append(w)
    # Cross-path cuts
    for _ in range(40):
        S = set()
        for i in range(3):
            k = rng.randint(1, p - 1)
            S.update(rng.sample([i * p + j for j in range(p)], k))
        if 2 <= len(S) <= n - 2:
            cuts.append(S)
            weights.append(0.0)

    weights = np.array(weights, float)
    cut_mats = [cutcoef(n, [(1.0, S)]) for S in cuts]
    c_cur = sum(w * M for w, M in zip(weights, cut_mats))
    best_r, _, _ = eval_metric_gap(c_cur)
    init_r = best_r
    for it in range(steps):
        idx = rng.randrange(len(cuts))
        delta = rng.choice([-0.15, -0.05, 0.05, 0.15, 0.3]) * (1.0 / max(1, p - 1))
        nw = max(0.0, weights[idx] + delta)
        if abs(nw - weights[idx]) < 1e-12:
            continue
        c_try = c_cur + (nw - weights[idx]) * cut_mats[idx]
        if c_try.max() <= 1e-12:
            continue
        r, _, _ = eval_metric_gap(c_try)
        if r > best_r + 1e-7:
            best_r = r
            weights[idx] = nw
            c_cur = c_try
            print(f"  [opt n={n} it={it}] NEW BEST ratio={best_r:.7f} (init {init_r:.7f})", flush=True)
    return init_r, best_r


def main():
    os.makedirs(os.path.join(HERE, 'out'), exist_ok=True)
    t0 = time.time()
    calibrate()
    out_path = os.path.join(HERE, 'out', 'facet_strengths.tsv')
    with open(out_path, 'w') as fo:
        fo.write("# name\tn\topt\tsep\tratio\n")
        for name, a in binested_instances() + gdp_and_bipartition_instances():
            n = len(a)
            ratio, opt_v, sep_v = eval_metric_gap(a)
            fo.write(f"{name}\t{n}\t{opt_v:.6f}\t{sep_v:.6f}\t{ratio:.7f}\n")
            print(f"{name:24s} n={n:2d} opt={opt_v:.4f} sep={sep_v:.4f} ratio={ratio:.7f} ({time.time()-t0:.1f}s)",
                  flush=True)
            if ratio > 1.333334:
                print(f"!!! FACET BREAKTHROUGH {name}: ratio={ratio:.7f}", flush=True)
        for n, steps in [(15, 80), (18, 80)]:
            init_r, best_r = optimize_cut_metric(n=n, steps=steps, seed=n)
            fo.write(f"opt_cut_n{n}\t{n}\t0\t0\t{best_r:.7f}\n")
            print(f"opt_cut_n{n}: init={init_r:.7f} best={best_r:.7f} ({time.time()-t0:.1f}s)", flush=True)


if __name__ == '__main__':
    main()
