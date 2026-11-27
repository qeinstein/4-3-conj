#!/usr/bin/env python3
"""Workstream 3B-1 & 3B-2: Path-Stretched Rank-2 & Non-Template GTSP Facet Strength Scan.

Calibrates exact OPT(a_TT)/SEP(a_TT) on crown k=2 (11/10), ladder (N,N, n=10 -> 8/7), 3-path (n=15 -> 11/9),
then evaluates stretched ladders, 3-handle ladders, stretched cyclic bipartitions, and stretched crowns/circlets/Petersen.
"""
import math
import os
import sys
import time
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'engine'))
sys.path.insert(0, os.path.join(ROOT, 'search', 'facets'))

import core  # noqa: E402
from strength_eval import cutcoef, tighten, metric_closure  # noqa: E402


def ladder_base(k_np, deg_flags):
    """Boyd-Cunningham-Queyranne-Wang ladder (lit/facet_strength.md §3 eq. (2)):
    H1, H2 disjoint; pendant T1 (tip w1, cell A), pendant T2 (tip w2, cell B);
    nonpendant teeth T_3..T_{2+k_np}: each has cell1 in H1, cell2 in H2, and tip if deg_flags[j]=='N'."""
    assert (2 + k_np) % 2 == 0 and k_np >= 2
    # Vertices: 0=A (T1&H1), 1=w1 (T1\H1), 2=B (T2&H2), 3=w2 (T2\H2)
    n = 4
    H1 = {0}
    H2 = {2}
    T1 = {0, 1}
    T2 = {2, 3}
    sets_w = []
    # Nonpendant teeth
    for fl in deg_flags:
        c1, c2 = n, n + 1
        H1.add(c1)
        H2.add(c2)
        Tj = {c1, c2}
        if fl == 'N':
            Tj.add(n + 2)
            n += 3
            sets_w.append((1.0, Tj))
        else:
            n += 2
            sets_w.append((2.0, Tj))
    sets_w.extend([(1.0, H1), (1.0, H2), (1.0, T1), (1.0, T2)])
    a = cutcoef(n, sets_w)
    # Subtract 2 on E(A : B)
    a[0, 2] -= 2.0
    a[2, 0] -= 2.0
    return a


def stretched_ladder(p, k_np, deg_flags, c_AB=2.0):
    """Stretch non-pendant teeth into p-step chains between H1 (level 0) and H2 (level p-1):
    Vertices: A=0, w1=1 (pendant at lvl 0), B=2, w2=3 (pendant at lvl p-1),
    for each nonpendant tooth j=0..k_np-1: levels 0..p-1 nodes (c_{j,0}..c_{j,p-1}) + optional tip.
    Nested handle layers L_m (m=0..p-2) contain {A, w1} + nodes with level <= m.
    Also mirror layer H2 = {B} + level p-1 nodes; subtract c_AB on E(A:B)."""
    n = 4
    H2_only = {2}
    T1 = {0, 1}
    T2 = {2, 3}
    levels = [[] for _ in range(p)]
    tooth_sets = []
    for fl in deg_flags:
        T_verts = set()
        for lv in range(p):
            v = n
            n += 1
            levels[lv].append(v)
            T_verts.add(v)
            if lv == p - 1:
                H2_only.add(v)
        if fl == 'N':
            tip = n
            n += 1
            T_verts.add(tip)
            tooth_sets.append((1.0, T_verts))
        else:
            tooth_sets.append((2.0, T_verts))
    sets_w = []
    # Pendant cuts and H2 cut
    sets_w.append((1.0, T1))
    sets_w.append((1.0, T2))
    # Star-style weights: w = 1/(p-1) on nested prefix cuts L_m (0..p-2) and teeth?
    # Wait: at p=2, nested L_0 = H1 (weight 1), plus H2 (weight 1).
    # Generalizing p>=2: weight w_h = 1.0 / (p - 1) on each nested prefix L_m = {0,1} u levels[0..m] (for m=0..p-2),
    # OR weight 1 on H1={0} u levels[0] and H2={2} u levels[p-1] + intermediate path levels!
    # Try star-scaled nested layers: weight 1/(p-1) on L_m for m=0..p-2, plus weight 1/(p-1) on each nonpendant tooth?
    # Better: in ladder (p=2), w(H1)=1, w(H2)=1, w(T1)=1, w(T2)=1, w(T_np)=1, minus c_AB*(A:B).
    # For p >= 2, stretch EACH of the p-1 steps with weight 1/(p-1) on L_m (excluding w1 for m>=1? wait w1 in T1\H1!
    # So H1 = {0} u levels[0]; L_m = {0} u levels[0..m] for m=0..p-2, AND H2 = {2} u levels[p-1]!).
    w_step = 1.0 / (p - 1)
    for m in range(p - 1):
        Lm = {0}
        for lv in range(m + 1):
            Lm.update(levels[lv])
        sets_w.append((w_step, Lm))
    sets_w.append((1.0, H2_only))
    for wt, Ts in tooth_sets:
        # Scale nonpendant tooth weight proportional to w_step or 1.0 (test both via caller if needed; keep wt * w_step for star balance)
        sets_w.append((wt * w_step, Ts))
    a = cutcoef(n, sets_w)
    a[0, 2] -= c_AB * w_step
    a[2, 0] -= c_AB * w_step
    return a


def ladder_3handle():
    """3 handles H0, H1, H2 pairwise joined by degenerate/nondegenerate teeth + interaction terms -2 E(A_i:B_j)."""
    # 3 pendant teeth (A0,w0), (A1,w1), (A2,w2); 3 pairwise shared teeth between (H0,H1), (H1,H2), (H0,H2);
    # plus 1 center tooth meeting all 3 handles -> odd number >= 3 teeth per handle!
    # H0 meets: T_p0, T_01, T_02 (or also T_012 -> 4 is even! Wait: drop T_012 -> each H meets 3 teeth!).
    n = 6  # A0,w0, A1,w1, A2,w2
    H = [{0}, {2}, {4}]
    sets_w = [(1.0, {0, 1}), (1.0, {2, 3}), (1.0, {4, 5})]
    for (i, j) in [(0, 1), (1, 2), (0, 2)]:
        u, v = n, n + 1
        n += 2
        H[i].add(u)
        H[j].add(v)
        sets_w.append((2.0, {u, v}))
    for i in range(3):
        sets_w.append((1.0, H[i]))
    a = cutcoef(n, sets_w)
    for (i, j) in [(0, 2), (2, 4), (0, 4)]:
        a[i, j] -= 2.0
        a[j, i] -= 2.0
    return a


def stretched_c6_bipartition(p):
    """3-handle C6-skeleton bipartition stretched with p-level teeth on the 3 connecting edges H0-H1, H1-H2, H0-H2."""
    # Vertices: 3 pendant teeth (tip + cell in Hi): 6 vertices (0..5)
    # 3 cyclic teeth joining (H0,H1), (H1,H2), (H2,H0), each stretched into p levels + 1 tip
    n = 6
    H = [{0}, {2}, {4}]
    sets_w = [(1.0, {0, 1}), (1.0, {2, 3}), (1.0, {4, 5})]
    w = 1.0 / (p - 1)
    for i, j in [(0, 1), (1, 2), (2, 0)]:
        chain_lvls = []
        T_all = set()
        for lv in range(p):
            v = n; n += 1
            chain_lvls.append(v)
            T_all.add(v)
        tip = n; n += 1
        T_all.add(tip)
        sets_w.append((w, T_all))
        H[i].add(chain_lvls[0])
        H[j].add(chain_lvls[-1])
        # Nested intermediate sets inside tooth (between Hi and Hj)
        for m in range(1, p - 1):
            sets_w.append((w, set(chain_lvls[:m + 1])))
    for i in range(3):
        sets_w.append((w, H[i]))
    return cutcoef(n, sets_w)


def stretched_crown_circlet(k, p):
    """Subdivide every U_i class or edge of crown k=2,3 into p-step chains / double vertices."""
    # Start from Goemans crown k (n_base = 4k): split each U_i edge-level into p-node path with internal distance 1/(p-1)
    n_base = 4 * k
    a_base = np.zeros((n_base, n_base))
    for i in range(n_base):
        for j in range(i + 1, n_base):
            d = min(abs(i - j), n_base - abs(i - j))
            w = 2 * k - 2 if d == 2 * k else (4 * k - 6 + d)
            a_base[i, j] = a_base[j, i] = w
    if p == 1:
        return a_base
    # Path-replace: expand each cluster U_i into {u_{i,0}, u_{i,1}} with cross distance stretched linearly
    n = n_base * p
    a = np.zeros((n, n))
    for i in range(n_base):
        for j in range(n_base):
            for li in range(p):
                for lj in range(p):
                    u = i * p + li
                    v = j * p + lj
                    if u == v:
                        continue
                    if i == j:
                        a[u, v] = abs(li - lj)
                    else:
                        a[u, v] = a_base[i, j] + 0.5 * abs(li - lj)
    return a


def stretched_petersen(sub_k=1):
    """Edge-max hypohamiltonian Petersen (Goemans Thm 8: strength 11/10 at n=10), optionally subdivided."""
    # Petersen edges: outer 5-cycle 0..4, inner pentagram 5..9, spokes i--i+5
    pet_e = set()
    for i in range(5):
        pet_e.add((min(i, (i + 1) % 5), max(i, (i + 1) % 5)))
        pet_e.add((min(5 + i, 5 + (i + 2) % 5), max(5 + i, 5 + (i + 2) % 5)))
        pet_e.add((i, 5 + i))
    if sub_k == 1:
        a = np.full((10, 10), 2.0)
        np.fill_diagonal(a, 0.0)
        for u, v in pet_e:
            a[u, v] = a[v, u] = 1.0
        return a
    # Replace each Petersen vertex i with sub_k vertices in a tiny cluster + metric paths
    n = 10 + 15 * (sub_k - 1) if sub_k > 1 else 10
    if n > 26:
        # Just split first 6 spoke/cycle edges
        n = 16
        a = np.full((n, n), 100.0)
        np.fill_diagonal(a, 0.0)
        for u in range(10):
            for v in range(u + 1, 10):
                w = 1.0 if (u, v) in pet_e else 2.0
                a[u, v] = a[v, u] = w
        nxt = 10
        for u, v in [(0, 5), (1, 6), (2, 7), (3, 8), (4, 9), (0, 1)]:
            w = a[u, v]
            a[u, nxt] = a[nxt, u] = 0.5 * w
            a[v, nxt] = a[nxt, v] = 0.5 * w
            nxt += 1
        return metric_closure(a)
    return metric_closure(np.zeros((10, 10)))


def eval_instance(name, a):
    c = metric_closure(tighten(a))
    sep_val, X = core.sep(c)
    n = c.shape[0]
    if n > 19:
        import concorde  # noqa: E402
        sc = min(10**5, int(2**28 / max(1e-12, c.max())))
        ci = np.rint(c * sc).astype(np.int64)
        _, t, _ = concorde.solve(ci, timeout=20)
        opt_val = float(sum(c[t[i], t[(i + 1) % n]] for i in range(n)))
    else:
        opt_val, _ = core.tsp(c)
    ratio = opt_val / sep_val
    is_nhi = bool(np.any(np.abs(2.0 * X - np.round(2.0 * X)) > 1e-4))
    supp = int((np.triu(X, 1) > 1e-6).sum())
    return ratio, opt_val, sep_val, n, is_nhi, supp, c


def calibrate():
    checks = [
        ("crown_k2_n8", stretched_crown_circlet(2, 1), 11.0 / 10.0),
        ("ladder_NN_n10", ladder_base(2, ['N', 'N']), 8.0 / 7.0),
    ]
    from strength_eval import path_3reg
    checks.append(("3path_n15", path_3reg(5), 11.0 / 9.0))
    for name, a, exp in checks:
        ratio, opt_v, sep_v, n, _, _, _ = eval_instance(name, a)
        print(f"[CAL] {name:14s}: n={n} opt={opt_v:.6f} sep={sep_v:.6f} ratio={ratio:.7f} exp={exp:.7f}", flush=True)
        assert abs(ratio - exp) < 1e-6, (name, ratio, exp)


def main():
    calibrate()
    t0 = time.time()
    cands = []

    # 1. Base & path-stretched ladders (p = 2..5, k_np = 2, 4, deg combos, c_AB sweeps)
    for fls in (['N', 'N'], ['D', 'N'], ['D', 'D'], ['N', 'N', 'N', 'N'], ['D', 'D', 'D', 'D']):
        cands.append((f"lad_base_{''.join(fls)}", ladder_base(len(fls), fls)))
        for p in (2, 3, 4, 5):
            if 4 + len(fls) * (p + 1) <= 26:
                for cab in (0.5, 1.0, 2.0):
                    cands.append((f"slad_p{p}_{''.join(fls)}_c{cab}", stretched_ladder(p, len(fls), fls, c_AB=cab)))
    cands.append(("ladder_3h", ladder_3handle()))

    # 2. Stretched cyclic C6 bipartitions (p = 2..5)
    for p in (2, 3, 4, 5):
        cands.append((f"st_c6_p{p}", stretched_c6_bipartition(p)))

    # 3. Stretched crowns & hypohamiltonian Petersen
    cands.append(("crown_k2_p2", stretched_crown_circlet(2, 2)))
    cands.append(("crown_k3_p1", stretched_crown_circlet(3, 1)))
    cands.append(("crown_k3_p2", stretched_crown_circlet(3, 2)))
    cands.append(("pet_base", stretched_petersen(1)))
    cands.append(("pet_sub6", stretched_petersen(2)))

    out_dir = os.path.join(HERE, 'out')
    os.makedirs(out_dir, exist_ok=True)
    tsv_path = os.path.join(out_dir, 'stretched_facets.tsv')

    best = 0.0
    rows = []
    for name, a in cands:
        t1 = time.time()
        try:
            ratio, opt_v, sep_v, n, is_nhi, supp, c = eval_instance(name, a)
        except Exception as ex:
            print(f"[ERR {name}] {ex}", flush=True)
            continue
        if ratio > best + 1e-6:
            best = ratio
            print(f"[{name}] n={n} NEW BEST ratio={ratio:.7f} nhi={is_nhi} supp={supp} ({time.time()-t1:.1f}s)", flush=True)
        if ratio > 4.0 / 3.0 + 1e-6:
            print(f"!!! ALERT STRETCHED FACET > 4/3: {name} ratio={ratio:.7f}", flush=True)
            import json
            json.dump({'name': name, 'n': n, 'cost': np.rint(c * 1000).astype(int).tolist(), 'ratio': ratio},
                      open(os.path.join(out_dir, f'ALERT_{name}.json'), 'w'))
        rows.append((name, n, opt_v, sep_v, ratio, int(is_nhi), supp))

    rows.sort(key=lambda r: -r[4])
    with open(tsv_path, 'w') as fo:
        fo.write("# name\tn\tOPT\tSEP\tratio\tnhi\tsupp\n")
        for r in rows:
            fo.write(f"{r[0]}\t{r[1]}\t{r[2]:.6f}\t{r[3]:.6f}\t{r[4]:.7f}\t{r[5]}\t{r[6]}\n")
    print(f"DONE stretched_facets: {len(rows)} instances in {time.time()-t0:.1f}s, best={best:.7f}", flush=True)


if __name__ == '__main__':
    main()
