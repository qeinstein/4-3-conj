#!/usr/bin/env python3
"""Workstream 3D: 1-skeleton vertex walk on SEP(17) and SEP(18) scored directly by Engine A (core.gap_of_point),
hard-filtering out |supp| < n+6 and 3-arm prism cuts, seeded from lifted high-rigid-gap NHI vertices12.
Usage: vertex_walk.py <n> <steps> <seed> <out_tsv>
"""
import json
import math
import os
import random
import sys
import time

import networkx as nx
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'engine'))
sys.path.insert(0, os.path.join(ROOT, 'search'))
sys.path.insert(0, os.path.join(ROOT, 'search', 'gadgethunt'))
sys.path.insert(0, os.path.join(ROOT, 'search', 'wave2_n17_19'))

import core  # noqa: E402
import rigid  # noqa: E402
import util  # noqa: E402
from run_bonndata import parse_boyd, iter_vertices  # noqa: E402
from lift_v12 import blowup_deg3, blowup_deg4_cycle, has_3arm_cut, split_deg4_2, verify_sep  # noqa: E402


def wl_hash(n, E, x):
    G = nx.Graph()
    for v in range(n):
        G.add_node(v)
    for (u, v), w in zip(E, x):
        G.add_edge(u, v, w=f"{float(w):.5f}")
    return nx.weisfeiler_lehman_graph_hash(G, edge_attr='w', iterations=4)


def load_high_rlim_v12(top_k=18):
    """Find vertices12 indices with highest rigid-limit gaps >= 1.20 from results/rlim_v12*.tsv."""
    scores = {}
    for fname in ('rlim_v12_0.tsv', 'rlim_v12_1.tsv', 'rlim_v12_e7_0.tsv', 'rlim_v12_e7_1.tsv', 'rlim_v12_e7_2.tsv'):
        p = os.path.join(ROOT, 'results', fname)
        if not os.path.exists(p):
            continue
        with open(p) as f:
            for line in f:
                if line.startswith('#') or not line.strip():
                    continue
                parts = line.split()
                if len(parts) < 4:
                    continue
                idx = int(parts[0])
                gap = float(parts[3])
                if gap > scores.get(idx, 0.0):
                    scores[idx] = gap
    target_idxs = {idx for idx, g in sorted(scores.items(), key=lambda t: -t[1])[:250]}
    p12 = os.path.join(ROOT, 'data', 'bonndata', 'vertices', 'vertices12.txt')
    picked = []
    for idx, line in iter_vertices(p12):
        if idx not in target_idxs:
            continue
        n, E, xf = parse_boyd(line, n=12)
        lcm = 1
        for v in xf:
            lcm = math.lcm(lcm, v.denominator)
        if lcm <= 2 or has_3arm_cut(n, E, xf):
            continue
        picked.append((scores[idx], idx, n, E, xf, lcm))
        if len(picked) >= top_k:
            break
    picked.sort(key=lambda t: -t[0])
    return picked


def lift_to_target(seeds, target_n, rng, max_lifted=12):
    lifted = []
    seen = set()
    for rlim_g, sidx, n0, E0, xf0, lcm in seeds:
        for trial in range(12):
            n, E, xf = n0, list(E0), list(xf0)
            steps = 0
            while n < target_n and steps < 10:
                steps += 1
                deg = [0] * n
                for u, v in E:
                    deg[u] += 1; deg[v] += 1
                rem = target_n - n
                cands = []
                if rem >= 3:
                    for v in range(n):
                        if deg[v] == 4:
                            res = blowup_deg4_cycle(n, E, xf, v)
                            if res is not None:
                                cands.append(res); break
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
            if n != target_n or len(E) < target_n + 6 or has_3arm_cut(n, E, xf):
                continue
            ok, _ = verify_sep(n, E, xf)
            if not ok:
                continue
            h = wl_hash(n, E, xf)
            if h not in seen:
                seen.add(h)
                lifted.append((f"v12#{sidx}(r={rlim_g:.3f})", E, [float(w) for w in xf]))
                break
        if len(lifted) >= max_lifted:
            break
    return lifted


def main():
    target_n = int(sys.argv[1])
    steps = int(sys.argv[2])
    seed = int(sys.argv[3])
    out_tsv = sys.argv[4]

    t0 = time.time()
    rng = random.Random(seed)
    nprng = np.random.default_rng(seed)
    os.makedirs(os.path.dirname(os.path.abspath(out_tsv)), exist_ok=True)

    raw_seeds = load_high_rlim_v12(top_k=25)
    lifted = lift_to_target(raw_seeds, target_n, rng, max_lifted=10)
    # Also include saved Wave 2 top_lifted_d4 seeds if matching n
    d4_p = os.path.join(ROOT, 'search', 'wave2_n17_19', 'out', 'top_lifted_d4.json')
    if os.path.exists(d4_p):
        for item in json.load(open(d4_p)):
            if item['n'] == target_n and len(item['E']) >= target_n + 6:
                E = [tuple(e) for e in item['E']]
                xf = [float(Fraction_s) for Fraction_s in [__import__('fractions').Fraction(s) for s in item['x']]]
                lifted.append((f"w2_{item['src']}", E, xf))

    cache = {}
    records = []
    best_gap = 0.0
    best_nhi_gap = 0.0
    active = []
    mi_fast = 120 if target_n == 17 else 90

    for label, E, x in lifted:
        h = wl_hash(target_n, E, x)
        if h in cache:
            continue
        g, l_best, _ = core.gap_of_point(target_n, E, x, max_iter=mi_fast, tol=1e-4)
        fs = sum(x[i] * l_best[i] for i in range(len(E)) if x[i] < 1 - 1e-5)
        is_nhi = any(abs(2 * v - round(2 * v)) > 1e-4 for v in x)
        ent = (g, l_best, is_nhi, fs, len(E), E, x)
        cache[h] = ent
        records.append((g, is_nhi, fs, len(E), label, l_best, E, x))
        active.append(ent)
        if g > best_gap:
            best_gap = g
        if is_nhi and g > best_nhi_gap:
            best_nhi_gap = g

    print(f"[vertex_walk n={target_n}] {len(active)} seeds evaluated: best_gap={best_gap:.6f} ({time.time()-t0:.1f}s)", flush=True)
    active.sort(key=lambda e: -e[0])
    cur = active[0]

    for st_i in range(steps):
        if time.time() - t0 > 330:
            print(f"[vertex_walk n={target_n}] 330s time cap at step {st_i}", flush=True)
            break
        g_c, l_c, nhi_c, fs_c, m_c, E_c, x_c = cur
        d_c, _ = core.closure(target_n, E_c, l_c)
        base = np.maximum(d_c, 1e-3)
        np.fill_diagonal(base, 0.0)
        eset = {tuple(sorted(e)) for e in E_c}
        non_supp = [(i, j) for i in range(target_n) for j in range(i + 1, target_n) if (i, j) not in eset]

        bonus = 0.02 if st_i < int(0.6 * steps) else 0.0
        neighs = []
        for ni in range(7):
            C = base.copy()
            if ni < 4 and non_supp:
                for u, v in rng.sample(non_supp, min(len(non_supp), rng.randint(1, 3))):
                    C[u, v] = C[v, u] = C[u, v] * rng.uniform(0.70, 0.93)
                for u, v in rng.sample(E_c, min(len(E_c), rng.randint(1, 2))):
                    C[u, v] = C[v, u] = C[u, v] * rng.uniform(1.06, 1.30)
            else:
                noise = 1.0 + nprng.normal(0.0, 0.10, size=(target_n, target_n))
                noise = 0.5 * (noise + noise.T)
                C = np.maximum(C * np.maximum(noise, 0.25), 1e-4)
                np.fill_diagonal(C, 0.0)
            try:
                En, xn = util.sep_vertex(C, max_iter=300)
            except Exception:
                continue
            if len(En) < target_n + 6 or has_3arm_cut(target_n, En, xn):
                continue
            h = wl_hash(target_n, En, xn)
            if h in cache:
                neighs.append(cache[h])
                continue
            gn, ln, _ = core.gap_of_point(target_n, En, xn, max_iter=mi_fast, tol=1e-4)
            fsn = sum(xn[i] * ln[i] for i in range(len(En)) if xn[i] < 1 - 1e-5)
            is_nhi = any(abs(2 * v - round(2 * v)) > 1e-4 for v in xn)
            ent = (gn, ln, is_nhi, fsn, len(En), En, xn)
            cache[h] = ent
            records.append((gn, is_nhi, fsn, len(En), f"st{st_i}", ln, En, xn))
            neighs.append(ent)

            if gn > best_gap + 1e-6:
                best_gap = gn
                print(f"[n={target_n} st={st_i}] NEW BEST gap={gn:.6f} supp={len(En)} nhi={is_nhi} fs={fsn:.3f} ({time.time()-t0:.1f}s)", flush=True)
            if is_nhi and gn > best_nhi_gap + 1e-6:
                best_nhi_gap = gn
            if gn > 4.0 / 3.0 + 1e-6:
                print(f"!!! ALERT VERTEX_WALK n={target_n}: gap={gn:.7f}", flush=True)
                json.dump({'n': target_n, 'E': En, 'x': xn, 'l': list(map(float, ln)), 'gap': gn},
                          open(out_tsv + f'_ALERT_{len(cache)}.json', 'w'))

        if neighs:
            neighs.sort(key=lambda e: -(e[0] + (bonus if e[2] else 0.0)))
            cand = neighs[0]
            if (cand[0] + (bonus if cand[2] else 0.0)) >= (cur[0] + (bonus if cur[2] else 0.0)) - 0.015:
                cur = cand
            elif rng.random() < 0.25:
                cur = rng.choice(neighs[:3])
        if st_i % 8 == 7:
            print(f"[n={target_n} st={st_i+1}/{steps}] uniq={len(cache)} best={best_gap:.6f} ({time.time()-t0:.1f}s)", flush=True)

    # Polish top 6 NHI vertices to tol=1e-7 + rigid.Template.gap(min_frac_share=0.3) if rigid edges exist
    nhi_top = sorted([r for r in records if r[1]], key=lambda r: -r[0])[:6]
    polished = []
    for r in nhi_top:
        gn, is_nhi, fsn, mn, lbl, ln, En, xn = r
        gp, lp, _ = core.gap_of_point(target_n, En, xn, max_iter=260, tol=1e-7, init_l=ln)
        fsp = sum(xn[i] * lp[i] for i in range(len(En)) if xn[i] < 1 - 1e-5)
        rig = {i for i, v in enumerate(xn) if v > 1 - 1e-7}
        rlim30 = -1.0
        if rig and gp > 1.15:
            rlim30, _, _ = rigid.Template(target_n, En, xn, rig).gap(max_iter=200, min_frac_share=0.3)
        if gp > 4.0 / 3.0 + 1e-6 or rlim30 > 4.0 / 3.0 + 1e-6:
            print(f"!!! POLISH ALERT n={target_n}: gp={gp:.7f} rlim30={rlim30:.7f}", flush=True)
        polished.append({'n': target_n, 'src': lbl, 'gap': gp, 'fs': fsp, 'rlim30': rlim30, 'm': mn, 'E': En, 'x': xn})

    all_sorted = sorted(records, key=lambda r: -r[0])
    with open(out_tsv, 'w') as fo:
        fo.write("# rank\tsrc\tgap\tis_nhi\tfrac_share\tm\n")
        for idx, r in enumerate(all_sorted[:150]):
            fo.write(f"{idx}\t{r[4]}\t{r[0]:.6f}\t{int(r[1])}\t{r[2]:.4f}\t{r[3]}\n")
    json.dump(polished, open(out_tsv + '_top.json', 'w'))
    print(f"DONE vertex_walk n={target_n}: uniq={len(cache)} best={best_gap:.6f} "
          f"top_polish={(polished[0]['gap'] if polished else 0):.6f} ({time.time()-t0:.1f}s)", flush=True)


if __name__ == '__main__':
    main()
