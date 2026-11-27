#!/usr/bin/env python3
"""Workstream 3A-3: 1-skeleton walk on PathSEP(n) (n=14, 15, 16) maximizing exact non-rigid
s-t path gap P_nonrigid = max_l P_HK(l)/L, seeded from perturbed 2-path prisms and Wave 2
narrow-cut NHI vertices.
Usage: path_walk.py <n> <steps> <seed> <out_tsv>
"""
import json
import os
import random
import sys
import time

import networkx as nx
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(ROOT, 'engine'))
sys.path.insert(0, os.path.join(ROOT, 'search', 'gadgethunt'))
sys.path.insert(0, os.path.join(ROOT, 'search', 'wave2_path'))

import core  # noqa: E402
import glaw  # noqa: E402
import util  # noqa: E402
from jump_chains import analyze_narrow_and_jumps, nonrigid_p_gap  # noqa: E402
from spliced_path import make_2path_prism, nonrigid_t2_at_l  # noqa: E402


def whash_path(n, E, x, s, t):
    G = nx.Graph()
    for v in range(n):
        G.add_node(v, lab='st' if v in (s, t) else 'o')
    for (u, v), w in zip(E, x):
        G.add_edge(u, v, lab=f"{w:.6f}")
    return nx.weisfeiler_lehman_graph_hash(G, node_attr='lab', edge_attr='lab', iterations=4)


def path_sep_vertex(C, s, t):
    C2 = np.array(C, float, copy=True)
    C2[s, t] = C2[t, s] = -10000.0
    np.fill_diagonal(C2, 0.0)
    E_full, x_full = util.sep_vertex(C2, max_iter=350)
    st = (min(s, t), max(s, t))
    if st not in E_full:
        return None
    k = E_full.index(st)
    if abs(x_full[k] - 1.0) > 1e-6:
        return None
    if not util.is_primitive(len(C), E_full, x_full):
        return None
    E = [e for i, e in enumerate(E_full) if i != k]
    x = [v for i, v in enumerate(x_full) if i != k]
    return E, x


def build_seeds(n, rng):
    seeds = []
    # Seed 1: perturbed 2-path prism (if n even >= 10)
    if n % 2 == 0:
        k = (n - 4) // 2
        _, E0, xf0, _, _ = make_2path_prism(k)
        seeds.append((E0, [float(w) for w in xf0]))
    # Seed 2: Wave 2 path_cem top NHI vertices if matching n
    for fname in (f'path_cem_nhi_n{n}.tsv_top.json', f'path_cem_n{n}.tsv_top.json'):
        p = os.path.join(ROOT, 'search', 'wave2_path', 'out', fname)
        if os.path.exists(p):
            for item in json.load(open(p))[:6]:
                seeds.append(([tuple(e) for e in item['E']], list(map(float, item['x']))))
    # Seed 3: random asymmetric layered cost SEP vertices forcing narrow cuts + NHI
    s, t = 0, n - 1
    for tries in range(30):
        C = np.zeros((n, n))
        perm = [0] + rng.sample(range(1, n - 1), n - 2) + [n - 1]
        pos = {v: i for i, v in enumerate(perm)}
        for i in range(n):
            for j in range(i + 1, n):
                C[i, j] = C[j, i] = (abs(pos[i] - pos[j]) ** 1.3) * 0.4 + rng.uniform(0.05, 3.0)
        res = path_sep_vertex(C, s, t)
        if res is not None:
            seeds.append(res)
            if len(seeds) >= 16:
                break
    return seeds


def main():
    n = int(sys.argv[1])
    steps = int(sys.argv[2])
    seed = int(sys.argv[3])
    out_tsv = sys.argv[4]

    t0 = time.time()
    rng = random.Random(seed)
    nprng = np.random.default_rng(seed)
    s, t = 0, n - 1
    os.makedirs(os.path.dirname(os.path.abspath(out_tsv)), exist_ok=True)

    seeds = build_seeds(n, rng)
    cache = {}
    records = []

    best_any = 0.0
    best_nhi = 0.0

    # Evaluate initial seeds
    active = []
    for E, x in seeds:
        h = whash_path(n, E, x, s, t)
        if h in cache:
            continue
        pnr, pnr_ub, l_best = nonrigid_p_gap(n, E, x, s, t, max_iter=150, tol=1e-4)
        n_nar, n_jmp, max_cr, _ = analyze_narrow_and_jumps(n, E, x, s, t)
        is_nhi = any(abs(2 * v - round(2 * v)) > 1e-4 for v in x)
        cache[h] = (pnr, l_best, is_nhi, n_nar, n_jmp, E, x)
        records.append((pnr, is_nhi, n_nar, n_jmp, len(E), l_best, E, x))
        active.append(cache[h])
        if pnr > best_any:
            best_any = pnr
        if is_nhi and pnr > best_nhi:
            best_nhi = pnr
    print(f"[path_walk n={n}] {len(active)} initial seeds: best_any={best_any:.6f}, best_nhi={best_nhi:.6f}", flush=True)

    # Sort active pool; pick current vertex
    active.sort(key=lambda r: -(r[0] + (0.03 if r[2] else 0.0)))
    cur = active[0]

    for st_i in range(steps):
        if time.time() - t0 > 300:
            print(f"[path_walk n={n}] 300s time cap at step {st_i}", flush=True)
            break
        pnr_cur, l_cur, nhi_cur, nar_cur, jmp_cur, E_cur, x_cur = cur
        # Add small positive baseline on 0-length edges so walk explores adjacent facets cleanly
        l_safe = np.maximum(np.asarray(l_cur, float), 0.05 / max(1, len(E_cur)))
        d_cur, _ = core.closure(n, E_cur, l_safe)
        base = np.maximum(d_cur, 1e-3)
        np.fill_diagonal(base, 0.0)
        eset = {tuple(sorted(e)) for e in E_cur}
        non_supp = [(i, j) for i in range(n) for j in range(i + 1, n)
                    if (i, j) not in eset and (i, j) != (s, t)]

        bonus = 0.03 if st_i < int(0.6 * steps) else 0.0
        neighs = []
        for ni in range(8):
            C = base.copy()
            if ni < 4 and non_supp:
                # Pivot: lower 1..3 non-support edge costs slightly, raise 1..2 support edges
                for u, v in rng.sample(non_supp, min(len(non_supp), rng.randint(1, 3))):
                    fac = rng.uniform(0.65, 0.92)
                    C[u, v] = C[v, u] = C[u, v] * fac
                for u, v in rng.sample(E_cur, min(len(E_cur), rng.randint(1, 2))):
                    fac = rng.uniform(1.05, 1.35)
                    C[u, v] = C[v, u] = max(C[u, v], 1e-2) * fac
            else:
                noise = 1.0 + nprng.normal(0.0, 0.12, size=(n, n))
                noise = 0.5 * (noise + noise.T)
                C = np.maximum(C * np.maximum(noise, 0.2), 1e-4)
                np.fill_diagonal(C, 0.0)

            res = path_sep_vertex(C, s, t)
            if res is None:
                continue
            En, xn = res
            h = whash_path(n, En, xn, s, t)
            if h in cache:
                neighs.append(cache[h])
                continue
            pnr, _, l_b = nonrigid_p_gap(n, En, xn, s, t, max_iter=140, tol=1e-4)
            n_nar, n_jmp, max_cr, _ = analyze_narrow_and_jumps(n, En, xn, s, t)
            is_nhi = any(abs(2 * v - round(2 * v)) > 1e-4 for v in xn)
            ent = (pnr, l_b, is_nhi, n_nar, n_jmp, En, xn)
            cache[h] = ent
            records.append((pnr, is_nhi, n_nar, n_jmp, len(En), l_b, En, xn))
            neighs.append(ent)

            if pnr > best_any + 1e-6:
                best_any = pnr
                print(f"[n={n} st={st_i}] NEW BEST ANY Pnr={pnr:.6f} nhi={is_nhi} nar={n_nar} jmp={n_jmp}", flush=True)
            if is_nhi and pnr > best_nhi + 1e-6:
                best_nhi = pnr
                print(f"[n={n} st={st_i}] NEW BEST NHI Pnr={pnr:.6f} nar={n_nar} jmp={n_jmp} ({time.time()-t0:.1f}s)", flush=True)
            if pnr > 1.5 + 1e-6:
                print(f"!!! ALERT PATH_WALK n={n}: Pnr={pnr:.7f}", flush=True)
                json.dump({'n': n, 's': s, 't': t, 'E': En, 'x': xn, 'l': list(map(float, l_b)), 'Pnr': pnr},
                          open(out_tsv + f"_ALERT_{len(cache)}.json", 'w'))

        if neighs:
            def score_ent(e):
                return e[0] + (bonus if e[2] else 0.0) + (0.01 * min(e[3], 4) if bonus > 0 else 0.0)
            neighs.sort(key=lambda e: -score_ent(e))
            cand = neighs[0]
            # Simulated annealing / restart occasionally to keep exploring
            if score_ent(cand) >= score_ent(cur) - 0.015:
                cur = cand
            elif rng.random() < 0.25:
                cur = rng.choice(neighs[:3])
        if st_i % 10 == 9:
            # Restart from best NHI every 10 steps if cur drifted
            nhi_pool = [v for v in cache.values() if v[2]]
            if nhi_pool and rng.random() < 0.4:
                cur = max(nhi_pool, key=lambda e: e[0] + 0.01 * min(e[3], 4))
            print(f"[n={n} st={st_i+1}/{steps}] uniq={len(cache)} best_any={best_any:.6f} best_nhi={best_nhi:.6f} ({time.time()-t0:.1f}s)", flush=True)

    # Polish top 8 unique NHI vertices to tol=1e-7 + check T2 / 2P+T2
    nhi_recs = sorted([r for r in records if r[1]], key=lambda r: -r[0])
    polished = []
    for r in nhi_recs[:8]:
        pnr, is_nhi, n_nar, n_jmp, m, l_b, E, x = r
        pp, pp_ub, lp = nonrigid_p_gap(n, E, x, s, t, max_iter=250, tol=1e-7)
        t2_nr = nonrigid_t2_at_l(n, E, lp, s, t)
        comb_nr = 2.0 * pp + t2_nr
        c_rank = m - n + 1
        l2_rig = -1.0
        if c_rank <= 14:
            rig = {i for i, v in enumerate(x) if v > 1 - 1e-7}
            l2_rig = glaw.Gadget(n, E, x, rig, s, t).maximize(a=(2, 0, 1), max_iter=200)[0]
        if pp > 1.5 + 1e-6 or comb_nr > 4.0 + 1e-6 or l2_rig > 4.0 + 1e-6:
            print(f"!!! POLISH ALERT n={n}: Pnr={pp:.7f} 2P+T2={comb_nr:.7f} law2_rig={l2_rig:.7f}", flush=True)
        polished.append((pp, pp_ub, t2_nr, comb_nr, l2_rig, n_nar, n_jmp, m, c_rank, E, x, lp))

    all_sorted = sorted(records, key=lambda r: (-r[1], -r[0]))
    with open(out_tsv, 'w') as fo:
        fo.write("# rank\tPnr\tis_nhi\tn_nar\tn_jmp\tm\n")
        for idx, r in enumerate(all_sorted[:150]):
            fo.write(f"{idx}\t{r[0]:.6f}\t{int(r[1])}\t{r[2]}\t{r[3]}\t{r[4]}\n")
    json.dump(
        [{'n': n, 'Pnr': p[0], 'Pnr_ub': p[1], 'T2_at_l': p[2], '2P+T2_nr': p[3], 'law2_rig': p[4],
          'n_nar': p[5], 'n_jmp': p[6], 'E': p[9], 'x': p[10]} for p in polished],
        open(out_tsv + '_top.json', 'w')
    )
    print(f"DONE path_walk n={n}: uniq={len(cache)} best_any={best_any:.6f} best_nhi={best_nhi:.6f} "
          f"top_polish={(polished[0][0] if polished else 0):.6f} ({time.time()-t0:.1f}s)", flush=True)


if __name__ == '__main__':
    main()
