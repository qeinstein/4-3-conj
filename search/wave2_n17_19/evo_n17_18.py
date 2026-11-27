#!/usr/bin/env python3
"""Workstream 2D-2: Anti-prism non-half-integral evolutionary search at n=17 and n=18.

Maintains a population of sparse weighted graphs, mutates weights/topology, evaluates
exact OPT(A) (libhk.so) and SEP(A) (HiGHS cutting planes), penalizes low-support / zero-frac-share
prism attractors, rewards NHI vertices, and runs Engine A polish on strong NHI hits.
Usage: evo_n17_18.py <n> <gens> <pop> <seed> [seed_json]
"""
import json
import math
import os
import random
import sys
import time
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'engine'))

import core  # noqa: E402


def graph_to_metric(n, edges, weights):
    A = np.full((n, n), np.inf)
    np.fill_diagonal(A, 0.0)
    for (u, v), w in zip(edges, weights):
        if w < A[u, v]:
            A[u, v] = A[v, u] = float(w)
    for k in range(n):
        A = np.minimum(A, A[:, k:k + 1] + A[k:k + 1, :])
    return A


def snap_frac(v, max_d=40):
    best = min(((Fraction(round(v * d), d), d) for d in range(1, max_d + 1)),
               key=lambda t: (abs(float(t[0]) - v), t[1]))
    return best[0] if abs(float(best[0]) - v) < 1e-6 else None


def eval_ind(n, edges, weights, nhi_bonus=0.0):
    A = graph_to_metric(n, edges, weights)
    if not np.isfinite(A).all():
        return -10.0, 0.0, {}
    try:
        sep_val, X = core.sep(A)
        opt_val, _ = core.tsp_int(np.rint(A).astype(np.int64))
    except Exception:
        return -10.0, 0.0, {}
    ratio = opt_val / sep_val

    iu = np.triu_indices(n, 1)
    E_x, x_vals = [], []
    frac_cost = 0.0
    is_nhi = False
    for u, v in zip(*iu):
        val = float(X[u, v])
        if val > 1e-7:
            E_x.append((int(u), int(v)))
            x_vals.append(val)
            if val < 1.0 - 1e-5:
                frac_cost += val * A[u, v]
            if abs(2.0 * val - round(2.0 * val)) > 1e-4:
                is_nhi = True
    n_supp = len(E_x)
    frac_share = frac_cost / sep_val if sep_val > 0 else 0.0

    fit = ratio
    if n_supp < n + 6 or frac_share < 0.25:
        fit -= 0.25
    if is_nhi:
        fit += nhi_bonus
    info = {
        'ratio': ratio,
        'n_supp': n_supp,
        'frac_share': frac_share,
        'is_nhi': is_nhi,
        'E_x': E_x,
        'x_vals': x_vals,
        'sep': sep_val,
        'opt': opt_val,
        'A': A,
    }
    return fit, ratio, info


def random_ind(n, rng):
    # Start with a connected 3-regular / 4-regular base + random chords (~25..36 edges)
    edges = set()
    # random Hamilton cycle first so always connected
    perm = list(range(n))
    rng.shuffle(perm)
    for i in range(n):
        u, v = perm[i], perm[(i + 1) % n]
        edges.add((min(u, v), max(u, v)))
    target_m = rng.randint(n + 8, min(38, 2 * n + 4))
    tries = 0
    while len(edges) < target_m and tries < 200:
        tries += 1
        u = rng.randrange(n)
        v = rng.randrange(n)
        if u != v:
            edges.add((min(u, v), max(u, v)))
    edges = sorted(edges)
    weights = [rng.randint(1, 12) for _ in edges]
    return edges, weights


def mutate_ind(n, edges, weights, rng):
    edges = list(edges)
    weights = list(weights)
    op = rng.random()
    # Perturb weights
    k_w = rng.randint(1, 3)
    for _ in range(k_w):
        if edges:
            idx = rng.randrange(len(edges))
            weights[idx] = max(1, min(15, weights[idx] + rng.choice([-3, -2, -1, 1, 2, 3])))
    if op < 0.35 and len(edges) < 40:
        # add edge
        for _ in range(10):
            u, v = rng.randrange(n), rng.randrange(n)
            if u != v and (min(u, v), max(u, v)) not in edges:
                edges.append((min(u, v), max(u, v)))
                weights.append(rng.randint(1, 12))
                break
    elif op < 0.65 and len(edges) > n + 6:
        # remove edge
        idx = rng.randrange(len(edges))
        edges.pop(idx)
        weights.pop(idx)
    elif op < 0.85 and len(edges) >= 2:
        # rewire one edge
        idx = rng.randrange(len(edges))
        for _ in range(10):
            u, v = rng.randrange(n), rng.randrange(n)
            e = (min(u, v), max(u, v))
            if u != v and e not in edges:
                edges[idx] = e
                weights[idx] = rng.randint(1, 12)
                break
    return edges, weights


def main():
    n = int(sys.argv[1])
    gens = int(sys.argv[2])
    pop_sz = int(sys.argv[3])
    seed = int(sys.argv[4])
    seed_json = sys.argv[5] if len(sys.argv) > 5 else None

    rng = random.Random(seed)
    t0 = time.time()
    out_dir = os.path.join(HERE, 'out')
    os.makedirs(out_dir, exist_ok=True)
    tsv_path = os.path.join(out_dir, f'evo_n{n}.tsv')

    pop = []
    if seed_json and os.path.exists(seed_json):
        data = json.load(open(seed_json))
        for item in data:
            if item['n'] == n:
                E = [tuple(e) for e in item['E']]
                l = item['l']
                mx = max(l) if l else 1.0
                w = [max(1, int(round(10.0 * v / mx))) for v in l]
                pop.append((E, w))
    while len(pop) < pop_sz:
        pop.append(random_ind(n, rng))

    best_clean_ratio = 0.0
    best_any_ratio = 0.0
    best_polish = 0.0
    polished_keys = set()
    log_rows = []

    for gen in range(gens):
        # Stop cleanly if > 8 min on this run
        if time.time() - t0 > 480:
            print(f"[n={n}] Time cap 480s reached at gen {gen}", flush=True)
            break
        bonus = 0.02 if gen < int(0.7 * gens) else 0.0
        scored = []
        for edges, weights in pop:
            fit, ratio, info = eval_ind(n, edges, weights, nhi_bonus=bonus)
            scored.append((fit, ratio, edges, weights, info))
            if info:
                clean = (info['n_supp'] >= n + 6 and info['frac_share'] >= 0.25)
                if ratio > best_any_ratio + 1e-7:
                    best_any_ratio = ratio
                if clean and ratio > best_clean_ratio + 1e-7:
                    best_clean_ratio = ratio
                    print(f"[n={n} g={gen}] NEW BEST clean ratio={ratio:.6f} supp={info['n_supp']} "
                          f"fs={info['frac_share']:.3f} nhi={info['is_nhi']} ({time.time()-t0:.1f}s)", flush=True)
                    json.dump({'n': n, 'cost': info['A'].astype(int).tolist(), 'ratio': ratio,
                               'n_supp': info['n_supp'], 'frac_share': info['frac_share'],
                               'is_nhi': info['is_nhi']},
                              open(os.path.join(out_dir, f'best_clean_n{n}.json'), 'w'))
                if ratio > 4.0 / 3.0 + 1e-6:
                    print(f"!!! ABOVE 4/3 IN EVO n={n}: ratio={ratio:.7f}", flush=True)
                    json.dump({'n': n, 'cost': info['A'].astype(int).tolist(), 'ratio': ratio},
                              open(os.path.join(out_dir, f'ABOVE_evo_n{n}_g{gen}.json'), 'w'))
                # Engine A polish on strong NHI non-prism hits
                if clean and info['is_nhi'] and ratio >= 1.21:
                    key = (tuple(info['E_x']), tuple(round(v, 4) for v in info['x_vals']))
                    if key not in polished_keys and len(polished_keys) < 25:
                        polished_keys.add(key)
                        pg, pl, _ = core.gap_of_point(n, info['E_x'], info['x_vals'], max_iter=160, tol=1e-5)
                        pfs = sum(info['x_vals'][i] * pl[i] for i in range(len(pl)) if info['x_vals'][i] < 1 - 1e-5)
                        if pg > best_polish + 1e-6:
                            best_polish = pg
                            print(f"  [n={n} POLISH #{len(polished_keys)}] vertex_gap={pg:.6f} fs={pfs:.3f} (was {ratio:.6f})", flush=True)
                        if pg > 4.0 / 3.0 + 1e-6:
                            print(f"!!! ABOVE 4/3 POLISH n={n}: pg={pg:.7f}", flush=True)
                            json.dump({'n': n, 'E': info['E_x'], 'x': info['x_vals'], 'l': list(map(float, pl)), 'gap': pg},
                                      open(os.path.join(out_dir, f'ABOVE_polish_n{n}_{len(polished_keys)}.json'), 'w'))

        scored.sort(key=lambda r: -r[0])
        gmax_clean = max((r[1] for r in scored if r[4] and r[4]['n_supp'] >= n + 6 and r[4]['frac_share'] >= 0.25), default=0.0)
        nhi_cnt = sum(1 for r in scored if r[4] and r[4]['is_nhi'])
        log_rows.append((gen, scored[0][1], best_clean_ratio, best_any_ratio, best_polish, nhi_cnt, time.time() - t0))
        if gen % 5 == 0 or gen == gens - 1:
            print(f"[n={n} g={gen}/{gens}] best_clean={best_clean_ratio:.6f} best_polish={best_polish:.6f} "
                  f"gen_clean={gmax_clean:.6f} nhi={nhi_cnt}/{pop_sz} ({time.time()-t0:.1f}s)", flush=True)

        # Next generation: keep top 6 elites + mutate from top 14 + 4 fresh random
        elites = [(r[2], r[3]) for r in scored[:6]]
        parents = [(r[2], r[3]) for r in scored[:14]]
        new_pop = list(elites)
        while len(new_pop) < pop_sz - 4:
            pe, pw = rng.choice(parents)
            new_pop.append(mutate_ind(n, pe, pw, rng))
        while len(new_pop) < pop_sz:
            new_pop.append(random_ind(n, rng))
        pop = new_pop

    with open(tsv_path, 'w') as fo:
        fo.write("# gen\ttop_ratio\tbest_clean\tbest_any\tbest_polish\tnhi_cnt\telapsed_s\n")
        for r in log_rows:
            fo.write(f"{r[0]}\t{r[1]:.6f}\t{r[2]:.6f}\t{r[3]:.6f}\t{r[4]:.6f}\t{r[5]}\t{r[6]:.1f}\n")
    print(f"DONE evo_n{n}: best_clean={best_clean_ratio:.6f} best_any={best_any_ratio:.6f} "
          f"best_polish={best_polish:.6f} ({time.time()-t0:.1f}s)", flush=True)


if __name__ == '__main__':
    main()
