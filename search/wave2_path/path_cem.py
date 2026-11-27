#!/usr/bin/env python3
"""Workstream 2B-3: Narrow-cut-shaped CEM search over non-half-integral s-t path-LP vertices
at n=14 and n=16, rewarding narrow cuts 1 < x(delta(U)) < 2 and jumping edges.
Usage: path_cem.py <n> <iters> <batch> <seed> <out_tsv>
"""
import json
import os
import sys
import time

import networkx as nx
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(ROOT, 'engine'))
sys.path.insert(0, os.path.join(ROOT, 'search', 'gadgethunt'))

import glaw  # noqa: E402
import util  # noqa: E402
from jump_chains import analyze_narrow_and_jumps, nonrigid_p_gap  # noqa: E402


def whash_gadget(n, E, x, s, t):
    G = nx.Graph()
    for v in range(n):
        G.add_node(v, lab='st' if v in (s, t) else 'o')
    for (u, v), w in zip(E, x):
        G.add_edge(u, v, lab=f"{w:.6f}")
    return nx.weisfeiler_lehman_graph_hash(G, node_attr='lab', edge_attr='lab', iterations=4)


def main():
    n = int(sys.argv[1])
    iters = int(sys.argv[2])
    batch = int(sys.argv[3])
    seed = int(sys.argv[4])
    out_tsv = sys.argv[5]

    os.makedirs(os.path.dirname(os.path.abspath(out_tsv)), exist_ok=True)
    rng = np.random.default_rng(seed)
    s, t = 0, n - 1
    iu = np.triu_indices(n, 1)
    m_full = len(iu[0])
    # Mask out the fixed (s, t) pair
    pairs = list(zip(iu[0].tolist(), iu[1].tolist()))
    st_pos = pairs.index((s, t))
    var_idx = [i for i in range(m_full) if i != st_pos]
    mv = len(var_idx)

    # Prior mean encourages layered distances s=0 .. t=n-1 to induce narrow cuts
    prior = np.array([abs(pairs[k][0] - pairs[k][1]) * 0.25 for k in var_idx], dtype=float)
    mu = prior.copy()
    sd = np.full(mv, 1.5)

    cache = {}
    best = {'law2p': 0.0, 'law2': 0.0, 'Pmax': 0.0, 'nar_nhi': 0}
    nhi_records = []
    t0 = time.time()

    for it in range(iters):
        if time.time() - t0 > 330:
            print(f"[path_cem n={n}] Time cap 330s reached at it {it}", flush=True)
            break
        bonus_wt = max(0.0, 1.0 - it / max(1, int(0.75 * iters)))
        # Mix 70% CEM samples with 30% fresh multi-scale layered random samples so NHI never dies out
        n_cem = int(0.7 * batch)
        W_cem = mu + sd * rng.standard_normal((n_cem, mv))
        W_fresh = np.array([
            prior * rng.uniform(0.3, 2.5) + rng.normal(0, rng.uniform(0.5, 2.0), size=mv)
            for _ in range(batch - n_cem)
        ])
        W = np.vstack([W_cem, W_fresh])
        fitnesses = []
        nhi_cnt = 0
        nar_cnt = 0

        for row in W:
            C = np.zeros((n, n))
            full_w = np.zeros(m_full)
            shifted = row - row.min() + 0.05
            full_w[var_idx] = shifted
            full_w[st_pos] = -1000.0
            C[iu] = full_w
            C = C + C.T
            np.fill_diagonal(C, 0.0)
            try:
                E_full, x_full = util.sep_vertex(C, max_iter=300)
            except Exception:
                fitnesses.append(-1.0)
                continue
            if (s, t) not in E_full:
                fitnesses.append(-1.0)
                continue
            st_k = E_full.index((s, t))
            if abs(x_full[st_k] - 1.0) > 1e-6:
                fitnesses.append(-1.0)
                continue
            if not util.is_primitive(n, E_full, x_full):
                fitnesses.append(0.1)
                continue

            E = [e for i, e in enumerate(E_full) if i != st_k]
            x = [v for i, v in enumerate(x_full) if i != st_k]
            c_rank = len(E) - n + 1
            if c_rank > 14:
                fitnesses.append(0.15)
                continue

            is_nhi = any(abs(2.0 * v - round(2.0 * v)) > 1e-4 for v in x)
            if not is_nhi:
                fitnesses.append(0.3)
                continue
            nhi_cnt += 1

            h = whash_gadget(n, E, x, s, t)
            if h not in cache:
                n_nar, n_jmp, max_cr, cvals = analyze_narrow_and_jumps(n, E, x, s, t)
                rig = {i for i, v in enumerate(x) if v > 1.0 - 1e-7}
                g = glaw.Gadget(n, E, x, rig, s, t)
                l2p = g.maximize(a=(2, 1, 0), max_iter=250)
                l2 = g.maximize(a=(2, 0, 1), max_iter=250)
                pmax = g.maximize(a=(1, 0, 0), max_iter=250)
                cache[h] = (l2p[0], l2p[1], l2[0], l2[1], pmax[0], n_nar, n_jmp, max_cr, E, x)

                if n_nar >= 2 and n_jmp >= 1:
                    if n_nar > best['nar_nhi']:
                        best['nar_nhi'] = n_nar
                for key, val in [('law2p', l2p[0]), ('law2', l2[0]), ('Pmax', pmax[0])]:
                    if val > best[key] + 1e-6:
                        best[key] = val
                        print(f"[n={n} it={it}] NEW BEST {key}={val:.6f} nar={n_nar} jmp={n_jmp} "
                              f"c={c_rank} ({time.time()-t0:.1f}s)", flush=True)
                if l2p[0] > 4.0 + 1e-6 or l2[0] > 4.0 + 1e-6 or pmax[0] > 1.5 + 1e-6:
                    pnr = nonrigid_p_gap(n, E, x, s, t)[0]
                    print(f"!!! ALERT PATH_CEM n={n}: l2p={l2p[0]:.6f} l2={l2[0]:.6f} P={pmax[0]:.6f} Pnr={pnr:.6f}",
                          flush=True)
                    json.dump({'n': n, 's': s, 't': t, 'E': E, 'x': x,
                               'l2p': l2p[0], 'l2': l2[0], 'Pmax': pmax[0], 'Pnr': pnr},
                              open(out_tsv + f"_ALERT_{len(cache)}.json", 'w'))
                nhi_records.append((max(l2p[0] / 4.0, l2[0] / 4.0, pmax[0] / 1.5),
                                    l2p[0], l2[0], pmax[0], n_nar, n_jmp, max_cr, len(E), c_rank, E, x))

            l2p_v, _, l2_v, _, p_v, n_nar, n_jmp, _, _, _ = cache[h]
            if n_nar >= 1:
                nar_cnt += 1
            base_score = max(p_v / 1.5, l2_v / 4.0, l2p_v / 4.0)
            fit = base_score + bonus_wt * (0.025 * min(n_nar, 5) + 0.015 * min(n_jmp, 4))
            fitnesses.append(fit)

        fit_arr = np.array(fitnesses)
        k_el = max(2, batch // 5)
        elites = W[np.argsort(-fit_arr)[:k_el]]
        mu = 0.7 * mu + 0.3 * elites.mean(0)
        sd = np.maximum(0.7 * sd + 0.3 * elites.std(0), 0.45)
        if it % 5 == 0 or it == iters - 1:
            print(f"[path_cem n={n} it={it}/{iters}] nhi={nhi_cnt}/{batch} nar={nar_cnt} uniq={len(cache)} "
                  f"best={best} ({time.time()-t0:.1f}s)", flush=True)

    nhi_records.sort(key=lambda r: -r[0])
    # Also compute non-rigid P_HK for top 10 unique narrow-cut NHI vertices
    pnr_map = {}
    nar_top = [r for r in nhi_records if r[4] >= 1][:10]
    for r in nar_top:
        pnr = nonrigid_p_gap(n, r[9], r[10], s, t, max_iter=200)[0]
        pnr_map[(r[7], r[8], r[1], r[3])] = pnr
        if pnr > 1.5 + 1e-6:
            print(f"!!! ALERT NON-RIGID PATH > 1.5: {pnr:.6f}", flush=True)

    with open(out_tsv, 'w') as fo:
        fo.write("# rank\trel\tlaw2p\tlaw2\tPmax\tn_narrow\tn_jump\tmax_cross\tm\tc\tP_nonrigid\n")
        for idx, r in enumerate(nhi_records[:250]):
            pnr = pnr_map.get((r[7], r[8], r[1], r[3]), -1.0)
            fo.write(f"{idx}\t{r[0]:.6f}\t{r[1]:.6f}\t{r[2]:.6f}\t{r[3]:.6f}\t"
                     f"{r[4]}\t{r[5]}\t{r[6]}\t{r[7]}\t{r[8]}\t{pnr:.6f}\n")
    json.dump(
        [{'E': r[9], 'x': r[10], 'law2p': r[1], 'law2': r[2], 'Pmax': r[3], 'n_narrow': r[4], 'n_jump': r[5]}
         for r in nhi_records[:20]],
        open(out_tsv + "_top.json", 'w')
    )
    print(f"DONE path_cem n={n}: uniq_nhi={len(nhi_records)} best={best} ({time.time()-t0:.1f}s)", flush=True)


if __name__ == '__main__':
    main()
