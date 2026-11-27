#!/usr/bin/env python3
"""Workstream 3C-2: k=6 (n0=24) and k=7 (n0=28) Boyd-Carr square points (non-Hamiltonian / toroidal / twisted
4-regular outer graphs) with theta in {1/2, 1/3, hetero}, prism-free, filtered via capped clean_cert when fast.
"""
import itertools
import json
import os
import random
import sys
import time

import networkx as nx
import numpy as np
from scipy.optimize import linprog

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'engine'))
sys.path.insert(0, os.path.join(ROOT, 'search', 'theta_hunt'))

import core  # noqa: E402
import rigid  # noqa: E402
import common  # noqa: E402


def pms_capped(n, E, cap=2000):
    adj = [[] for _ in range(n)]
    for i, (a, b) in enumerate(E):
        adj[a].append((b, i))
        adj[b].append((a, i))
    out = []
    used = [False] * n
    cur = []

    def rec():
        if len(out) > cap:
            return
        v = next((i for i in range(n) if not used[i]), None)
        if v is None:
            out.append(list(cur))
            return
        used[v] = True
        for u, ei in adj[v]:
            if not used[u]:
                used[u] = True
                cur.append(ei)
                rec()
                cur.pop()
                used[u] = False
                if len(out) > cap:
                    break
        used[v] = False

    rec()
    return None if len(out) > cap else out


def gen_clean_mass_capped(n, E, M, x, cap=2000):
    P = pms_capped(n, E, cap=cap)
    if P is None:
        return None  # skip clean_cert if > cap PMs
    M = set(M)
    m = len(E)
    clean = []
    for N in P:
        Ns = set(N)
        pairs = [E[i] for i in range(m) if i not in Ns or i in M]
        clean.append(len(rigid._components(n, pairs)) == 1)
    A = np.zeros((m, len(P)))
    for j, N in enumerate(P):
        A[N, j] = 1.0
    Aub = np.zeros((m, len(P)))
    bub = np.zeros(m)
    for i in range(m):
        if i in M:
            Aub[i] = A[i]
            bub[i] = 1.0 / 3.0
        else:
            Aub[i] = -A[i]
            bub[i] = -(1.0 - (4.0 / 3.0) * x[i])
    res = linprog(-np.array(clean, float), A_ub=Aub, b_ub=bub,
                  A_eq=np.ones((1, len(P))), b_eq=[1.0], bounds=(0, None), method='highs')
    return float(-res.fun) if res.status == 0 else -1.0


def random_4reg_outer(k, rng):
    """Build random 4-regular 4EC multigraph (with parallel edges allowed, no self-loops) on k supernodes."""
    for _ in range(200):
        stubs = []
        for i in range(k):
            stubs.extend([i] * 4)
        rng.shuffle(stubs)
        edges = [(stubs[2 * i], stubs[2 * i + 1]) for i in range(2 * k)]
        if any(u == v for u, v in edges):
            continue
        W = np.zeros((k, k))
        for u, v in edges:
            W[u, v] += 1.0
            W[v, u] += 1.0
        mc, _ = core.mincut_float(k, W)
        if mc >= 4.0 - 1e-9:
            return edges
    raise RuntimeError("failed to sample 4EC outer graph")


def square_from_outer(k, outer_edges, rng, theta_mode='half'):
    """Convert 4-regular outer multigraph on k nodes into a Boyd-Carr square point on 4k vertices."""
    n0 = 4 * k
    E = []
    M = set()
    # Add k disjoint 4-cycles (4*i + 0..3)
    cycles = []
    for i in range(k):
        b = 4 * i
        cyc_idx = []
        for j in range(4):
            u, v = b + j, b + (j + 1) % 4
            cyc_idx.append(len(E))
            E.append((min(u, v), max(u, v)))
        cycles.append(cyc_idx)
    # Assign corners to outer edges cleanly
    free_slots = [[4 * i + 0, 4 * i + 1, 4 * i + 2, 4 * i + 3] for i in range(k)]
    for s in free_slots:
        rng.shuffle(s)
    for u, v in outer_edges:
        cu = free_slots[u].pop()
        cv = free_slots[v].pop()
        M.add(len(E))
        E.append((min(cu, cv), max(cu, cv)))

    if theta_mode == 'half':
        ths = [0.5] * k
        sgs = [0] * k
    elif theta_mode == 'third':
        ths = [1.0 / 3.0] * k
        sgs = [rng.randint(0, 1) for _ in range(k)]
    else:
        ths = [1.0 / 3.0 if rng.random() < 0.5 else 0.5 for _ in range(k)]
        sgs = [rng.randint(0, 1) for _ in range(k)]
    x = common.assign_theta(n0, E, M, cycles, ths, sgs)
    return n0, E, M, x


def has_3arm_cut(n, E, M):
    Ms = sorted(M)
    for e1, e2, e3 in itertools.combinations(Ms, 3):
        cut = {e1, e2, e3}
        adj = [[] for _ in range(n)]
        for i, (u, v) in enumerate(E):
            if i not in cut:
                adj[u].append(v); adj[v].append(u)
        seen = [False] * n; seen[0] = True; q = [0]
        for v in q:
            for w in adj[v]:
                if not seen[w]:
                    seen[w] = True; q.append(w)
        if 3 <= len(q) <= n - 3:
            return True
    return False


def main():
    t0 = time.time()
    rng = random.Random(302)
    out_dir = os.path.join(HERE, 'out')
    os.makedirs(out_dir, exist_ok=True)
    tsv_path = os.path.join(out_dir, 'squares_k6_7.tsv')

    # Structured 4-reg outer graphs for k=6 and k=7
    def fixed_outers(k):
        outers = []
        # 1. Circulant C_k(1, 2)
        edges = []
        for i in range(k):
            edges.append((i, (i + 1) % k))
            edges.append((i, (i + 2) % k))
        outers.append((f"circ_{k}_12", edges))
        if k == 6:
            # Octahedron K_{2,2,2}
            oct_e = [(i, j) for i in range(6) for j in range(i + 1, 6) if (j - i) != 3]
            outers.append(("octahedron_6", oct_e))
            # Doubled cycle + twisted matching (K_{3,3} + matching)
            k33m = [(i, j) for i in range(3) for j in range(3, 6)] + [(0, 1), (2, 3), (4, 5)]
            outers.append(("k33m_6", k33m))
        if k == 7:
            edges13 = []
            for i in range(7):
                edges13.append((i, (i + 1) % 7))
                edges13.append((i, (i + 3) % 7))
            outers.append(("circ_7_13", edges13))
        for ri in range(40):
            outers.append((f"rand4ec_{k}_{ri}", random_4reg_outer(k, rng)))
        return outers

    cands = []
    seen_wl = set()
    for k, target_cnt in [(6, 45), (7, 15)]:
        outers = fixed_outers(k)
        cnt = 0
        checked_k = 0
        for oname, oedges in outers:
            for thm in ('half', 'third', 'hetero'):
                for twist in range(8):
                    n0, E, M, x = square_from_outer(k, oedges, rng, theta_mode=thm)
                    if not common.is_sep_feasible(n0, E, x):
                        continue
                    if has_3arm_cut(n0, E, M):
                        continue
                    G = nx.Graph()
                    for i, (u, v) in enumerate(E):
                        G.add_edge(u, v, w=f"{x[i]:.6f}")
                    h = nx.weisfeiler_lehman_graph_hash(G, edge_attr='w', iterations=4)
                    if h in seen_wl:
                        continue
                    seen_wl.add(h)
                    checked_k += 1
                    cm = None
                    if k == 6:
                        cm = gen_clean_mass_capped(n0, E, M, x, cap=900)
                        if cm is not None and cm >= 1.0 - 1e-6:
                            # Keep up to 15 certified/borderline only if we have too few uncert; skip fast
                            if checked_k < 180:
                                continue
                    cands.append((k, f"{oname}_{thm}", cm, n0, E, M, x))
                    cnt += 1
                    if cnt >= target_cnt:
                        break
                if cnt >= target_cnt:
                    break
            if cnt >= target_cnt:
                break

    print(f"Prepared {len(cands)} prism-free square points (k=6 uncert/skip, k=7) ({time.time()-t0:.1f}s)", flush=True)

    rows = []
    best_lb = 0.0
    for idx, (k, tag, cm, n0, E, M, x) in enumerate(cands):
        if time.time() - t0 > 380:
            print(f"[squares] 380s time cap at {idx}/{len(cands)}", flush=True)
            break
        lb, ub, l_best = rigid.Template(n0, E, x, M).gap(max_iter=200 if k == 6 else 120, tol=1e-5)
        fs = float(sum(x[i] * l_best[i] for i in range(len(E)) if i not in M))
        if lb > best_lb + 1e-6:
            best_lb = lb
            print(f"[{idx}/{len(cands)}] k={k} {tag} cm={cm} NEW BEST lb={lb:.6f}/ub={ub:.6f} fs={fs:.3f} ({time.time()-t0:.1f}s)", flush=True)
        if lb > 4.0 / 3.0 + 1e-6:
            print(f"!!! ALERT SQUARE k={k} > 4/3: {tag} lb={lb:.7f}", flush=True)
            json.dump({'k': k, 'tag': tag, 'n0': n0, 'E': E, 'M': sorted(M), 'x': x, 'l': list(map(float, l_best)), 'lb': lb, 'ub': ub},
                      open(os.path.join(out_dir, f'ALERT_sq_{k}_{idx}.json'), 'w'))
        rows.append((k, tag, n0, cm if cm is not None else -9.0, lb, ub, fs))

    rows.sort(key=lambda r: (-r[4], r[0]))
    with open(tsv_path, 'w') as fo:
        fo.write("# k\ttag\tn0\tclean_mass\tlb\tub\tfrac_share\n")
        for r in rows:
            fo.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]:.4f}\t{r[4]:.6f}\t{r[5]:.6f}\t{r[6]:.4f}\n")
    print(f"DONE scan_squares_k6_7: solved={len(rows)} best_lb={best_lb:.6f} ({time.time()-t0:.1f}s)", flush=True)


if __name__ == '__main__':
    main()
