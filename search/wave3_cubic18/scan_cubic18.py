#!/usr/bin/env python3
"""Workstream 3C-1: Uncovered n0=18 prism-free cubic templates (nonham18.g6 + geng 3EC cubic),
across half-integral theta=1/2 and non-half-integral theta in {1/3, 1/4}.
Filters via generalized clean-1/3 certificate first, then evaluates exact rigid.Template.gap on uncertified ones.
"""
import itertools
import json
import os
import random
import subprocess
import sys
import time

import networkx as nx
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'engine'))
sys.path.insert(0, os.path.join(ROOT, 'search', 'theta_hunt'))

import core  # noqa: E402
import rigid  # noqa: E402
import common  # noqa: E402


def pms_sample(n, E, cap=24):
    """Find up to cap distinct perfect matchings of cubic graph (n, E)."""
    adj = [[] for _ in range(n)]
    for i, (a, b) in enumerate(E):
        adj[a].append((b, i))
        adj[b].append((a, i))
    out = []
    used = [False] * n
    cur = []

    def rec():
        if len(out) >= cap:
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
                if len(out) >= cap:
                    break
        used[v] = False

    rec()
    return out


def has_3arm_cut(n, E, M):
    """True if deleting 3 M-edges leaves a component with >= 3 vertices."""
    Ms = sorted(M)
    for e1, e2, e3 in itertools.combinations(Ms, 3):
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


def is_3ec(n, E):
    W = np.zeros((n, n))
    for u, v in E:
        W[u, v] += 1.0
        W[v, u] += 1.0
    val, _ = core.mincut_float(n, W)
    return val >= 3.0 - 1e-9


def wl_hash(n, E, M, x):
    G = nx.Graph()
    for v in range(n):
        G.add_node(v)
    for i, (u, v) in enumerate(E):
        G.add_edge(u, v, w=f"{x[i]:.6f}")
    return nx.weisfeiler_lehman_graph_hash(G, edge_attr='w', iterations=4)


def main():
    t0 = time.time()
    rng = random.Random(301)

    graphs = []
    nh18_path = os.path.join(ROOT, 'results', 'nonham18.g6')
    with open(nh18_path, 'rb') as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            G = nx.from_graph6_bytes(line)
            graphs.append(('nh18', sorted((min(u, v), max(u, v)) for u, v in G.edges())))
    print(f"Loaded {len(graphs)} non-Hamiltonian cubic graphs (n=18)", flush=True)

    # Also sample general 3EC cubic graphs on 18 vertices using engine/geng (-d3 -D3 -c 18, modulus 0/10)
    geng_bin = os.path.join(ROOT, 'engine', 'geng')
    geng_graphs = []
    if os.path.exists(geng_bin):
        p = subprocess.Popen([geng_bin, '-d3', '-D3', '-c', '18', '0/10'],
                             stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
        for raw in p.stdout:
            line = raw.strip()
            if not line:
                continue
            G = nx.from_graph6_bytes(line)
            E = sorted((min(u, v), max(u, v)) for u, v in G.edges())
            if is_3ec(18, E):
                geng_graphs.append(('geng3ec', E))
                if len(geng_graphs) >= 1800:
                    break
        p.terminate()
        p.wait()
        print(f"Added {len(geng_graphs)} general 3EC cubic n=18 graphs", flush=True)

    # Put general 3EC graphs first (since most nonham18 have 3-arm cuts), plus sample nonham18
    rng.shuffle(graphs)
    rng.shuffle(geng_graphs)
    pool = geng_graphs[:1200] + graphs[:300]
    uncert_cands = []
    seen_wl = set()
    checked_tpls = 0
    for gi, (src, E) in enumerate(pool):
        if time.time() - t0 > 220 or len(uncert_cands) >= 120:
            break
        if src == 'nh18' and not is_3ec(18, E):
            continue
        PMs = pms_sample(18, E, cap=10)
        for pmi, Mlist in enumerate(PMs):
            M = set(Mlist)
            if has_3arm_cut(18, E, M):
                continue
            cycles = common.f_cycles(18, E, M)
            even_idx = [i for i, c in enumerate(cycles) if len(c) % 2 == 0]
            # Test half-integral + up to 2 NHI theta configs per template
            configs = [('half', [0.5] * len(cycles), [0] * len(cycles))]
            if len(even_idx) == len(cycles):
                configs.append(('u_1/3', [1.0 / 3.0] * len(cycles), [0] * len(cycles)))
                configs.append(('u_1/4', [0.25] * len(cycles), [1 if k % 2 else 0 for k in range(len(cycles))]))
            elif even_idx:
                configs.append(('h_1/3', [1.0 / 3.0 if k in even_idx else 0.5 for k in range(len(cycles))], [0] * len(cycles)))

            for tag, ths, sgs in configs:
                x = common.assign_theta(18, E, M, cycles, ths, sgs)
                if not common.is_sep_feasible(18, E, x):
                    continue
                h = wl_hash(18, E, M, x)
                if h in seen_wl:
                    continue
                seen_wl.add(h)
                checked_tpls += 1
                cm, npms, ncl = common.gen_clean_mass(18, E, M, x)
                if cm < 1.0 - 1e-6:
                    uncert_cands.append((cm, tag, src, gi, pmi, E, M, x, len(cycles)))
        if (gi + 1) % 100 == 0:
            print(f"[filter {gi+1}] tpls={checked_tpls} uncert={len(uncert_cands)} ({time.time()-t0:.1f}s)", flush=True)

    # Sort prioritizing cm < 0 (LP-infeasible) then lowest cm, balance tag diversity
    uncert_cands.sort(key=lambda r: (0 if r[0] < 0 else 1, r[0]))
    nhi_u = [r for r in uncert_cands if r[1] != 'half'][:50]
    hi_u = [r for r in uncert_cands if r[1] == 'half'][:50]
    eval_list = []
    for a, b in itertools.zip_longest(hi_u, nhi_u):
        if a is not None:
            eval_list.append(a)
        if b is not None:
            eval_list.append(b)
    eval_list = eval_list[:90]
    print(f"Solving exact rigid.Template.gap on {len(eval_list)}/{len(uncert_cands)} uncertified prism-free n0=18 templates...", flush=True)

    out_dir = os.path.join(HERE, 'out')
    os.makedirs(out_dir, exist_ok=True)
    tsv_path = os.path.join(out_dir, 'cubic18.tsv')

    best_lb = 0.0
    rows = []
    for ui, (cm, tag, src, gi, pmi, E, M, x, ncyc) in enumerate(eval_list):
        if time.time() - t0 > 460:
            print(f"[cubic18] 460s time cap at {ui}/{len(eval_list)}", flush=True)
            break
        lb, ub, l_best = rigid.Template(18, E, x, M).gap(max_iter=300, tol=1e-6)
        fs = float(sum(x[i] * l_best[i] for i in range(len(E)) if i not in M))
        if lb > best_lb + 1e-6:
            best_lb = lb
            print(f"[{ui}/{len(eval_list)}] {src} {tag} cm={cm:.3f} cyc={ncyc} NEW BEST gap={lb:.6f}/{ub:.6f} fs={fs:.3f} ({time.time()-t0:.1f}s)", flush=True)
        if lb > 4.0 / 3.0 + 1e-6:
            print(f"!!! ALERT CUBIC18 > 4/3: {src} {tag} gap={lb:.7f}", flush=True)
            json.dump({'src': src, 'tag': tag, 'n0': 18, 'E': E, 'M': sorted(M), 'x': x, 'l': list(map(float, l_best)), 'lb': lb, 'ub': ub},
                      open(os.path.join(out_dir, f'ALERT_c18_{ui}.json'), 'w'))
        rows.append((src, gi, pmi, tag, ncyc, cm, lb, ub, fs))

    rows.sort(key=lambda r: -r[6])
    with open(tsv_path, 'w') as fo:
        fo.write("# src\tgi\tpmi\ttag\tncyc\tclean_mass\tlb\tub\tfrac_share\n")
        for r in rows:
            fo.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]}\t{r[4]}\t{r[5]:.4f}\t{r[6]:.6f}\t{r[7]:.6f}\t{r[8]:.4f}\n")
    print(f"DONE scan_cubic18: checked={checked_tpls} uncert={len(uncert_cands)} solved={len(rows)} best_lb={best_lb:.6f} ({time.time()-t0:.1f}s)", flush=True)


if __name__ == '__main__':
    main()
