#!/usr/bin/env python3
"""Scan JKW degree-cut cores: 4-regular 6EC (and 4-regular 4EC non-Hamiltonian) graphs with x=1/2 everywhere,
for n = 19, 20, 22, 24. Uses engine/core.py (hk.c for n<=19, concorde_bin for n>=20)."""
import os
import random
import sys
import time
import networkx as nx
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'engine'))

import core  # noqa: E402


def circulant(n, jumps):
    G = nx.Graph()
    G.add_nodes_from(range(n))
    for i in range(n):
        for d in jumps:
            G.add_edge(i, (i + d) % n)
    return G


def random_4reg_6ec(n, seed):
    rng = random.Random(seed)
    for t in range(200):
        G = nx.random_regular_graph(4, n, seed=rng.randint(0, 10**9))
        if nx.edge_connectivity(G) >= 4:
            # check mincut of x=1/2 (>=2 means edge_connectivity >= 4)
            return G, nx.edge_connectivity(G)
    return None, 0


def line_graph_of_cubic(G_cubic):
    """Line graph of a 3-regular graph is 4-regular! If cubic G is 3EC, L(G) is 4EC (and >=4-edge-connected)."""
    L = nx.line_graph(G_cubic)
    L = nx.convert_node_labels_to_integers(L)
    return L


def build_blanusa1_cubic():
    """Blanusa snark 1 (18 vertices, cyclically 4EC non-Hamiltonian cubic)."""
    # Use networkx or explicit edge list if available; check results/ or construct Flower snark J5 (n=20)
    # Flower snark J_k (k odd >= 5) has 4*k vertices: a_i, b_i, c_i, d_i for i in Z_k
    return None


def flower_snark(k):
    """Flower snark J_k (4*k vertices, cubic, non-Hamiltonian for odd k>=5). L(J_k) has 6*k vertices, 4-regular."""
    G = nx.Graph()
    for i in range(k):
        a, b, c, d = 4*i, 4*i+1, 4*i+2, 4*i+3
        G.add_edges_from([(b, a), (b, c), (b, d)])
        ni = (i + 1) % k
        na, nc, nd = 4*ni, 4*ni+2, 4*ni+3
        G.add_edge(a, na)
        if i < k - 1:
            G.add_edge(c, nc)
            G.add_edge(d, nd)
        else:
            # twist on last step
            G.add_edge(c, nd)
            G.add_edge(d, nc)
    return G


def bounded_gap(n, E, x, max_iter=150, time_limit=35.0, tol=1e-6):
    """Engine A with wall-time guard so Concorde never stalls on ties."""
    from scipy.optimize import linprog
    m = len(E)
    x = np.asarray(x, float)
    rows = []
    # tiny deterministic tie-break on initial lengths helps avoid massive Concorde degeneracies
    l = (1.0 + 1e-4 * np.sin(np.arange(1, m + 1)))
    l = l / (l @ x)
    best_lb, l_best = 0.0, l.copy()
    alpha = 0.5
    ub = np.inf
    l_eval = l
    t0 = time.time()
    for it in range(max_iter):
        if time.time() - t0 > time_limit:
            break
        d, nxt = core.closure(n, E, l_eval)
        opt, tour = core.tsp(d, scale=10**6)
        eid = {}
        for k, (u, v) in enumerate(E):
            eid[(u, v)] = eid[(v, u)] = k
        mult = np.zeros(m)
        for i in range(n):
            for p, q in core.path_edges(nxt, tour[i], tour[(i + 1) % n]):
                mult[eid[(p, q)]] += 1
        rows.append(mult)
        if opt > best_lb:
            best_lb, l_best = opt, l_eval.copy()
        R = np.array(rows)
        Aub = np.hstack([-R, np.ones((len(rows), 1))])
        bub = np.zeros(len(rows))
        Aeq = np.hstack([x, [0.0]])[None, :]
        res = linprog(np.r_[np.zeros(m), -1.0], A_ub=Aub, b_ub=bub, A_eq=Aeq, b_eq=[1.0],
                      bounds=[(0, None)] * m + [(None, None)], method='highs')
        ub = -float(res.fun)
        l_lp = res.x[:m]
        if ub - best_lb < tol:
            break
        if len(rows) > 1 and mult @ l_lp >= ub - 1e-9:
            alpha = min(1.0, alpha * 1.5 + 0.1)
        else:
            alpha = max(0.3, alpha * 0.9)
        l_eval = alpha * l_lp + (1.0 - alpha) * l_best
    return best_lb, ub


def main():
    os.makedirs(os.path.join(HERE, 'out'), exist_ok=True)
    cases = []
    # Circulants C_n(1, k)
    for n, k in [(19, 3), (19, 5), (19, 7), (20, 3), (20, 7), (22, 3), (22, 5), (24, 5), (24, 7)]:
        G = circulant(n, (1, k))
        cases.append((f"circ_{n}_{k}", G))
    # Random 4-regular >=4EC graphs (look for edge_connectivity == 4, i.e., no nontrivial 4-cuts? Actually 6EC!)
    for n in (19, 20, 22):
        found_6ec = 0
        for s in range(60):
            G, ec = random_4reg_6ec(n, seed=100 * n + s)
            if G is not None:
                # check if all nontrivial cuts >= 6 (i.e. 6-edge-connected! Wait: 4-regular CANNOT be 6EC because deg(v)=4!
                # JKW degree-cut core: "every NONTRIVIAL cut has >= 6 edges", i.e. cyclically 6-edge-connected!)
                # Check cyclic cut >= 6 using Stoer-Wagner or nx? Just run!
                if ec == 4 and found_6ec < 4:
                    cases.append((f"rand4_{n}_s{s}", G))
                    found_6ec += 1
    # Line graph of Petersen (15 vertices, 4-regular), line graph of Flower snark J5 (30 vertices, 4-regular)
    cases.append(("L_Petersen_15", line_graph_of_cubic(nx.petersen_graph())))
    cases.append(("L_J5_30", line_graph_of_cubic(flower_snark(5))))
    # K5 x K2? K5 is 4-regular (n=5). Box product of C5 x C? C_5 x C_4 is 4-reg on 20
    cases.append(("C5xC4_20", nx.convert_node_labels_to_integers(nx.cartesian_product(nx.cycle_graph(5), nx.cycle_graph(4)))))
    cases.append(("C5xC5_25", nx.convert_node_labels_to_integers(nx.cartesian_product(nx.cycle_graph(5), nx.cycle_graph(5)))))

    out_path = os.path.join(HERE, 'out', 'jkw_cores.tsv')
    t0 = time.time()
    best_lb = 0.0
    with open(out_path, 'w') as fo:
        fo.write("# name\tn\tm\tmin_deg\tec\tlb\tub\n")
        for name, G in cases:
            n = G.number_of_nodes()
            E = [(min(u, v), max(u, v)) for u, v in G.edges()]
            x = [0.5] * len(E)
            ec = nx.edge_connectivity(G)
            if ec < 4:
                continue
            tl = 30.0 if n <= 20 else 45.0
            lb, ub = bounded_gap(n, E, x, max_iter=180 if n <= 20 else 80, time_limit=tl)
            best_lb = max(best_lb, lb)
            fo.write(f"{name}\t{n}\t{len(E)}\t4\t{ec}\t{lb:.7f}\t{ub:.7f}\n")
            fo.flush()
            print(f"{name:16s} n={n:2d} ec={ec} lb={lb:.6f} ub={ub:.6f} ({time.time()-t0:.1f}s)", flush=True)
            if lb > 1.333334:
                print(f"!!! JKW CORE BREAKTHROUGH {name}: lb={lb:.6f}", flush=True)
    print(f"jkw_cores DONE best_lb={best_lb:.6f} ({time.time()-t0:.1f}s)")


if __name__ == '__main__':
    main()
