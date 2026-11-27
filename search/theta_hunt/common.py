"""Helpers for non-half-integral theta-cyclic & heterogeneous-theta cubic templates."""
import os
import sys
import numpy as np
from scipy.optimize import linprog

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'engine'))
import core  # noqa: E402
from rigid import _components  # noqa: E402
from clean_cert import pms  # noqa: E402


def read_templates(path):
    """Yield (n0, E, M_set) from a template file."""
    with open(path) as f:
        for line in f:
            if line.startswith('#') or not line.strip():
                continue
            a, b, c = line.split(';')
            n0 = int(a)
            E = [tuple(map(int, e.split('-'))) for e in b.split()]
            M = set(map(int, c.split()))
            yield n0, E, M


def f_cycles(n, E, M):
    """Decompose F = E \\ M into disjoint cycles; returns list of edge-index lists in cyclic order."""
    M = set(M)
    adj = [[] for _ in range(n)]
    for ei, (u, v) in enumerate(E):
        if ei not in M:
            adj[u].append((v, ei))
            adj[v].append((u, ei))
    used_e = set()
    cycles = []
    for ei, (u, v) in enumerate(E):
        if ei in M or ei in used_e:
            continue
        cyc = [ei]
        used_e.add(ei)
        start, cur = u, v
        while cur != start:
            nxt = None
            for w, ej in adj[cur]:
                if ej not in used_e:
                    nxt = (w, ej)
                    break
            if nxt is None:
                raise ValueError(f"Non-cycle F-component at vertex {cur}")
            w, ej = nxt
            used_e.add(ej)
            cyc.append(ej)
            cur = w
        cycles.append(cyc)
    return cycles


def assign_theta(n, E, M, cycles, thetas, signs):
    """Build x vector: 1.0 on M, alternating theta_i / (1-theta_i) on even cycle i (0.5 on odd cycles)."""
    x = [0.0] * len(E)
    for ei in M:
        x[ei] = 1.0
    for cyc, th, s in zip(cycles, thetas, signs):
        if len(cyc) % 2 == 1:
            for ei in cyc:
                x[ei] = 0.5
        else:
            for k, ei in enumerate(cyc):
                x[ei] = th if (k + s) % 2 == 0 else (1.0 - th)
    return x


def is_sep_feasible(n, E, x, tol=1e-7):
    """Check degrees == 2 and Stoer-Wagner global min-cut >= 2."""
    deg = np.zeros(n)
    W = np.zeros((n, n))
    for (u, v), w in zip(E, x):
        deg[u] += w
        deg[v] += w
        W[u, v] += w
        W[v, u] += w
    if np.max(np.abs(deg - 2.0)) > tol:
        return False
    val, _ = core.mincut_float(n, W)
    return val >= 2.0 - tol


def heavy_components(n, E, M, x, tol=1e-7):
    """Connected components of M union {f in F : x_f > 0.5 + tol}."""
    M = set(M)
    pairs = [E[i] for i in range(len(E)) if i in M or x[i] > 0.5 + tol]
    return _components(n, pairs)


def gen_clean_mass(n, E, M, x):
    """Generalized clean-1/3 certificate for arbitrary x on cubic (G, M).
    Returns (clean_mass, num_pms, num_clean); clean_mass == -1.0 if LP infeasible."""
    M = set(M)
    P = pms(n, E)
    m = len(E)
    clean = []
    for N in P:
        Ns = set(N)
        pairs = [E[i] for i in range(m) if i not in Ns or i in M]
        clean.append(len(_components(n, pairs)) == 1)
    A = np.zeros((m, len(P)))
    for j, N in enumerate(P):
        A[N, j] = 1.0
    # arms: A_e . lam <= 1/3; F-edges: -A_f . lam <= -(1 - 4/3 * x_f)
    Aub = np.zeros((m, len(P)))
    bub = np.zeros(m)
    for i in range(m):
        if i in M:
            Aub[i] = A[i]
            bub[i] = 1.0 / 3.0
        else:
            Aub[i] = -A[i]
            bub[i] = -(1.0 - (4.0 / 3.0) * x[i])
    c = -np.array(clean, dtype=float)
    res = linprog(c, A_ub=Aub, b_ub=bub, A_eq=np.ones((1, len(P))), b_eq=[1.0],
                  bounds=(0, None), method='highs')
    cm = -float(res.fun) if res.status == 0 else -1.0
    return cm, len(P), sum(clean)


def canonical_x_key(n, E, x):
    """WL graph hash for deduplicating symmetric (G, M, x) assignments."""
    import networkx as nx
    G = nx.Graph()
    for v in range(n):
        G.add_node(v)
    for (u, v), w in zip(E, x):
        G.add_edge(u, v, w=f"{w:.6f}")
    return nx.weisfeiler_lehman_graph_hash(G, edge_attr='w', iterations=4)
