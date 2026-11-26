"""Random exotic metrics at n=17..19 as generators of SEP vertices; engine A (gap of x) on those with large support.
usage: seeds.py n count seed min_excess"""
import sys, json, time, itertools, numpy as np
import ev, core
from ev import metric_closure, graph_metric


def eucl(rng, n, dim=2):
    P = rng.random((n, dim))
    return np.sqrt(((P[:, None] - P[None]) ** 2).sum(-1))


def lp_pts(rng, n):
    p = rng.choice([1, 1.5, 3, 99]); dim = rng.integers(2, 5)
    P = rng.random((n, dim)) ** rng.uniform(0.3, 3)
    D = np.abs(P[:, None] - P[None])
    return D.max(-1) if p == 99 else (D ** p).sum(-1) ** (1 / p)


def ultra_plus_line(rng, n):
    # random hierarchical clustering heights + positions on a line
    h = np.zeros((n, n)); clusters = [list(range(n))]; height = 1.0
    perm = rng.permutation(n)
    def split(S, H):
        if len(S) <= 1: return
        k = rng.integers(1, len(S))
        A, B = S[:k], S[k:]
        for a in A:
            for b in B:
                h[a, b] = h[b, a] = H
        split(A, H * rng.uniform(0.2, 0.9)); split(B, H * rng.uniform(0.2, 0.9))
    split(list(perm), 1.0)
    x = rng.random(n) * rng.uniform(0.2, 3)
    L = np.abs(x[:, None] - x[None])
    return h + L if rng.random() < 0.5 else np.maximum(h, L)


def two_trees(rng, n):
    C = np.zeros((n, n))
    for _ in range(2):
        # random weighted tree metric on n leaves + some steiner nodes
        m = n + n - 2
        E = []; W = []
        nodes = list(range(n))
        nxt = n
        pool = list(rng.permutation(n))
        while len(pool) > 1:
            a = pool.pop(rng.integers(len(pool))); b = pool.pop(rng.integers(len(pool)))
            E += [(a, nxt), (b, nxt)]; W += list(rng.exponential(1, 2)); pool.append(nxt); nxt += 1
        D = graph_metric(nxt, E, W)[:n, :n]
        C += D * rng.uniform(0.3, 1)
    return C


def hyper(rng, n):
    R = rng.uniform(1, 6) * (1 + rng.random(n))
    ang = 2 * np.pi * rng.random(n)
    X = np.c_[np.cosh(R), np.sinh(R) * np.cos(ang), np.sinh(R) * np.sin(ang)]
    B = X[:, None, 0] * X[None, :, 0] - X[:, None, 1] * X[None, :, 1] - X[:, None, 2] * X[None, :, 2]
    return np.arccosh(np.maximum(B, 1.0))


def sphere_geo(rng, n):
    P = rng.normal(size=(n, 3)); P /= np.linalg.norm(P, axis=1)[:, None]
    P[:, 2] *= rng.uniform(0, 1)  # squash
    P /= np.linalg.norm(P, axis=1)[:, None]
    return np.arccos(np.clip(P @ P.T, -1, 1))


def snowflake(rng, n):
    C = eucl(rng, n, rng.integers(1, 4))
    return C ** rng.uniform(0.3, 1)


def clustered(rng, n):
    k = rng.integers(3, 7)
    cen = rng.random((k, 2)) * 10
    lab = rng.integers(0, k, n)
    P = cen[lab] + rng.normal(0, rng.uniform(0.05, 1), (n, 2))
    return np.sqrt(((P[:, None] - P[None]) ** 2).sum(-1))


def nonsp_graph(rng, n):
    # random cubic-ish graph with random weights scaled over several orders of magnitude
    while True:
        E = set()
        for i in range(n):
            E.add((i, (i + 1) % n))
        for _ in range(rng.integers(n // 3, n)):
            a, b = rng.choice(n, 2, replace=False)
            E.add((min(a, b), max(a, b)))
        E = list(E)
        W = np.exp(rng.normal(0, rng.uniform(0.5, 2.5), len(E)))
        return graph_metric(n, E, W)


def cut_sum(rng, n):
    k = rng.integers(4, 12)
    C = np.zeros((n, n))
    for _ in range(k):
        S = rng.random(n) < rng.uniform(0.1, 0.5)
        C += rng.exponential(1) * (S[:, None] != S[None])
    return C + 1e-3 * eucl(rng, n)


GENS = [eucl, lp_pts, ultra_plus_line, two_trees, hyper, sphere_geo, snowflake, clustered, nonsp_graph, cut_sum]

if __name__ == '__main__':
    n, count, seed, minex = (int(v) for v in sys.argv[1:5])
    rng = np.random.default_rng(seed)
    best = 0
    for k in range(count):
        g = GENS[k % len(GENS)]
        C = g(rng, n)
        C = metric_closure(C)
        C = C / C[C > 0].min() if (C > 1e-12).any() else C
        try:
            s, X = core.sep(C)
        except Exception:
            continue
        E = [(i, j) for i in range(n) for j in range(i + 1, n) if X[i, j] > 1e-7]
        ex = len(E) - n
        rec = {'gen': g.__name__, 'k': k, 'excess': ex, 'xvals': sorted(set(round(X[i, j], 4) for i, j in E))}
        if ex >= minex:
            o, _ = core.tsp(C)
            rec['ratio'] = o / s
            gg, l, rows = core.gap_of_point(n, E, [X[i, j] for i, j in E], max_iter=300, tol=1e-6)
            rec['gap'] = gg
            if gg > best:
                best = gg
                json.dump({'n': n, 'E': E, 'x': [X[i, j] for i, j in E], 'l': list(l), 'gap': gg, 'rec': rec},
                          open(f'seedbest_{n}_{seed}.json', 'w'))
            if gg > 4 / 3 + 1e-6:
                d, _ = core.closure(n, E, l)
                ev.save_candidate(d, f'seed_{n}_{seed}_{k}')
                print('!!! CANDIDATE', flush=True)
            print(json.dumps(rec), flush=True)
        with open(f'seeds_{n}_{seed}.jsonl', 'a') as f:
            f.write(json.dumps(rec) + '\n')
