"""Cartesian products of SEP points: z = (x_G (x) I + I (x) x_H)/2, then engine A (worst metric on support).
usage: products.py G H [maxiter]"""
import sys, itertools, numpy as np
import ev, core


def prism(a, b, c):
    E = {}
    for t in ((0, 1), (1, 2), (0, 2), (3, 4), (4, 5), (3, 5)):
        E[t] = 0.5
    n = 6
    for (s, t, k) in ((0, 3, a), (1, 4, b), (2, 5, c)):
        prev = s
        for i in range(k - 1):
            E[(prev, n)] = 1.0; prev = n; n += 1
        E[(prev, t)] = 1.0
    return n, E


def petersen():
    E = {}
    for i in range(5):
        E[(i, (i + 1) % 5)] = 2 / 3
        E[(i, i + 5)] = 2 / 3
        E[(5 + i, 5 + (i + 2) % 5)] = 2 / 3
    return 10, E


def cycle(k, val=1.0):
    if k == 2:
        return 2, {(0, 1): 2.0}
    return k, {(i, (i + 1) % k): val for i in range(k)}


def k4():
    return 4, {(i, j): 2 / 3 for i, j in itertools.combinations(range(4), 2)}


def product(G, H):
    nG, EG = G
    nH, EH = H
    idx = lambda g, h: g * nH + h
    Z = {}
    for (g, gg), v in EG.items():
        for h in range(nH):
            Z[(idx(g, h), idx(gg, h))] = v / 2
    for (h, hh), v in EH.items():
        for g in range(nG):
            Z[(idx(g, h), idx(g, hh))] = v / 2
    return nG * nH, Z


def check(n, Z):
    X = np.zeros((n, n))
    for (u, v), w in Z.items():
        X[u, v] += w; X[v, u] += w
    assert np.allclose(X.sum(1), 2), X.sum(1)
    assert X.max() <= 1 + 1e-9
    val, side = core.mincut_float(n, X)
    assert val >= 2 - 1e-9, val
    return X


LIB = {'prism111': lambda: prism(1, 1, 1), 'prism112': lambda: prism(1, 1, 2), 'prism222': lambda: prism(2, 2, 2),
       'prism122': lambda: prism(1, 2, 2), 'petersen': petersen, 'K2': lambda: cycle(2), 'K3': lambda: cycle(3),
       'C4': lambda: cycle(4), 'C5': lambda: cycle(5), 'K4': k4}

if __name__ == '__main__':
    G, H = LIB[sys.argv[1]](), LIB[sys.argv[2]]()
    mi = int(sys.argv[3]) if len(sys.argv) > 3 else 300
    n, Z = product(G, H)
    X = check(n, Z)
    E = list(Z.keys()); x = [Z[e] for e in E]
    g, l, rows = core.gap_of_point(n, E, x, max_iter=mi, tol=1e-6, verbose=False)
    print(f'product {sys.argv[1]} x {sys.argv[2]}: n={n} |E|={len(E)} gap(z) >= {g:.6f}', flush=True)
    with open('results.log', 'a') as f:
        f.write(f'product {sys.argv[1]} x {sys.argv[2]}: n={n} gap>={g:.6f}\n')
    np.save(f'prod_{sys.argv[1]}_{sys.argv[2]}_l.npy', l)
