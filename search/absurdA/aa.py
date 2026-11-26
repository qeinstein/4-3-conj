"""Alternating ascent from exotic seed metrics:
   c -> x = SEP-opt(c) -> l = worst lengths on supp(x) (engine A) -> c' = closure(l) -> repeat.
ratio(c') >= gap(x) >= ratio(c): monotone.  usage: aa.py family nseeds seed [rounds]"""
import sys, json, time, numpy as np
import ev, core
from families import FAMILIES


def x_of(C):
    s, X = core.sep(C)
    n = len(C)
    E = [(i, j) for i in range(n) for j in range(i + 1, n) if X[i, j] > 1e-7]
    return s, X, E


def aa(C, rounds=4, tag=''):
    hist = []
    n = len(C)
    for r in range(rounds):
        s, X, E = x_of(C)
        o, _ = core.tsp(C)
        rat = o / s
        x = [X[i, j] for i, j in E]
        g, l, rows = core.gap_of_point(n, E, x, max_iter=300, tol=1e-6)
        hist.append((round(rat, 6), round(g, 6), len(E) - n))
        print(f'  {tag} round {r}: ratio {rat:.6f} supp n+{len(E)-n} -> gap(x) {g:.6f}', flush=True)
        if g > 4 / 3 + 1e-6:
            d, _ = core.closure(n, E, l)
            ev.save_candidate(d, f'aa_{tag}_r{r}')
            print('!!! CANDIDATE', flush=True)
        d, _ = core.closure(n, E, np.maximum(l, 0))
        d = d / d[d > 0].min() if (d > 0).any() else d
        # tiny perturbation so SEP may choose a different optimal vertex
        if r > 0 and abs(g - hist[-2][1]) < 1e-6:
            break
        C = d
    return hist


if __name__ == '__main__':
    fam, ns, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    rounds = int(sys.argv[4]) if len(sys.argv) > 4 else 4
    rng = np.random.default_rng(seed)
    dim, gen = FAMILIES[fam]()
    for k in range(ns):
        th = rng.normal(0, 1.2, dim)
        C = gen(th)
        if len(C) > 19:
            print('n>19 skip'); break
        t0 = time.time()
        h = aa(C, rounds, f'{fam}_{seed}_{k}')
        with open('aa.log', 'a') as f:
            f.write(json.dumps({'fam': fam, 'seed': seed, 'k': k, 'hist': h, 't': round(time.time() - t0)}) + '\n')
