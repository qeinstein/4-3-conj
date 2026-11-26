"""Superposition of two near-extremal metrics on the same point set with a conflicting identification:
   c = c1 + lam * c2[sigma][:,sigma]   (mode sum)   or   max(c1, lam*c2[sigma][:,sigma])  (mode max)
Local search over sigma (swaps) and lam maximising OPT/SEP.  usage: superpose.py mode n_iters seed [a b c]"""
import sys, json, numpy as np
import ev, core
from ev import graph_metric


def prism_metric(a, b, c, tri=1e-3):
    n = 6 + (a - 1) + (b - 1) + (c - 1)
    E, W = [], []
    for t in ((0, 1), (1, 2), (0, 2), (3, 4), (4, 5), (3, 5)):
        E.append(t); W.append(tri)
    nxt = 6
    for (s, t, k) in ((0, 3, a), (1, 4, b), (2, 5, c)):
        prev = s
        for i in range(k - 1):
            E.append((prev, nxt)); W.append(1.0); prev = nxt; nxt += 1
        E.append((prev, t)); W.append(1.0)
    return graph_metric(n, E, W)


def score(C):
    s, X = core.sep(C)
    o, _ = core.tsp(C)
    return o / s


def main():
    mode, iters, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    abc = tuple(int(v) for v in sys.argv[4:7]) if len(sys.argv) > 6 else (5, 5, 5)
    rng = np.random.default_rng(seed)
    c1 = prism_metric(*abc)
    n = len(c1)
    c2 = c1.copy()

    def build(sig, lam):
        D = c2[np.ix_(sig, sig)] * lam
        return c1 + D if mode == 'sum' else np.maximum(c1, D)

    sig = rng.permutation(n); lam = 1.0
    f = score(build(sig, lam))
    best = f
    for it in range(iters):
        s2 = sig.copy(); l2 = lam
        r = rng.random()
        if r < 0.8:
            k = 1 + rng.integers(2)
            for _ in range(k):
                i, j = rng.choice(n, 2, replace=False); s2[i], s2[j] = s2[j], s2[i]
        else:
            l2 = lam * np.exp(rng.normal(0, 0.3))
        f2 = score(build(s2, l2))
        if f2 >= f:
            sig, lam, f = s2, l2, f2
        if f > best + 1e-9:
            best = f
            print(f'{mode} {abc} it {it} best {best:.6f} lam {lam:.3f}', flush=True)
            if best > 4 / 3 + 1e-6:
                ev.save_candidate(build(sig, lam), f'superpose_{mode}_{seed}')
                print('!!! CANDIDATE', flush=True)
    json.dump({'mode': mode, 'abc': abc, 'sigma': [int(v) for v in sig], 'lam': lam, 'best': best},
              open(f'sup_{mode}_{seed}.json', 'w'))
    ev.evaluate(build(sig, lam), f'superpose_{mode}_{abc}_{seed}', polish=True)


if __name__ == "__main__":
    main()
