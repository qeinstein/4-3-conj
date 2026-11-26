"""(1+1)-ES over point coordinates in (R^d, l_p) maximising OPT/SEP, then alternating ascent (aa) on the best.
usage: optpts.py n d p iters seed"""
import sys, json, numpy as np
import ev, core
from aa import aa


def metric(P, p):
    D = np.abs(P[:, None] - P[None])
    if p >= 50:
        return D.max(-1)
    return (D ** p).sum(-1) ** (1 / p)


def score(C):
    s, X = core.sep(C)
    o, _ = core.tsp(C)
    return o / s


if __name__ == '__main__':
    n, d = int(sys.argv[1]), int(sys.argv[2]); p = float(sys.argv[3]); iters, seed = int(sys.argv[4]), int(sys.argv[5])
    rng = np.random.default_rng(seed)
    best_all = 0; P_all = None
    it = 0
    while it < iters:
        P = rng.random((n, d)); f = score(metric(P, p)); it += 1
        sig = 0.1; stall = 0
        while it < iters and stall < 150:
            Q = P.copy()
            k = rng.integers(1, 4)
            idx = rng.choice(n, k, replace=False)
            Q[idx] += rng.normal(0, sig, (k, d))
            f2 = score(metric(Q, p)); it += 1
            if f2 >= f:
                stall = 0 if f2 > f + 1e-9 else stall + 1
                P, f = Q, f2; sig = min(sig * 1.2, 0.5)
            else:
                stall += 1; sig = max(sig * 0.95, 0.002)
            if f > best_all + 1e-9:
                best_all, P_all = f, P.copy()
                print(f'pts n{n} d{d} p{p} it {it} best {best_all:.6f}', flush=True)
                if best_all > 4 / 3 + 1e-6:
                    ev.save_candidate(metric(P_all, p), f'pts_{n}_{d}_{p}_{seed}')
    json.dump({'P': P_all.tolist(), 'best': best_all}, open(f'pts_{n}_{d}_{int(p)}_{seed}.json', 'w'))
    h = aa(metric(P_all, p), 4, f'pts{n}_{d}_{p}_{seed}')
    with open('aa.log', 'a') as f:
        f.write(json.dumps({'fam': f'pts{n}_{d}_{p}', 'seed': seed, 'hist': h}) + '\n')
