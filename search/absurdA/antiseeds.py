"""'Anti-metric' SEP vertices: x = argmax_{SEP} c.x (longest-tour LP) or argmin of a random NON-metric cost, for exotic
c; then engine A gives the worst metric for that x.  usage: antiseeds.py n count seed mode(max|rand|mix)"""
import sys, json, numpy as np
import ev, core
from seeds import GENS
from ev import metric_closure

n, count, seed, mode = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
rng = np.random.default_rng(seed)
best = 0
for k in range(count):
    g = GENS[k % len(GENS)]
    C = metric_closure(g(rng, n)); C = C / C.max()
    if mode == 'max':
        cost = -C
    elif mode == 'rand':
        cost = rng.random((n, n)); cost = (cost + cost.T) / 2
    else:  # mix: metric minus a random multiple of its square (concave-convex mixture)
        cost = C - rng.uniform(0.5, 2) * C ** 2
    np.fill_diagonal(cost, 0)
    try:
        s, X = core.sep(cost)
    except Exception as e:
        continue
    E = [(i, j) for i in range(n) for j in range(i + 1, n) if X[i, j] > 1e-7]
    ex = len(E) - n
    vals = sorted(set(round(X[i, j], 4) for i, j in E))
    rec = {'gen': g.__name__, 'k': k, 'mode': mode, 'excess': ex, 'xvals': vals}
    if ex >= 3:
        gg, l, rows = core.gap_of_point(n, E, [X[i, j] for i, j in E], max_iter=300, tol=1e-6)
        rec['gap'] = gg
        if gg > best:
            best = gg
            json.dump({'n': n, 'E': E, 'x': [X[i, j] for i, j in E], 'l': list(l), 'gap': gg},
                      open(f'anti_best_{n}_{mode}_{seed}.json', 'w'))
        if gg > 4 / 3 + 1e-6:
            d, _ = core.closure(n, E, l)
            ev.save_candidate(d, f'anti_{n}_{mode}_{seed}_{k}')
            print('!!! CANDIDATE', flush=True)
    print(json.dumps(rec), flush=True)
