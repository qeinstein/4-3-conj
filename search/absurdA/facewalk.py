"""Optimal-face walk: worst metrics have huge SEP-optimal faces (many ties). Enumerate other vertices x' of the optimal
face of SEP(c) (random secondary objectives), compute gap(x') by engine A, move to the best x' (and its worst metric).
gap(x') >= OPT(c)/SEP(c) for every x' in the face.  usage: facewalk.py start steps probes seed
start: prism:a,b,c | json path with {n, cost} or {n,E,x}"""
import sys, json, numpy as np
from scipy.optimize import linprog
import ev, core
from superpose import prism_metric


def sep_face(C, r, val, tol=1e-7, max_iter=300):
    n = len(C)
    iu = np.triu_indices(n, 1)
    m = len(iu[0])
    cost = C[iu]
    Aeq = np.zeros((n, m))
    for k, (a, b) in enumerate(zip(*iu)):
        Aeq[a, k] = 1; Aeq[b, k] = 1
    cuts = [cost.copy()]
    rhs = [val * (1 + tol) + tol]
    for _ in range(max_iter):
        res = linprog(r, A_ub=np.array(cuts), b_ub=np.array(rhs), A_eq=Aeq, b_eq=np.full(n, 2.0), bounds=(0, 1),
                      method='highs')
        if res.status != 0:
            return None
        X = np.zeros((n, n)); X[iu] = res.x; X = X + X.T
        v, side = core.mincut_float(n, X)
        if v >= 2 - 1e-9:
            return X
        S = np.zeros(n, bool); S[side] = True
        row = np.array([-1.0 if S[a] != S[b] else 0.0 for a, b in zip(*iu)])
        cuts.append(row); rhs.append(-2.0)
    return None


def key(X):
    n = len(X)
    return tuple((i, j, round(X[i, j], 5)) for i in range(n) for j in range(i + 1, n) if X[i, j] > 1e-7)


def gap_x(X):
    n = len(X)
    E = [(i, j) for i in range(n) for j in range(i + 1, n) if X[i, j] > 1e-7]
    g, l, rows = core.gap_of_point(n, E, [X[i, j] for i, j in E], max_iter=300, tol=1e-6)
    d, _ = core.closure(n, E, np.maximum(l, 0))
    return g, d, len(E) - n


if __name__ == '__main__':
    start, steps, probes, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    rng = np.random.default_rng(seed)
    if start.startswith('prism:'):
        C = prism_metric(*[int(v) for v in start[6:].split(',')])
    else:
        C = np.array(json.load(open(start))['cost'], float)
    n = len(C)
    s, X = core.sep(C)
    g, C, ex = gap_x(X)
    print(f'start gap {g:.6f} excess {ex}', flush=True)
    seen = {key(X): g}
    best = g
    for st in range(steps):
        s, X0 = core.sep(C)
        o, _ = core.tsp(C)
        cand = []
        for pr in range(probes):
            r = rng.normal(size=n * (n - 1) // 2)
            X = sep_face(C, r, s)
            if X is None:
                continue
            k = key(X)
            if k in seen:
                continue
            gx, dx, exx = gap_x(X)
            seen[k] = gx
            cand.append((gx, exx, dx))
            print(f'  step {st} probe {pr}: new vertex excess {exx} gap {gx:.6f}', flush=True)
            if gx > 4 / 3 + 1e-6:
                ev.save_candidate(dx, f'face_{n}_{seed}_{st}_{pr}')
                print('!!! CANDIDATE', flush=True)
        if not cand:
            print(f'step {st}: no new vertices', flush=True)
            # random kick: perturb metric slightly
            C = ev.metric_closure(C * np.exp(rng.normal(0, 0.05, C.shape)) * 0.5 + 0.5 * C)
            C = np.minimum(C, C.T)
            continue
        cand.sort(key=lambda t: -t[0])
        # move: to the best new vertex with prob .7, else a random one (diversify)
        pick = cand[0] if rng.random() < 0.7 else cand[rng.integers(len(cand))]
        C = pick[2]
        best = max(best, cand[0][0])
        print(f'step {st}: ratio(c) {o/s:.6f}; {len(cand)} new; best new {cand[0][0]:.6f}; moved to {pick[0]:.6f} (ex {pick[1]}); overall {best:.6f}', flush=True)
