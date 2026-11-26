"""Evaluator for exotic metrics (absurdA). Float only.
evaluate(C, name, polish=True) -> dict(ratio=OPT/SEP, sep, opt, supp, polished gap)."""
import os, sys, json, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', '..', 'engine'))
import numpy as np
import core

ROOT = os.path.join(HERE, '..', '..')
LOG = os.path.join(HERE, 'results.log')


def metric_closure(C):
    C = np.array(C, float)
    n = len(C)
    for k in range(n):
        C = np.minimum(C, C[:, k:k + 1] + C[k:k + 1, :])
    return C


def graph_metric(n, edges, w=None):
    INF = 1e18
    C = np.full((n, n), INF)
    np.fill_diagonal(C, 0)
    for k, (u, v) in enumerate(edges):
        ww = 1.0 if w is None else w[k]
        if ww < C[u, v]:
            C[u, v] = C[v, u] = ww
    return metric_closure(C)


def is_metric(C, tol=1e-9):
    C = np.asarray(C, float)
    return np.all(C[:, :, None] <= C[:, None, :] + C[None, :, :].transpose(0, 2, 1) + tol) if len(C) < 80 else True


def save_candidate(C, name, X=None):
    path = os.path.join(ROOT, 'best_instances', f'candidate_A_{name}.json')
    d = {"n": len(C), "cost": [[float(v) for v in r] for r in C]}
    json.dump(d, open(path, 'w'))
    return path


def evaluate(C, name='', polish=True, perturb=0.0, verbose=True, seed=0):
    C = np.asarray(C, float)
    n = len(C)
    if perturb > 0:
        rng = np.random.default_rng(seed)
        P = rng.random((n, n)) * perturb
        P = (P + P.T) / 2
        np.fill_diagonal(P, 0)
        C = C + P  # adding small symmetric positive noise to off-diagonal keeps metric if C metric with min>=0? (triangle: c_ij+p_ij <= c_ik+c_kj+p_ik+p_kj needs p_ij<=p_ik+p_kj)
        C = metric_closure(C)
    t0 = time.time()
    s, X = core.sep(C)
    opt, tour = core.tsp(C)
    r = opt / s
    E = [(i, j) for i in range(n) for j in range(i + 1, n) if X[i, j] > 1e-7]
    vals = sorted(set(round(X[i, j], 4) for i, j in E))
    out = dict(name=name, n=n, sep=s, opt=opt, ratio=r, supp=len(E) - n, xvals=vals)
    if polish:
        try:
            g, l, rows = core.gap_of_point(n, E, [X[i, j] for i, j in E], max_iter=400, tol=1e-7)
            out['polish'] = g
        except Exception as e:
            out['polish'] = f'ERR {e}'
    out['time'] = round(time.time() - t0, 1)
    if verbose:
        print(json.dumps(out), flush=True)
    with open(LOG, 'a') as f:
        f.write(json.dumps(out) + '\n')
    if r > 4 / 3 + 1e-6:
        p = save_candidate(C, name)
        print('!!! CANDIDATE saved', p, flush=True)
    return out
