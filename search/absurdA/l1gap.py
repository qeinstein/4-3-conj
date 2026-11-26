"""Gap of a SEP point x restricted to l1 (cut-cone) metrics: max over c = sum_S w_S delta_S of OPT(c) / c.x.
Max over SEP vertices x of this = max OPT/SEP over l1 metrics.  usage: l1gap.py vertices_file [start step]"""
import sys, os, json, numpy as np
from scipy.optimize import linprog
import ev, core
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from run_bonndata import parse_boyd, iter_vertices


def l1gap(n, E, x, max_iter=500, tol=1e-7):
    masks = np.arange(1, 2 ** (n - 1))
    B = np.zeros((len(masks), n), bool)
    for v in range(1, n):
        B[:, v] = (masks >> (v - 1)) & 1
    x = np.asarray(x, float)
    A = np.zeros(len(masks))
    for (u, v), xv in zip(E, x):
        A += xv * (B[:, u] != B[:, v])
    # pair -> cut incidence for metric construction
    pairs = [(u, v) for u in range(n) for v in range(u + 1, n)]
    P = np.array([(B[:, u] != B[:, v]) for u, v in pairs], float)  # npairs x ncuts
    rows = []
    w = 1.0 / A / len(A)  # start: uniform-ish
    w_best, lb = w.copy(), 0
    alpha = 0.5
    weval = w
    for it in range(max_iter):
        cvec = P @ weval
        C = np.zeros((n, n))
        iu = np.triu_indices(n, 1)
        C[iu] = cvec; C = C + C.T
        o, tour = core.tsp(C)
        val = o / (A @ weval)
        cross = np.zeros(len(masks))
        for i in range(n):
            a, b = tour[i], tour[(i + 1) % n]
            cross += (B[:, a] != B[:, b])
        rows.append(cross)
        if val > lb:
            lb, w_best = val, weval / (A @ weval)
        R = np.array(rows)
        m = len(masks)
        res = linprog(np.r_[np.zeros(m), -1.0], A_ub=np.hstack([-R, np.ones((len(R), 1))]), b_ub=np.zeros(len(R)),
                      A_eq=np.r_[A, 0.0][None], b_eq=[1.0], bounds=[(0, None)] * m + [(None, None)], method='highs')
        ub = -res.fun
        wl = res.x[:m]
        if ub - lb < tol:
            break
        if len(rows) > 1 and cross @ wl >= ub - 1e-9:
            alpha = min(1.0, alpha * 1.5 + 0.1)
        else:
            alpha = max(0.3, alpha * 0.9)
        weval = alpha * wl + (1 - alpha) * w_best
    return lb, ub, w_best


if __name__ == '__main__':
    path = sys.argv[1]
    start = int(sys.argv[2]) if len(sys.argv) > 2 else 0
    step = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    out = os.path.basename(path).replace('.txt', '') + '_l1gap.tsv'
    best = 0
    for idx, line in iter_vertices(path):
        if idx < start or (idx - start) % step:
            continue
        n, E, x = parse_boyd(line)
        lb, ub, w = l1gap(n, E, [float(v) for v in x])
        best = max(best, lb)
        with open(out, 'a') as f:
            f.write(f'{idx}\t{lb:.9f}\t{ub:.9f}\n')
        print(idx, round(lb, 6), round(ub, 6), 'best', round(best, 6), flush=True)
