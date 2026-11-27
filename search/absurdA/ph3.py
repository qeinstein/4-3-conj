"""Hub = (non-Hamiltonian cubic graph G) minus a vertex v; ports = N(v): no Hamiltonian port-port path.
Hubs on theta/K4, rigid corridors, rigid limit (rigid.Template). usage: ph3.py G K seed [share]"""
import sys, os, itertools, numpy as np
from scipy.optimize import linprog
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'engine'))
import rigid, core
from ph2 import KS


def coxeter():
    E = []
    a = lambda i: i % 7; b = lambda i: 7 + i % 7; c = lambda i: 14 + i % 7; d = lambda i: 21 + i % 7
    for i in range(7):
        E += [(a(i), a(i + 1)), (b(i), b(i + 2)), (c(i), c(i + 3)), (d(i), a(i)), (d(i), b(i)), (d(i), c(i))]
    return 28, E


def petersen():
    return 10, [(i, (i + 1) % 5) for i in range(5)] + [(i, i + 5) for i in range(5)] + [(5 + i, 5 + (i + 2) % 5) for i in range(5)]


GS = {'coxeter': coxeter, 'petersen': petersen}

if __name__ == '__main__':
    Gname, Kname, seed = sys.argv[1], sys.argv[2], int(sys.argv[3])
    share = float(sys.argv[4]) if len(sys.argv) > 4 else 0.0
    rng = np.random.default_rng(seed)
    nG, GE = GS[Gname]()
    deg = np.zeros(nG, int)
    for u, v in GE: deg[u] += 1; deg[v] += 1
    assert (deg == 3).all()
    v0 = 0
    ports = [w for u, w in GE if u == v0] + [u for u, w in GE if w == v0]
    hubE = [(u, w) for u, w in GE if v0 not in (u, w)]
    verts = [u for u in range(nG) if u != v0]; loc = {u: i for i, u in enumerate(verts)}
    m = len(verts)
    while True:
        A = np.zeros((m, len(hubE)))
        for j, (u, w) in enumerate(hubE):
            A[loc[u], j] = 1; A[loc[w], j] = 1
        bb = np.array([1.0 if u in ports else 2.0 for u in verts])
        xs = linprog(rng.normal(size=len(hubE)), A_eq=A, b_eq=bb, bounds=(0, 1), method='highs').x
        # hub-internal subtour check: sets without ports need x(delta) >= 2; checked globally below
        nK, KE = KS[Kname]
        E, x, R = [], [], []
        for h in range(nK):
            for (u, w), val in zip(hubE, xs):
                if val > 1e-9:
                    if val > 1 - 1e-9: R.append(len(E))
                    E.append((m * h + loc[u], m * h + loc[w])); x.append(float(val))
        used = [0] * nK
        for (p, q) in KE:
            pa, pb = ports[used[p]], ports[used[q]]; used[p] += 1; used[q] += 1
            R.append(len(E)); E.append((m * p + loc[pa], m * q + loc[pb])); x.append(1.0)
        n0 = m * nK
        X = np.zeros((n0, n0))
        for (u, w), val in zip(E, x): X[u, w] += val; X[w, u] += val
        cv, _ = core.mincut_float(n0, X)
        if cv >= 2 - 1e-9: break
        print('hub x infeasible (subtour), resample', flush=True)
    vals = sorted(set(round(v, 3) for v in xs))
    t = rigid.Template(n0, E, x, R)
    b, ub, l = t.gap(min_frac_share=share)
    print(f'ph3 G={Gname} K={Kname} seed={seed} share={share} n0={n0} |E|={len(E)} xvals={vals} gap {b:.6f} ub {ub:.6f}', flush=True)
    with open('results.log', 'a') as f:
        f.write(f'ph3 G={Gname} K={Kname} seed={seed} share={share} gap {b:.6f} ub {ub:.6f} xvals={vals}\n')
