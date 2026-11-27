"""Hypohamiltonian (Petersen-minus-vertex) hubs on the vertices of a cubic hub graph K, rigid corridors (rigid.Template,
long-arm limit). Hub x = a vertex of the hub degree polytope (random objective). usage: ph2.py K seed [allrigid]"""
import sys, os, itertools, numpy as np
from scipy.optimize import linprog
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'engine'))
import rigid, core

PE = [(i, (i + 1) % 5) for i in range(5)] + [(i, i + 5) for i in range(5)] + [(5 + i, 5 + (i + 2) % 5) for i in range(5)]
hubE = [(a, b) for a, b in PE if 0 not in (a, b)]
ports = [1, 4, 5]
verts = list(range(1, 10)); loc = {v: i for i, v in enumerate(verts)}

KS = {
    'theta': (2, [(0, 1), (0, 1), (0, 1)]),
    'K4': (4, list(itertools.combinations(range(4), 2))),
    'prism': (6, [(0, 1), (1, 2), (0, 2), (3, 4), (4, 5), (3, 5), (0, 3), (1, 4), (2, 5)]),
    'K33': (6, [(i, 3 + j) for i in range(3) for j in range(3)]),
    'petersen': (10, PE),
}


def hub_x(rng):
    A = np.zeros((9, len(hubE)))
    for j, (a, b) in enumerate(hubE):
        A[loc[a], j] = 1; A[loc[b], j] = 1
    b = np.array([1.0 if v in ports else 2.0 for v in verts])
    return linprog(rng.normal(size=len(hubE)), A_eq=A, b_eq=b, bounds=(0, 1), method='highs').x


def build(Kname, rng, allrigid=False, twist=True):
    nK, KE = KS[Kname]
    xs = hub_x(rng)
    E, x, R = [], [], []
    for h in range(nK):
        for (a, b), v in zip(hubE, xs):
            if v > 1e-9:
                if allrigid and v > 1 - 1e-9:
                    R.append(len(E))
                E.append((9 * h + loc[a], 9 * h + loc[b])); x.append(float(v))
    used = [0] * nK
    for (a, b) in KE:
        pa = ports[(used[a] + (rng.integers(3) if twist else 0)) % 3] if False else ports[used[a]]
        pb = ports[used[b]]
        used[a] += 1; used[b] += 1
        R.append(len(E)); E.append((9 * a + loc[pa], 9 * b + loc[pb])); x.append(1.0)
    return 9 * nK, E, x, R, xs


if __name__ == '__main__':
    Kname, seed = sys.argv[1], int(sys.argv[2])
    allrigid = len(sys.argv) > 3 and sys.argv[3] == '1'
    rng = np.random.default_rng(seed)
    n0, E, x, R, xs = build(Kname, rng, allrigid)
    X = np.zeros((n0, n0))
    for (a, b), v in zip(E, x):
        X[a, b] += v; X[b, a] += v
    assert np.allclose(X.sum(1), 2)
    cv, _ = core.mincut_float(n0, X)
    if cv < 2 - 1e-9:
        sys.exit(f'infeasible mincut {cv}')
    t = rigid.Template(n0, E, x, R)
    g = t.gap()
    g = g[0] if isinstance(g, tuple) else g
    hx = tuple(round(v, 2) for v in xs)
    print(f'ph2 K={Kname} seed={seed} allrigid={allrigid} n0={n0} rigid-limit gap {g:.6f} hubx={hx}', flush=True)
    with open('results.log', 'a') as f:
        f.write(f'ph2 K={Kname} seed={seed} allrigid={allrigid} gap {g:.6f} hubx={hx}\n')
