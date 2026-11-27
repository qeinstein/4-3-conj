"""Hypohamiltonian hubs: H = Petersen minus a vertex (no Hamiltonian path between any two of the 3 ports, since that
would close a Hamiltonian cycle of Petersen). Two hubs joined by 3 corridors (paths with k interior points, x=1).
Hub x: any SEP-feasible vertex (ports have hub-degree 1).  Engine A on the whole point.  usage: petersen_hub.py k seed"""
import sys, itertools, numpy as np
from scipy.optimize import linprog
import ev, core

k, seed = int(sys.argv[1]), int(sys.argv[2])
rng = np.random.default_rng(seed)
# Petersen: outer 0-4, inner 5-9; remove vertex 0 -> ports 1,4,5
PE = [(i, (i + 1) % 5) for i in range(5)] + [(i, i + 5) for i in range(5)] + [(5 + i, 5 + (i + 2) % 5) for i in range(5)]
hubE = [(a, b) for a, b in PE if 0 not in (a, b)]
ports = [1, 4, 5]
verts = [v for v in range(1, 10)]
loc = {v: i for i, v in enumerate(verts)}


def hub_x(rng):
    A = np.zeros((9, len(hubE)))
    for j, (a, b) in enumerate(hubE):
        A[loc[a], j] = 1; A[loc[b], j] = 1
    b = np.array([1.0 if v in ports else 2.0 for v in verts])
    r = linprog(rng.normal(size=len(hubE)), A_eq=A, b_eq=b, bounds=(0, 1), method='highs')
    return r.x


xs = hub_x(rng)
print('hub x:', {e: round(v, 3) for e, v in zip(hubE, xs)})
E, x = [], []
n = 0
def add_hub(off):
    for (a, b), v in zip(hubE, xs):
        if v > 1e-9:
            E.append((off + loc[a], off + loc[b])); x.append(v)
add_hub(0); add_hub(9); n = 18
for p in ports:  # corridor between port p of hub0 and port p of hub1 (identity pairing)
    prev = loc[p]
    for i in range(k):
        E.append((prev, n)); x.append(1.0); prev = n; n += 1
    E.append((prev, 9 + loc[p])); x.append(1.0)
X = np.zeros((n, n))
for (a, b), v in zip(E, x):
    X[a, b] += v; X[b, a] += v
assert np.allclose(X.sum(1), 2), X.sum(1)
cv, _ = core.mincut_float(n, X)
print('n', n, 'mincut', cv)
if cv < 2 - 1e-9:
    sys.exit('infeasible')
g, l, rows = core.gap_of_point(n, E, x, max_iter=400, tol=1e-6)
print(f'petersen-hub prism k={k} seed={seed}: n={n} gap {g:.6f}', flush=True)
print('lengths', {e: round(v, 4) for e, v in zip(E, l) if v > 1e-6})
with open('results.log', 'a') as f:
    f.write(f'petersen_hub k={k} seed={seed} n={n} gap {g:.6f}\n')
if g > 4 / 3 + 1e-6:
    d, _ = core.closure(n, E, l); ev.save_candidate(d, f'petersen_hub_{k}_{seed}')
