"""Clean-1/3 certificate for cubic rigid templates: find distribution over perfect matchings N with
P(e in N) <= 1/3 for arms, >= 1/3 for F-edges, and Q u M connected (Q = E - N) for every N in support.
If max clean mass == 1  => gap <= 4/3 for ALL lengths (certificate)."""
import sys, json, time
import numpy as np
from scipy.optimize import linprog
sys.path.insert(0, '/home/fluxx/Workspace/4-3-conj/engine')
from rigid import _components
def pms(n, E):
    adj = [[] for _ in range(n)]
    for i, (a, b) in enumerate(E): adj[a].append((b, i)); adj[b].append((a, i))
    out = []; used = [False] * n; cur = []
    def rec():
        v = next((i for i in range(n) if not used[i]), None)
        if v is None: out.append(list(cur)); return
        used[v] = True
        for (u, ei) in adj[v]:
            if not used[u]:
                used[u] = True; cur.append(ei); rec(); cur.pop(); used[u] = False
        used[v] = False
    rec(); return out
def clean_mass(n, E, M):
    M = set(M); P = pms(n, E); m = len(E)
    clean = []
    for N in P:
        Ns = set(N)
        pairs = [E[i] for i in range(m) if i not in Ns or i in M]
        clean.append(len(_components(n, pairs)) == 1)
    A = np.zeros((m, len(P)))
    for j, N in enumerate(P):
        A[N, j] = 1
    # rows: arms: A x <= 1/3 ; F: -A x <= -1/3
    sign = np.array([1.0 if i in M else -1.0 for i in range(m)])
    Aub = A * sign[:, None]; bub = sign / 3.0
    c = -np.array(clean, float)
    res = linprog(c, A_ub=Aub, b_ub=bub, A_eq=np.ones((1, len(P))), b_eq=[1.0], bounds=(0, None), method='highs')
    return (-res.fun if res.status == 0 else None), len(P), sum(clean)
if __name__ == '__main__':
    path = sys.argv[1]
    lo = int(sys.argv[2]) if len(sys.argv) > 2 else 0; hi = int(sys.argv[3]) if len(sys.argv) > 3 else 10**9
    t0 = time.time(); bad = []
    for k, line in enumerate(open(path)):
        if line.startswith('#') or k < lo or k >= hi: continue
        n0, es, ms = [p.strip() for p in line.split(';')]
        E = [tuple(map(int, e.split('-'))) for e in es.split()]
        M = list(map(int, ms.split()))
        cm, np_, nc = clean_mass(int(n0), E, M)
        if cm is None or cm < 1 - 1e-9: bad.append((k, cm, np_, nc))
    print('non-certified:', len(bad), bad[:20], f'{time.time()-t0:.1f}s')
