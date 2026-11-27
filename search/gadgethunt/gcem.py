"""Cross-entropy search over SEP vertices of K_m for 2-terminal law violators (rigid arms).
Sample objective w ~ N(mu, sd); x = SEP vertex minimising w (optionally c_01 = -big forces s-t = 0-1 to x=1);
for each x=1 edge (s,t) (at most MAXE): gadget = x minus st, other x=1 edges rigid.
Exact check: law2p = max_l (2P+T)/L (>4 = violation; law2 <= law2p so law2p suffices for detection).
Steering score: f25 = max (2P+T)/L over l with a uniform floor (l >= 0.25 * uniform), - 0.3 if not primitive,
- 0.1 * (# degree-2 x=1-path vertices)/m (subdivided arms are not structure).
Seeding: mu = -2 * (seed point on K_m) from a template list (cubic half-integral, x=1 perfect matching).
usage: gcem.py m iters batch seed out_prefix [template_file|none] [force01 0/1]"""
import os
import sys
import json
import time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import glaw  # noqa: E402
from util import is_primitive, sep_vertex, read_templates  # noqa: E402
from scan import save_candidate  # noqa: E402

m, iters, batch, seed, outp = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
tfile = sys.argv[6] if len(sys.argv) > 6 else 'none'
force = int(sys.argv[7]) if len(sys.argv) > 7 else 1
MAXE = 6
rng = np.random.default_rng(seed)
iu = np.triu_indices(m, 1)
ne = len(iu[0])
eid = {(int(a), int(b)): k for k, (a, b) in enumerate(zip(*iu))}
seen = {}
log = open(outp + '.log', 'a')


def P(*a):
    s = ' '.join(str(v) for v in a)
    print(s, flush=True); log.write(s + '\n'); log.flush()


def seed_mean():
    mu = np.zeros(ne)
    if tfile == 'none':
        return mu
    T = [t for t in read_templates(tfile) if t[0] == m]
    prim = [t for t in T if is_primitive(*t)]
    n0, E, x = prim[rng.integers(len(prim))]
    ms = [i for i, v in enumerate(x) if v == 1]
    a0, b0 = E[ms[rng.integers(len(ms))]]
    rest = [v for v in rng.permutation(m) if v not in (a0, b0)]
    perm = np.zeros(m, int)
    perm[a0], perm[b0] = 0, 1
    for i, v in enumerate(rest):
        perm[v] = i + 2
    for (a, b), v in zip(E, x):
        a, b = sorted((int(perm[a]), int(perm[b])))
        mu[eid[(a, b)]] = -2 * v
    return mu


def evaluate(w):
    C = np.zeros((m, m))
    C[iu] = w - w.min() + 0.05
    if force:
        C[0, 1] = -5.0
    C = C + C.T
    E, x = sep_vertex(C)
    key = (tuple(E), tuple(round(v, 6) for v in x))
    if key in seen:
        return seen[key]
    ones = [k for k, v in enumerate(x) if v > 1 - 1e-7]
    if len(ones) == len(E):
        seen[key] = (0.0, 0.0, E, x, None); return seen[key]
    deg1 = np.zeros(m, int)
    for k in ones:
        deg1[E[k][0]] += 1; deg1[E[k][1]] += 1
    nsub = int((deg1 == 2).sum())
    prim = is_primitive(m, E, x)
    cand = ones
    if force and (0, 1) in E:
        k01 = E.index((0, 1))
        cand = [k01] + [k for k in ones if k != k01]
    cand = cand[:MAXE]
    best_f, best_law, info = 0.0, 0.0, None
    for k in cand:
        g = glaw.gadget_from_sep(m, E, x, k)
        lb, ub, l, _ = g.maximize(a=(2, 1, 0))
        if lb > 4 + 1e-6:
            P(f"!!! LAW2P VIOLATION {lb} ub {ub} edge {E[k]}")
            save_candidate(f"gcem_m{m}_s{seed}_{len(seen)}", g, l, lb)
        f25 = g.maximize(a=(2, 1, 0), floor=0.25)[0]
        if lb > best_law:
            best_law = lb
        if f25 > best_f:
            best_f, info = f25, E[k]
    sc = best_f - (0 if prim else 0.3) - 0.3 * nsub / m
    seen[key] = (sc, best_law, E, x, (info, prim, nsub, best_f))
    return seen[key]


mu = seed_mean()
sd = np.full(ne, 0.6 if tfile != 'none' else 1.0)
best = -1
P(f"start m={m} batch={batch} seed={seed} tfile={tfile} force={force}")
for it in range(iters):
    t0 = time.time()
    W = mu + sd * rng.standard_normal((batch, ne))
    res = []
    lawmax = 0
    for w in W:
        try:
            sc, law, E, x, info = evaluate(w)
        except Exception as ex:  # noqa: BLE001
            sc, law, E, x, info = 0.0, 0.0, [], [], str(ex)
        res.append(sc)
        lawmax = max(lawmax, law)
        if sc > best + 1e-9:
            best = sc
            json.dump({'m': m, 'E': E, 'x': x, 'score': sc, 'law2p': law, 'info': str(info)},
                      open(outp + '_best.json', 'w'))
    res = np.array(res)
    k = max(2, batch // 5)
    el = W[np.argsort(-res)[:k]]
    mu = 0.7 * mu + 0.3 * el.mean(0)
    sd = np.maximum(0.7 * sd + 0.3 * el.std(0), 0.08)
    P(f"it {it} best {best:.5f} batch-max {res.max():.5f} mean {res.mean():.4f} law2p-max {lawmax:.6f} "
      f"uniq {len(seen)} {time.time()-t0:.0f}s")
    if it % 15 == 14 and res.max() < best - 0.05:
        mu = seed_mean() if tfile != 'none' else mu   # restart around a fresh seed
