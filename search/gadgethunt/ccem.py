"""CORNER cross-entropy search (m = 14..18): SEP vertices of K_m with forced x_01 = 1 (s,t = 0,1).
Seeds (mean objective mu = -2 * seed point, random relabelling with an x=1 edge on (0,1)):
  'prism'  : Benoit-Boyd 3-path prism on m vertices (s-t = an arm edge => gadget = antipodal 2-arm cycle family)
  'corner' : corner gadgets (P reaches 1.5L at T >= L) read from a corner list file (json lines: n,E,x,k)
Score of a gadget (s,t)=(0,1):  cTf = max_l  T/L + 8 min(0, P/L - 1.5)  with uniform floor l >= 0.1*uniform
(the corner objective made non-flat), minus 0.3 if not primitive, minus 0.3 * (#x=1-path degree-2 vertices)/m.
Exact checks on every new vertex: law2p = max (2P+T)/L; if Pmax >= 1.5: cT, cT2 = max T, T2 s.t. P >= 1.5.
usage: ccem.py m iters batch seed out_prefix seedmode(prism|corner|mix) [corner_file]"""
import os
import sys
import json
import time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import glaw  # noqa: E402
from util import is_primitive, sep_vertex, interior_mask  # noqa: E402
SCORE = os.environ.get('SCORE', 'corner')
IP0, ISH = float(os.environ.get('IP0', '1.25')), float(os.environ.get('ISH', '0.1'))
from scan import save_candidate  # noqa: E402

m, iters, batch, seed, outp = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
mode = sys.argv[6] if len(sys.argv) > 6 else 'prism'
cfile = sys.argv[7] if len(sys.argv) > 7 else None
rng = np.random.default_rng(seed)
iu = np.triu_indices(m, 1)
ne = len(iu[0])
eid = {(int(a), int(b)): k for k, (a, b) in enumerate(zip(*iu))}
seen = {}
log = open(outp + '.log', 'a')
corner_pool = []
SD0 = float(os.environ.get("SD0", "0.35"))
if cfile:
    corner_pool = [json.loads(l) for l in open(cfile)]


def P(*a):
    s = ' '.join(str(v) for v in a)
    print(s, flush=True); log.write(s + '\n'); log.flush()


def prism_point(mm):
    a = 2 + rng.integers(0, max(1, (mm - 6) // 2))
    rest = mm - 6
    lens = rng.multinomial(rest, [1 / 3] * 3)
    E, x = [], []
    for T in ((0, 1, 2), (3, 4, 5)):
        for i in range(3):
            E.append((T[i], T[(i + 1) % 3])); x.append(0.5)
    nxt = 6
    for i in range(3):
        prev = i
        for _ in range(lens[i]):
            E.append((prev, nxt)); x.append(1.0); prev = nxt; nxt += 1
        E.append((prev, 3 + i)); x.append(1.0)
    return mm, E, x, None


def embed(n0, E, x, k=None):
    """seed point with n0 <= m vertices; k = index of the x=1 edge to put on (0,1)"""
    mu = np.zeros(ne)
    ms = [i for i, v in enumerate(x) if v == 1]
    if k is None:
        k = ms[rng.integers(len(ms))]
    a0, b0 = E[k]
    if rng.random() < 0.5:
        a0, b0 = b0, a0
    rest = [v for v in rng.permutation(n0) if v not in (a0, b0)]
    perm = {a0: 0, b0: 1}
    slots = list(rng.permutation(np.arange(2, m)))
    for v in rest:
        perm[v] = int(slots.pop())
    for (a, b), v in zip(E, x):
        a, b = sorted((perm[a], perm[b]))
        mu[eid[(a, b)]] = -2 * v
    return mu


def seed_mean():
    mo = mode if mode != 'mix' else ('prism' if (not corner_pool or rng.random() < 0.4) else 'corner')
    if mo == 'corner' and corner_pool:
        d = corner_pool[rng.integers(len(corner_pool))]
        if d['n'] <= m:
            return embed(d['n'], [tuple(e) for e in d['E']], d['x'], d['k'])
    return embed(*prism_point(m))


def evaluate(w):
    C = np.zeros((m, m))
    C[iu] = w - w.min() + 0.05
    C[0, 1] = -5.0
    C = C + C.T
    E, x = sep_vertex(C)
    key = (tuple(E), tuple(round(v, 6) for v in x))
    if key in seen:
        return seen[key]
    if (0, 1) not in E or all(v > 1 - 1e-7 for v in x):
        seen[key] = (-9.0, 0.0, E, x, None); return seen[key]
    ones = [k for k, v in enumerate(x) if v > 1 - 1e-7]
    deg1 = np.zeros(m, int)
    for k in ones:
        deg1[E[k][0]] += 1; deg1[E[k][1]] += 1
    nsub = int((deg1 == 2).sum())
    prim = is_primitive(m, E, x)
    k01 = E.index((0, 1))
    g = glaw.gadget_from_sep(m, E, x, k01)
    law = g.maximize(a=(2, 1, 0))
    if law[0] > 4 + 1e-6:
        P(f"!!! LAW2P VIOLATION {law[0]} ub {law[1]}")
        save_candidate(f"ccem_m{m}_s{seed}_{len(seen)}", g, law[2], law[0])
    pm = g.maximize(a=(1, 0, 0))[0]
    info = {'law2p': law[0], 'Pmax': pm, 'prim': prim, 'nsub': nsub}
    if pm >= 1.5 - 1e-9:
        for q, a in (('cT', (0, 1, 0)), ('cT2', (0, 0, 1))):
            r = g.maximize(a=a, b=(1, 0, 0), beta=1.5, mu=20.0)
            info[q] = r[0]
            if r[0] > 1 + 1e-6:
                P(f"!!! CORNER {q} {r[0]} ub {r[1]} vals {r[3]}")
                save_candidate(f"ccem_corner_m{m}_s{seed}_{len(seen)}", g, r[2], r[0])
    if SCORE == 'interior':
        msk = interior_mask(g)
        if msk.sum() == 0:
            ctf = -5.0
        else:
            r = g.maximize(a=(2, 1, 0), b=(1, 0, 0), beta=IP0, mu=20.0, share=ISH, share_mask=msk)
            ctf = r[0]
            if r[0] > 4 + 1e-6:
                P(f"!!! INTERIOR LAW VIOLATION {r[0]} ub {r[1]}")
                save_candidate(f"ccem_int_m{m}_s{seed}_{len(seen)}", g, r[2], r[0])
    else:
        ctf = g.maximize(a=(0, 1, 0), b=(1, 0, 0), beta=1.5, mu=8.0, floor=0.1)[0]
    info['cTf'] = ctf
    sc = ctf - (0 if prim else 0.3) - 0.3 * nsub / m
    seen[key] = (sc, law[0], E, x, info)
    return seen[key]


P(f"start m={m} batch={batch} seed={seed} mode={mode} pool={len(corner_pool)} score={SCORE} {IP0} {ISH}")
mu = seed_mean()
sd = np.full(ne, SD0)
best = -99
stall = 0
nseen_prev = 0
stats = {'corner': 0, 'max_cT': 0, 'max_cT2': 0, 'max_law': 0, 'max_Pmax': 0}
for it in range(iters):
    t0 = time.time()
    W = mu + sd * rng.standard_normal((batch, ne))
    res = []
    for w in W:
        try:
            sc, law, E, x, info = evaluate(w)
        except Exception as ex:  # noqa: BLE001
            sc, law, E, x, info = -9.0, 0.0, [], [], {'err': str(ex)}
        res.append(sc)
        if isinstance(info, dict) and 'law2p' in info:
            stats['max_law'] = max(stats['max_law'], info['law2p'])
            stats['max_Pmax'] = max(stats['max_Pmax'], info['Pmax'])
            if 'cT' in info:
                stats['max_cT'] = max(stats['max_cT'], info['cT']); stats['max_cT2'] = max(stats['max_cT2'], info['cT2'])
        if sc > best + 1e-9:
            best = sc
            json.dump({'m': m, 'E': E, 'x': x, 'score': sc, 'info': info}, open(outp + '_best.json', 'w'))
    res = np.array(res)
    k = max(2, batch // 5)
    el = W[np.argsort(-res)[:k]]
    mu = 0.7 * mu + 0.3 * el.mean(0)
    sd = np.maximum(0.7 * sd + 0.3 * el.std(0), 0.15)
    stall = stall + 1 if (res.max() < best - 1e-6 or len(seen) - nseen_prev < 3) else 0
    nseen_prev = len(seen)
    ncorner = sum(1 for v in seen.values() if isinstance(v[4], dict) and 'cT' in v[4])
    P(f"it {it} best {best:.5f} batch-max {res.max():.5f} mean {res.mean():.3f} uniq {len(seen)} corner {ncorner} "
      f"maxlaw {stats['max_law']:.6f} maxPmax {stats['max_Pmax']:.4f} maxcT {stats['max_cT']:.6f} "
      f"maxcT2 {stats['max_cT2']:.6f} {time.time()-t0:.0f}s")
    if stall >= 8:
        mu = seed_mean(); sd = np.full(ne, SD0); stall = 0
        P("restart")
