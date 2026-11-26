"""Strength (Goemans) of bipartition inequalities (Boyd-Cunningham 1991), see lit/bipartition.md.

Cut form (CEG 2010 eq. 3):  sum_i x(d(H_i)) + sum_j beta_j x(d(T_j)) >= h + sum_i h_i + 2 sum_j beta_j,
beta_j = 1 (nondegenerate tooth) or d_j/(d_j-1) (degenerate tooth: contained in union of handles).

A configuration is primitive (one vertex per atom; cloning never changes OPT/SEP and can only
lower the TT strength, see md). It is given by
  teeth : list of (S, deg) with S a tuple of handle indices met by the tooth, deg in {0,1}
  hext  : tuple of handles that get a handle-only vertex H_i \\ U T
  out   : 1 if there is a vertex outside all handles and teeth
Strength = OPT(a_TT) / SEP(a_TT)  (exact OPT via C Held-Karp for search; gate/verify.held_karp
for re-verification with --verify).

Usage:  python bipartition.py scan H NMAX [--extras]      (H = number of handles)
        python bipartition.py one '<json config>' [--verify]
"""
import itertools
import json
import sys
import time
from fractions import Fraction
from math import gcd, lcm

import numpy as np

sys.path.insert(0, '/home/fluxx/Workspace/4-3-conj/engine')
sys.path.insert(0, '/home/fluxx/Workspace/4-3-conj/gate')
import core  # noqa: E402


def build(h, teeth, hext=(), out=0):
    """Return (atoms, sets) where atoms is a list of vertex labels and sets is a list of
    (weight Fraction, set of vertex indices, kind)."""
    atoms = []
    H = [set() for _ in range(h)]
    T = []
    for j, (S, deg) in enumerate(teeth):
        Tj = set()
        for i in S:
            v = len(atoms)
            atoms.append(('cell', i, j))
            H[i].add(v)
            Tj.add(v)
        if not deg:
            v = len(atoms)
            atoms.append(('tip', j))
            Tj.add(v)
        T.append(Tj)
    for i in hext:
        v = len(atoms)
        atoms.append(('hon', i))
        H[i].add(v)
    if out:
        atoms.append(('out',))
    sets = [(Fraction(1), H[i], 'H') for i in range(h)]
    for j, (S, deg) in enumerate(teeth):
        d = len(S)
        beta = Fraction(d, d - 1) if deg else Fraction(1)
        sets.append((beta, T[j], 'T'))
    return atoms, sets


def rhs_formula(h, teeth):
    hi = [0] * h
    beta_sum = Fraction(0)
    for S, deg in teeth:
        for i in S:
            hi[i] += 1
        d = len(S)
        beta_sum += Fraction(d, d - 1) if deg else 1
    return h + sum(hi) + 2 * beta_sum


def cost(n, sets):
    a = [[Fraction(0)] * n for _ in range(n)]
    for w, S, _ in sets:
        for u in range(n):
            for v in range(u + 1, n):
                if (u in S) != (v in S):
                    a[u][v] += w
                    a[v][u] += w
    return a


def is_metric(a):
    n = len(a)
    for i in range(n):
        for j in range(n):
            if a[i][j] < 0:
                return False
            for k in range(n):
                if a[i][k] > a[i][j] + a[j][k]:
                    return False
    return True


def tighten(a, b):
    n = len(a)
    lam = []
    for v in range(n):
        m = min(a[i][v] + a[v][k] - a[i][k] for i in range(n) for k in range(n)
                if len({i, k, v}) == 3)
        lam.append(-m / 2)
    a2 = [[(a[i][j] + lam[i] + lam[j]) if i != j else Fraction(0) for j in range(n)] for i in range(n)]
    return a2, b + 2 * sum(lam), lam


def to_int(a):
    L = 1
    for row in a:
        for x in row:
            L = lcm(L, x.denominator)
    return [[int(x * L) for x in row] for row in a], L


def degenerate_cut(h, teeth, atoms):
    """Cunningham-Wang Thm 3.1 necessary facet condition: True if a degenerate cut exists."""
    n = len(atoms)
    par = list(range(n))

    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    groups = {}
    for v, at in enumerate(atoms):
        if at[0] == 'cell':
            groups.setdefault(('H', at[1]), []).append(v)
            if not teeth[at[2]][1]:
                groups.setdefault(('T', at[2]), []).append(v)
        elif at[0] == 'tip':
            groups.setdefault(('T', at[1]), []).append(v)
        elif at[0] == 'hon':
            groups.setdefault(('H', at[1]), []).append(v)
    for g in groups.values():
        for v in g[1:]:
            par[f(v)] = f(g[0])
    roots = {f(v) for v, at in enumerate(atoms) if at[0] != 'out'}
    return len(roots) >= 2


def evaluate(h, teeth, hext=(), out=0, exact_verify=False):
    atoms, sets = build(h, teeth, hext, out)
    n = len(atoms)
    a = cost(n, sets)
    b = rhs_formula(h, teeth)
    metric = is_metric(a)
    assert metric, "cut-sum cost must be metric"
    a2, b2, lam = tighten(a, b)
    assert is_metric(a2)
    ai, L = to_int(a2)
    araw, Lr = to_int(a)
    opt_raw = Fraction(core.tsp_int(np.array(araw, dtype=np.int64))[0], Lr)
    opt = Fraction(core.tsp_int(np.array(ai, dtype=np.int64))[0], L)
    if exact_verify:
        import verify
        o2, _ = verify.held_karp(n, ai)
        assert Fraction(o2, L) == opt, (o2, opt)
    sepv, _ = core.sep(np.array([[float(x) for x in r] for r in a2]))
    sepraw, _ = core.sep(np.array([[float(x) for x in r] for r in a]))
    return dict(n=n, rhs=str(b), opt_raw=str(opt_raw), valid=opt_raw >= b, tight=opt_raw == b,
                rhs_tt=str(b2), opt_tt=str(opt), sep_tt=sepv, strength=float(opt) / sepv,
                strength_raw=float(opt_raw) / sepraw, nlam=sum(1 for x in lam if x != 0),
                degcut=degenerate_cut(h, teeth, atoms))


# ---------------------------------------------------------------- enumeration
def tooth_types(h):
    ts = []
    for r in range(1, h + 1):
        for S in itertools.combinations(range(h), r):
            ts.append((S, 0))
            if r >= 2:
                ts.append((S, 1))
    return ts


def size(tt):
    return len(tt[0]) + (1 - tt[1])


def canon(h, teeth):
    best = None
    for p in itertools.permutations(range(h)):
        key = tuple(sorted((tuple(sorted(p[i] for i in S)), d) for S, d in teeth))
        if best is None or key < best:
            best = key
    return best


def connected(h, teeth):
    par = list(range(h))

    def f(x):
        while par[x] != x:
            x = par[x]
        return x
    for S, _ in teeth:
        for i in S[1:]:
            par[f(i)] = f(S[0])
    return len({f(i) for i in range(h)}) == 1


def configs(h, budget):
    types = tooth_types(h)
    seen = set()
    out = []

    def rec(start, cur, used):
        deg = [0] * h
        for S, _ in cur:
            for i in S:
                deg[i] += 1
        if cur and all(d >= 3 and d % 2 == 1 for d in deg) and connected(h, cur):
            c = canon(h, cur)
            if c not in seen:
                seen.add(c)
                out.append(list(c))
        for k in range(start, len(types)):
            s = size(types[k])
            if used + s <= budget:
                rec(k, cur + [types[k]], used + s)
    rec(0, [], 0)
    return out


def scan(h, nmax, extras=False):
    cfgs = configs(h, nmax)
    print(f"# h={h} nmax={nmax}: {len(cfgs)} configs", flush=True)
    res = []
    t0 = time.time()
    for c in cfgs:
        variants = [((), 0)]
        if extras:
            n0 = sum(size(t) for t in c)
            variants = [(he, o) for r in range(h + 1) for he in itertools.combinations(range(h), r)
                        for o in (0, 1) if n0 + r + o <= nmax]
        for he, o in variants:
            r = evaluate(h, c, he, o)
            r.update(teeth=c, hext=he, out=o)
            res.append(r)
    res.sort(key=lambda r: -r['strength'])
    print(f"# done in {time.time()-t0:.0f}s; {len(res)} instances", flush=True)
    for r in res[:15]:
        print(json.dumps({k: (v if not isinstance(v, (np.floating,)) else float(v)) for k, v in r.items()}))
    # Lemma 2 of lit/bipartition.md: SEP >= rhs - h for every instance (lambda = 0 always)
    viol = [r for r in res if r['sep_tt'] < float(Fraction(r['rhs'])) - h - 1e-6 or r['nlam']]
    eq = sum(abs(r['sep_tt'] - (float(Fraction(r['rhs'])) - h)) < 1e-6 for r in res)
    print(f"# Lemma2 violations: {len(viol)}; SEP == rhs-h in {eq}/{len(res)}")
    tight = [r for r in res if r['tight']]
    if tight:
        print(f"# max strength over tight instances: {max(r['strength'] for r in tight):.6f}")
    bad = [r for r in res if not r['valid']]
    print(f"# invalid (OPT<rhs): {len(bad)}; tight: {sum(r['tight'] for r in res)}")
    fac = [r for r in res if not r['degcut'] and r['tight']]
    if fac:
        print("# best tight & no degenerate cut:", json.dumps(fac[0], default=str))
    over = [r for r in res if r['strength'] > 4 / 3 + 1e-9]
    if over:
        print("!!!!!!!! STRENGTH > 4/3 FOUND !!!!!!!!")
        for r in over:
            print(json.dumps(r, default=str))
    return res


if __name__ == '__main__':
    if sys.argv[1] == 'scan':
        scan(int(sys.argv[2]), int(sys.argv[3]), '--extras' in sys.argv)
    elif sys.argv[1] == 'one':
        cfg = json.loads(sys.argv[2])
        r = evaluate(cfg['h'], [(tuple(S), d) for S, d in cfg['teeth']], tuple(cfg.get('hext', ())),
                     cfg.get('out', 0), exact_verify='--verify' in sys.argv)
        print(json.dumps(r, default=str))
