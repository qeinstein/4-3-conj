#!/usr/bin/env python3
"""Seed LP for 4-terminal children (HEURISTIC per-child accounting; float search).
For a child (x on S, terminals t0..t3) and lengths l on child edges, b on boundary edges:
  pattern (O, A): O = odd terminals, A ⊇ O active terminals (boundary edge used >= 1 time).
  f(O,A)(l) = min internal multigraph (child-support shortest-path metric), odd set O, every component meets A.
  charge(O,A) = b * s/2 with s = |O| + 2|A\\O|  (each boundary edge is shared by two children),
  except the single-terminal detour (O = {}, |A| = 1) which is charged 2b (leaf charging, as in map.md).
seed ratio = max_{l,b>=0, x.l + b = 1} min_{(O,A)} f(O,A) + charge(O,A).
Pair passes: O = A = {a,b} (charge b).  map.md law: ratio > 4/3 <=> 2r + m > 4 (for charges b / 2b)."""
import ctypes
import itertools
import json
import os
import sys
from fractions import Fraction

import numpy as np
from scipy.optimize import linprog

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "engine"))
import core  # noqa: E402

_lib = ctypes.CDLL(os.path.join(HERE, "libpatterns.so"))
_lib.eval_patterns.restype = ctypes.c_int
P64 = ctypes.POINTER(ctypes.c_int64)
PI = ctypes.POINTER(ctypes.c_int)
_lib.eval_patterns.argtypes = [ctypes.c_int, P64, PI, ctypes.c_int, PI, PI, P64, PI, PI]
SCALE = 10 ** 7

PATTERNS = []
for O in range(16):
    if bin(O).count("1") % 2:
        continue
    for A in range(1, 16):
        if A & O == O:
            PATTERNS.append((O, A))


def charge(O, A):
    no = bin(O).count("1")
    na = bin(A).count("1")
    if no == 0 and na == 1:
        return 2.0
    return (no + 2 * (na - no)) / 2.0


CHG = np.array([charge(O, A) for O, A in PATTERNS])
IS_PAIR = np.array([(O == A and bin(O).count("1") == 2) for O, A in PATTERNS])


def eval_all(m, E, l, terms, pats=PATTERNS):
    d, pred = core.closure(m, E, l)
    ci = np.ascontiguousarray(np.rint(d * SCALE).astype(np.int64))
    np_ = len(pats)
    Om = (ctypes.c_int * np_)(*[p[0] for p in pats])
    Am = (ctypes.c_int * np_)(*[p[1] for p in pats])
    tm = (ctypes.c_int * 4)(*terms)
    val = np.zeros(np_, dtype=np.int64)
    pairs = np.zeros(np_ * 4 * m, dtype=np.int32)
    npairs = np.zeros(np_, dtype=np.int32)
    rc = _lib.eval_patterns(m, ci.ctypes.data_as(P64), tm, np_, Om, Am, val.ctypes.data_as(P64),
                            pairs.ctypes.data_as(PI), npairs.ctypes.data_as(PI))
    if rc:
        raise MemoryError
    eid = {}
    for k, (u, v) in enumerate(E):
        eid[(u, v)] = k
        eid[(v, u)] = k
    rows = np.zeros((np_, len(E)))
    for p in range(np_):
        pp = pairs[p * 4 * m:(p * 4 + 4) * m]
        for k in range(npairs[p]):
            a, b = int(pp[2 * k]), int(pp[2 * k + 1])
            for (s, t) in core.path_edges(pred, a, b):
                rows[p, eid[(s, t)]] += 1
    vals = rows @ l
    return vals, rows


def seed_lp(m, E, x, terms, max_iter=500, tol=1e-8, verbose=False, chg=CHG, keep=None):
    """keep: if given, list of pattern indices allowed (adversarial variant: only one pair pass)."""
    keep = list(range(len(PATTERNS))) if keep is None else keep
    ne = len(E)
    x = np.asarray(x, float)
    l = np.ones(ne) / (x.sum() + 1)
    bb = 1.0 / (x.sum() + 1)
    A, kinds = [], []
    best = (0.0, None, None)
    ub = np.inf
    for it in range(max_iter):
        vals, rows = eval_all(m, E, l, terms)
        tot = vals + chg * bb
        v = tot[keep].min()
        if v > best[0]:
            best = (v, l.copy(), bb)
        for p in keep:
            A.append(np.r_[-rows[p], -chg[p], 1.0])
        Aub = np.array(A)
        res = linprog(np.r_[np.zeros(ne + 1), -1.0], A_ub=Aub, b_ub=np.zeros(len(A)),
                      A_eq=np.r_[x, 1.0, 0.0][None, :], b_eq=[1.0],
                      bounds=[(0, None)] * (ne + 1) + [(None, None)], method="highs")
        ub = -res.fun
        l, bb = res.x[:ne], res.x[ne]
        if verbose:
            print(it, best[0], ub)
        if ub - best[0] < tol:
            break
    return best[0], ub, best[1], best[2]


def summarize(m, E, x, terms, l, bb):
    vals, _ = eval_all(m, E, l, terms)
    L = float(np.asarray(x, float) @ l)
    out = {}
    for (O, A), v in zip(PATTERNS, vals):
        out[f"{O},{A}"] = v
    pairs = [v for (O, A), v in zip(PATTERNS, vals) if O == A and bin(O).count("1") == 2]
    others = [(v, c) for (O, A), v, c in zip(PATTERNS, vals, CHG) if not (O == A and bin(O).count("1") == 2)]
    r = min(pairs)
    m2 = min(v for v, c in others if c == 2.0)
    return dict(L=L, r=r / L if L > 0 else None, mm=m2 / L if L > 0 else None,
                pairs=[p / L for p in pairs] if L > 0 else None)


def main():
    kids = json.load(open(os.path.join(HERE, "out", "children.json")))
    lo, hi = int(sys.argv[1]), int(sys.argv[2])
    outp = os.path.join(HERE, "out", f"seed_{lo}_{hi}.jsonl")
    done = set()
    if os.path.exists(outp):
        for line in open(outp):
            done.add(json.loads(line)["i"])
    with open(outp, "a") as fo:
        for i in range(lo, min(hi, len(kids))):
            if i in done:
                continue
            c = kids[i]
            x = [float(Fraction(s)) for s in c["x"]]
            lb, ub, l, bb = seed_lp(c["m"], [tuple(e) for e in c["E"]], x, c["terms"])
            s = summarize(c["m"], [tuple(e) for e in c["E"]], x, c["terms"], l, bb)
            rec = dict(i=i, src=c["src"], m=c["m"], lb=lb, ub=ub, l=[round(float(t), 9) for t in l], b=bb, **s)
            fo.write(json.dumps(rec) + "\n")
            fo.flush()
            print(f"{i} m={c['m']} src={c['src']} ratio lb={lb:.6f} ub={ub:.6f} r={s['r']} m={s['mm']} b={bb:.4f}",
                  flush=True)


if __name__ == "__main__":
    main()
