"""Shared helpers for the absurd-B (exotic LP point) experiments."""
import os
import sys
import json
import time
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, '..', '..')
sys.path.insert(0, os.path.join(ROOT, 'engine'))
import numpy as np  # noqa: E402
import core  # noqa: E402
import rigid  # noqa: E402


def check_sep(n, E, x, tol=1e-9):
    """returns (ok, min_cut_value, max_degree_violation)"""
    deg = np.zeros(n)
    X = np.zeros((n, n))
    for (a, b), v in zip(E, x):
        deg[a] += v
        deg[b] += v
        X[a, b] += v
        X[b, a] += v
    dv = float(np.abs(deg - 2).max())
    mc, _ = core.mincut_float(n, X)
    ok = dv < 1e-7 and mc >= 2 - 1e-7 and all(-tol <= v <= 1 + tol for v in x)
    return ok, mc, dv


def vertex_rank(n, E, x, max_cuts=4000):
    """rank of tight constraints (degree, x_e = 1, tight cuts found by enumeration if n <= 22) vs |E|.
    For n > 22 only uses cuts from a heuristic family (contiguous unions); returns (rank, |E|)."""
    m = len(E)
    rows = []
    for v in range(n):
        r = np.zeros(m)
        for i, (a, b) in enumerate(E):
            if a == v or b == v:
                r[i] = 1
        rows.append(r)
    for i, v in enumerate(x):
        if v > 1 - 1e-9:
            r = np.zeros(m)
            r[i] = 1
            rows.append(r)
    if n <= 22:
        import itertools
        Ea = np.array(E)
        xa = np.array(x)
        cnt = 0
        for mask in range(1, 1 << (n - 1)):
            ins = np.array([(mask >> v) & 1 for v in range(n)], bool)
            cr = ins[Ea[:, 0]] != ins[Ea[:, 1]]
            if abs(xa[cr].sum() - 2) < 1e-9:
                rows.append(cr.astype(float))
                cnt += 1
                if cnt > max_cuts:
                    break
    A = np.array(rows)
    return int(np.linalg.matrix_rank(A, tol=1e-8)), m


def rigid_gap(n, E, x, s=0.0, max_iter=400, rig=None):
    if rig is None:
        rig = {k for k, v in enumerate(x) if v > 1 - 1e-9}
    t = rigid.Template(n, E, x, rig)
    lb, ub, ln = t.gap(max_iter=max_iter, min_frac_share=s)
    return lb, ub, ln


def frac_str(v, dmax=60):
    return str(Fraction(v).limit_denominator(dmax))


def save_candidate(name, n, E, x, rig, ln, gap, ub, extra=None):
    d = {"n": n, "E": [list(e) for e in E], "x": list(map(float, x)), "rigid": sorted(rig),
         "lengths": list(map(float, ln)), "gap": gap, "ub": ub}
    if extra:
        d.update(extra)
    p = os.path.join(ROOT, 'best_instances', f'candidate_B_{name}.json')
    json.dump(d, open(p, 'w'))
    return p


def report(tag, n, E, x, svals=(0.0, 0.3), out=None, max_iter=400):
    ok, mc, dv = check_sep(n, E, x)
    res = {"tag": tag, "n": n, "m": len(E), "sep_ok": ok, "mincut": mc}
    if not ok:
        line = f"{tag}: NOT SEP (mincut {mc:.4f}, degviol {dv:.2e})"
        print(line, flush=True)
        if out:
            out.write(line + "\n"); out.flush()
        return res
    rig = {k for k, v in enumerate(x) if v > 1 - 1e-9}
    for s in svals:
        t0 = time.time()
        try:
            lb, ub, ln = rigid_gap(n, E, x, s=s, max_iter=max_iter, rig=rig)
        except Exception as ex:  # noqa: BLE001
            lb, ub, ln = float('nan'), float('nan'), None
            print("  err", ex)
        res[f"s{s}"] = (lb, ub)
        line = f"{tag}: n={n} |E|={len(E)} arms={len(rig)} s={s}: gap {lb:.6f} ub {ub:.6f} ({time.time()-t0:.0f}s)"
        print(line, flush=True)
        if out:
            out.write(line + "\n"); out.flush()
        if lb > 4 / 3 + 1e-6 and ub - lb < 1e-6:
            p = save_candidate(tag.replace(' ', '_'), n, E, x, rig, ln, lb, ub, {"s": s})
            print("!!! ABOVE 4/3 saved", p, flush=True)
    return res
