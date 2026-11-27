#!/usr/bin/env python3
"""Workstream 2B-1 & 2B-2: Validate libpath_hk.so and evaluate explicit non-half-integral
s-t path-LP chains WITH jumping edges crossing multiple narrow cuts (1 < x(delta(U)) < 2).
"""
import ctypes
import itertools
import json
import os
import random
import sys
import time
from fractions import Fraction

import numpy as np
from scipy.optimize import linprog

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'engine'))
sys.path.insert(0, os.path.join(ROOT, 'search', 'gadgethunt'))

import core  # noqa: E402
import glaw  # noqa: E402
import util  # noqa: E402

_lib = ctypes.CDLL(os.path.join(HERE, 'libpath_hk.so'))
_lib.path_hk.restype = ctypes.c_int64
_lib.path_hk.argtypes = [
    ctypes.c_int, ctypes.POINTER(ctypes.c_int64), ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_int)
]


def path_hk_int(cint, s, t):
    n = cint.shape[0]
    a = np.ascontiguousarray(cint, dtype=np.int64)
    path = (ctypes.c_int * n)()
    v = _lib.path_hk(n, a.ctypes.data_as(ctypes.POINTER(ctypes.c_int64)), int(s), int(t), path)
    if v < 0:
        raise MemoryError("path_hk alloc failed")
    return int(v), list(path)


def path_tsp(cmat, s, t, scale=10**6):
    c = np.asarray(cmat, dtype=float)
    ci = np.rint(c * scale).astype(np.int64)
    _, p = path_hk_int(ci, s, t)
    true = sum(c[p[i], p[i + 1]] for i in range(len(p) - 1))
    return true, p


def validate_path_hk():
    rng = random.Random(7)
    for n in range(5, 11):
        M = np.zeros((n, n), dtype=np.int64)
        for i in range(n):
            for j in range(i + 1, n):
                M[i, j] = M[j, i] = rng.randint(1, 50)
        s, t = 0, n - 1
        # Floyd-Warshall so metric
        for k in range(n):
            M = np.minimum(M, M[:, k:k + 1] + M[k:k + 1, :])
        v_hk, p_hk = path_hk_int(M, s, t)
        assert p_hk[0] == s and p_hk[-1] == t and sorted(p_hk) == list(range(n))
        c_chk = sum(int(M[p_hk[i], p_hk[i + 1]]) for i in range(n - 1))
        assert c_chk == v_hk

        if n <= 8:
            others = [v for v in range(n) if v not in (s, t)]
            best = 10**18
            for perm in itertools.permutations(others):
                seq = (s,) + perm + (t,)
                val = sum(int(M[seq[i], seq[i + 1]]) for i in range(n - 1))
                if val < best:
                    best = val
            assert best == v_hk, f"n={n}: brute={best} hk={v_hk}"
        else:
            # Dummy vertex reduction to core.tsp_int
            BIG = 10**6
            D = np.full((n + 1, n + 1), BIG, dtype=np.int64)
            D[:n, :n] = M
            D[n, n] = 0
            D[n, s] = D[s, n] = 0
            D[n, t] = D[t, n] = 0
            vt, _ = core.tsp_int(D)
            assert vt == v_hk, f"n={n}: dummy_tsp={vt} hk={v_hk}"
    print("[SELF-TEST OK] libpath_hk.so exact match vs brute-force & dummy-TSP on n=5..10.", flush=True)


def check_path_sep(n, E, xf, s, t):
    """Check exact path-LP feasibility (after adding (s,t) edge with weight 1)."""
    deg = [Fraction(0)] * n
    for (u, v), w in zip(E, xf):
        if w <= 0 or w > 1:
            return False, f"bad weight {w}"
        deg[u] += w
        deg[v] += w
    if deg[s] != 1 or deg[t] != 1:
        return False, f"deg(s,t)=({deg[s]},{deg[t]})"
    for v in range(n):
        if v not in (s, t) and deg[v] != 2:
            return False, f"deg({v})={deg[v]}"
    E2 = list(E) + [(min(s, t), max(s, t))]
    x2 = [float(w) for w in xf] + [1.0]
    W = np.zeros((n, n))
    for (u, v), w in zip(E2, x2):
        W[u, v] += w
        W[v, u] += w
    mc, _ = core.mincut_float(n, W)
    if mc < 2.0 - 1e-9:
        return False, f"mincut {mc:.6f}"
    return True, "ok"


def analyze_narrow_and_jumps(n, E, x, s, t, prefix_cuts=None):
    """Count strict narrow s-t cuts (1 < x(delta(U)) < 2) and edges jumping >=2 narrow cuts.
    For n <= 17 uses exact bitmask enumeration; otherwise evaluates candidate prefix cuts."""
    if n <= 17:
        others = [v for v in range(n) if v not in (s, t)]
        k = len(others)
        masks = np.arange(1 << k, dtype=np.int64)
        side = np.zeros((1 << k, n), dtype=bool)
        for i, v in enumerate(others):
            side[:, v] = (masks >> i) & 1
        side[:, s] = True
        val = np.zeros(1 << k)
        for (a, b), w in zip(E, x):
            val += w * (side[:, a] != side[:, b])
        idx = np.where((val > 1.0 + 1e-6) & (val < 2.0 - 1e-6))[0]
        cuts = []
        for ii in idx:
            U = {v for v in range(n) if side[ii, v]}
            cuts.append((len(U), float(val[ii]), U))
        cuts.sort(key=lambda c: c[0])
    else:
        cuts = []
        for U in (prefix_cuts or []):
            Uset = set(U)
            v = sum(w for (a, b), w in zip(E, x) if (a in Uset) != (b in Uset))
            if 1.0 + 1e-6 < v < 2.0 - 1e-6:
                cuts.append((len(Uset), float(v), Uset))
        cuts.sort(key=lambda c: c[0])

    # Verify nestedness and count jumping edges crossing >= 2 cuts
    jump_edges = 0
    max_cross = 0
    for (u, v), w in zip(E, x):
        cr = sum(1 for _, _, U in cuts if (u in U) != (v in U))
        if cr >= 2:
            jump_edges += 1
        if cr > max_cross:
            max_cross = cr
    cut_vals = [round(c[1], 4) for c in cuts]
    return len(cuts), jump_edges, max_cross, cut_vals


def nonrigid_p_gap(n, E, x, s, t, max_iter=250, tol=1e-6):
    """Exact max_{l >= 0, x.l = 1} P_HK(closure(G, l), s, t) for non-rigid path TSP."""
    m = len(E)
    xv = np.asarray(x, float)
    eid = {}
    for k, (u, v) in enumerate(E):
        eid[(u, v)] = eid[(v, u)] = k
    rows = []
    l = np.ones(m) / xv.sum()
    best_lb, l_best = 0.0, l.copy()
    alpha = 0.5
    l_eval = l
    ub = np.inf
    for it in range(max_iter):
        d, nxt = core.closure(n, E, l_eval)
        opt, path = path_tsp(d, s, t)
        row = np.zeros(m)
        for i in range(n - 1):
            for (p, q) in core.path_edges(nxt, path[i], path[i + 1]):
                row[eid[(p, q)]] += 1.0
        rows.append(row)
        if opt > best_lb:
            best_lb, l_best = opt, l_eval.copy()
        R = np.array(rows)
        Aub = np.hstack([-R, np.ones((len(rows), 1))])
        bub = np.zeros(len(rows))
        res = linprog(np.r_[np.zeros(m), -1.0], A_ub=Aub, b_ub=bub,
                      A_eq=np.hstack([xv, [0.0]])[None, :], b_eq=[1.0],
                      bounds=[(0, None)] * m + [(None, None)], method='highs')
        ub = -float(res.fun)
        l_lp = res.x[:m]
        if ub - best_lb < tol:
            break
        if len(rows) > 1 and row @ l_lp >= ub - 1e-9:
            alpha = min(1.0, alpha * 1.5 + 0.1)
        else:
            alpha = max(0.3, alpha * 0.9)
        l_eval = alpha * l_lp + (1.0 - alpha) * l_best
    return best_lb, ub, l_best


def build_j1_skip2(k, a, b):
    """Family J1: Double-track skip-2 ladder with k internal pairs (a0,b0)...(ak-1,bk-1),
    n = 2k + 2. For s=0, layers i=0..k-1 are vertices (1+2i, 2+2i), t=2k+1.
    Between layer i and i+1: top/bot edges of weight f, plus skip-2 jump edges (i -> i+2) of weight b.
    Set intra-layer edges so deg=2 everywhere!
    Check cut between layer i and i+1 (for interior i):
    edges leaving prefix <= i: 2 forward (weight f each -> 2f), plus skip-2 from i-1 to i+1 (weight b),
    plus skip-2 from i to i+2 (weight b) => total cut = 2f + 2b? No, make ONE track jump or opposite jump!
    Let's make top track forward f1, bottom track forward f2, diagonal skip-2 (top_i -> bot_{i+2}) weight b.
    And adjust start/end weights so deg(s)=deg(t)=1, deg(v)=2 everywhere, cut < 2!
    Concretely: set desired uniform cut C_narrow = 1 + eps in (1, 2):
    Let b in (0, 1/2) be skip-2 jump on top track (v_{i,0} -> v_{i+2,0} for i=0..k-3, plus s -> v_{1,0} and v_{k-2,0} -> t?
    No, simplest exact construction:
    Start from cycle/path decomposition or solve degree eqs!
    Let each layer i have 2 vertices A_i, B_i.
    Let:
      s--A_0: w_sA = p, s--B_0: w_sB = 1 - p
      A_i--A_{i+1}: fA, B_i--B_{i+1}: fB (i=0..k-2)
      Jump edges: A_i--B_{i+2}: b (for i=0..k-3), so middle layers lose (fA, fB, 2b) -> wait
      Interior vertex degree of A_i: gets fA (from left), fA (to right), b (to B_{i+2} if i<=k-3), and needs rung weight r_i = 2 - deg_inter(A_i).
      For middle layers i in 2..k-3:
        A_i has fA + fA + b + r = 2 => r = 2 - 2*fA - b.
        B_i has fB + fB + b + r = 2 => fB = fA! Wait: if only A->B jumps leave i and B->A don't, deg(A_i) gets outgoing b, deg(B_i) gets incoming b -> both get ONE b edge!
        EXACTLY SYMMETRIC!! Let's verify:
        Edges:
          - s--A_0: w = f + b, s--B_0: w = 1 - (f + b)  [wait: need sum=1!]
          - Rungs (A_i, B_i): r_i = 2 - deg_non_rung(A_i) (if identical for A_i and B_i!).
            Wait: check A_0: gets s--A_0 (p), A_0--A_1 (f), A_0--B_2 (b) => total p + f + b.
            Check B_0: gets s--B_0 (1-p), B_0--B_1 (f) => total 1 - p + f!
            For equal rung r_0 = 2 - (p+f+b) = 2 - (1-p+f) => p + b = 1 - p => p = (1 - b)/2!
            Then deg_non_rung(A_0) = deg_non_rung(B_0) = f + (1+b)/2!
            And r_0 = 2 - f - (1+b)/2 = (3 - 2f - b)/2! Need r_0 <= 1 => 2f + b >= 1!
          - Middle i = 1..k-2:
            Wait: i=1 has NO incoming jump from i-2, ONLY outgoing jump A_1--B_3 (if k>=4) and B_1 gets NO incoming jump! Wait:
            i=0 has outgoing jump A_0--B_2 (so A_0 gets +b, B_2 gets +b).
            i=1 has outgoing jump A_1--B_3 (A_1 gets +b, B_3 gets +b), and NO incoming jump -> B_1 would be missing b!
            Fix: add s--B_1 of weight b? Wait then s has 3 edges sum > 1. Or better:
            Have symmetric pair jumps A_0--B_1? Wait A_i--B_{i+2} on top AND add a compensating B_1--t? No, fix i=1 and i=k-2 by having B_1--B_2 weight f + b? No:
            EVEN SIMPLER: put TWO edges in the graph for the jump, or add a small gadget vertex, OR put A_i--A_{i+2} AND B_i--B_{i+2} (weight b/2 each -> BOTH A_i and B_i get outgoing b/2), PLUS for i=0,1: adjust s--A_0, s--B_0 and A_0--A_1, B_0--B_1? Still i=1 has outgoing b/2 and no incoming b/2 unless A_1--A_2 gets f + b/2!
            Let's just solve edge weights directly:
            Suppose edge (s, A_0) has a0, (s, B_0) has 1-a0. Wait: in any graph where we fix f, b:
            Between layer i and i+1 (for middle cuts), cut value = 2*f + 2*b_skip!
            Wait: if EVERY A_i--A_{i+2} and B_i--B_{i+2} has weight b, then:
            Middle layer cut = 2*f + 4*b! We want 1 < 2*f + 4*b < 2, AND at a middle vertex,
            2*f + 2*b + r = 2 => r = 2 - 2*f - 2*b <= 1 => 2*f + 2*b >= 1!
            Can we fix boundary layers i=0, 1, k-2, k-1 with a 1-vertex pad or direct weights?
            For i=0: (s, A_0)=1/2, (s, B_0)=1/2, (s, A_1) missing? Look: what if (s, A_0)=w_s, (s, B_0)=w_s (w_s=1/2), PLUS (A_0, A_1) = f + b, (B_0, B_1) = f + b, (A_0, A_2) = b, (B_0, B_2) = b?
            Check A_0: 1/2 + (f+b) + b + r_0 = 2 => r_0 = 3/2 - f - 2b. Cut after layer 0 = 2(f+b) + 2b = 2f + 4b!
            Check A_1: (f+b) [from 0] + f [to 2] + b [to 3] + r_1 = 2 => r_1 = 2 - 2f - 2b! Cut after layer 1 = 2f + 2b [from 1->2 and 0->2] + 2b [1->3]?
            Cut after layer 0: edges (A0,A1), (B0,B1) [weight f+b each], plus (A0,A2), (B0,B2) [weight b each] => cut_0 = 2f + 4b!
            Cut after layer 1: edges (A0,A2),(B0,B2),(A1,A2),(B1,B2),(A1,A3),(B1,B3) => weight 2b + 2f + 2b = 2f + 4b!!
            Cut after layer i (any i=0..k-2): weight 2f + 4b IDENTICAL EVERYWHERE!!
            CHECK EDGE SUM AT A_1: (f+b) + f + b = 2f + 2b -> r_1 = 2 - 2f - 2b!
            CHECK EDGE SUM AT A_2: b [from 0] + f [from 1] + f [to 3] + b [to 4] = 2f + 2b -> r_2 = 2 - 2f - 2b!
            CHECK SYMMETRY AT LAST LAYERS k-2, k-1: (A_{k-2}, A_{k-1}) = f+b, (A_{k-1}, t) = 1/2, (B_{k-1}, t) = 1/2!
            Every single layer cut is 2f + 4b, and every single degree is 2 (and s,t = 1)!
            Condition for all weights in (0, 1]:
              0 < b, f, f+b <= 1
              0 < 3/2 - f - 2b <= 1  => 1/2 <= f + 2b < 3/2
              0 < 2 - 2f - 2b <= 1   => 1/2 <= f + b < 1
              Narrow cut condition: 1 < 2f + 4b < 2  => 1/2 < f + 2b < 1!
            THAT WORKS FOR ALL k >= 3 AND EVERY FRACTION SATISFYING 1/2 < f + 2b < 1 and f + b >= 1/2!!
    """
    assert k >= 3
    f = Fraction(a)
    b = Fraction(b)
    n = 2 * k + 2
    s, t = 0, n - 1
    A = [1 + 2 * i for i in range(k)]
    B = [2 + 2 * i for i in range(k)]
    E, xf = [], []
    # s to layer 0
    E.extend([(s, A[0]), (s, B[0])])
    xf.extend([Fraction(1, 2), Fraction(1, 2)])
    # layer k-1 to t
    E.extend([(A[-1], t), (B[-1], t)])
    xf.extend([Fraction(1, 2), Fraction(1, 2)])
    # forward edges
    for i in range(k - 1):
        w = f + b if (i == 0 or i == k - 2) else f
        E.extend([(A[i], A[i + 1]), (B[i], B[i + 1])])
        xf.extend([w, w])
    # skip-2 jump edges
    for i in range(k - 2):
        E.extend([(A[i], A[i + 2]), (B[i], B[i + 2])])
        xf.extend([b, b])
    # rungs
    for i in range(k):
        r = Fraction(3, 2) - f - 2 * b if (i == 0 or i == k - 1) else 2 - 2 * f - 2 * b
        if r > 0:
            E.append((A[i], B[i]))
            xf.append(r)
    prefix_cuts = [[s] + [v for j in range(i + 1) for v in (A[j], B[j])] for i in range(k - 1)]
    return n, E, xf, s, t, prefix_cuts


def build_j2_asym(k, f1, f2, b):
    """Family J2: Asymmetric skip-2 chain alternating two narrow cut widths + asymmetric skip edges.
    Each layer has 2 vertices A_i, B_i.
    Let top edges all have f_top(i), bot edges f_bot(i), jumps (A_i, B_{i+2}) of weight b,
    and adjust rungs & cross-diagonals so deg(s)=deg(t)=1 and all interior deg=2!"""
    f1, f2, b = Fraction(f1), Fraction(f2), Fraction(b)
    n = 2 * k + 2
    s, t = 0, n - 1
    A = [1 + 2 * i for i in range(k)]
    B = [2 + 2 * i for i in range(k)]
    # Forward weights on layer gap i -> i+1 alternate f1 (even i) and f2 (odd i)
    # Wait: if jump is A_i -> A_{i+2} (weight b) and B_i -> B_{i+2} (weight 0, or b2),
    # cut i has value f_A(i) + f_B(i) + b_from_{i-1} + b_from_i.
    # For deg(A_i) = 2: s->A_0 = w0, A_i->A_{i+1} = fi, A_i->A_{i+2} = b_i... easier:
    # A_i gets left f_{i-1} + right f_i + left_jump b + right_jump b -> varies between odd and even? No, EVERY A_i has one even gap and one odd gap!
    # So total non-rung at interior A_i = f1 + f2 + b_top_in + b_top_out!
    # Put symmetric jumps on A and B: A_i->A_{i+2} weight b1, B_i->B_{i+2} weight b2 (with b1 != b2),
    # wait then A_i has different deg than B_i -> can't balance with symmetric rung alone unless s/t weights or cross edges fix it!
    # Solution: cross skip-2 jumps A_i -> B_{i+2} AND B_i -> A_{i+2} when i is even vs odd, or simply use b on A->B only -> wait
    # earlier we saw A_i->B_{i+2} gives A_i outgoing +b and B_{i+2} incoming +b, which leaves B_0, B_1 without outgoing and A_{k-2}, A_{k-1} without incoming.
    # Instead use A_i -> A_{i+2} (weight b) and B_i -> B_{i+2} (weight b) with alternating forward f1, f2 and rigid cross-chord in alternating layers!
    E, xf = [], []
    E.extend([(s, A[0]), (s, B[0])])
    xf.extend([Fraction(1, 2), Fraction(1, 2)])
    E.extend([(A[-1], t), (B[-1], t)])
    xf.extend([Fraction(1, 2), Fraction(1, 2)])
    # track forward weights
    for i in range(k - 1):
        base = f1 if i % 2 == 0 else f2
        w = base + b if (i == 0 or i == k - 2) else base
        E.extend([(A[i], A[i + 1]), (B[i], B[i + 1])])
        xf.extend([w, w])
    for i in range(k - 2):
        E.extend([(A[i], A[i + 2]), (B[i], B[i + 2])])
        xf.extend([b, b])
    for i in range(k):
        if i == 0:
            used = Fraction(1, 2) + (f1 + b) + b
        elif i == k - 1:
            last_f = f1 if (k - 2) % 2 == 0 else f2
            used = Fraction(1, 2) + (last_f + b) + b
        elif i == 1:
            used = (f1 + b) + f2 + b
        elif i == k - 2:
            prev_f = f1 if (k - 3) % 2 == 0 else f2
            last_f = f1 if (k - 2) % 2 == 0 else f2
            used = prev_f + (last_f + b) + b
        else:
            used = f1 + f2 + 2 * b
        r = 2 - used
        if r > 0:
            E.append((A[i], B[i]))
            xf.append(r)
    prefix_cuts = [[s] + [v for j in range(i + 1) for v in (A[j], B[j])] for i in range(k - 1)]
    return n, E, xf, s, t, prefix_cuts


def build_j3_triple(k, f, b):
    """Family J3: 3-vertex layers (A_i, B_i, C_i) with rigid arms inside layers (or across) and skip-2 jumps!
    n = 3k + 2. Cut between layer i and i+1 has 3 tracks each of weight f + skip-2 jumps weight b."""
    f, b = Fraction(f), Fraction(b)
    n = 3 * k + 2
    s, t = 0, n - 1
    A = [1 + 3 * i for i in range(k)]
    B = [2 + 3 * i for i in range(k)]
    C = [3 + 3 * i for i in range(k)]
    E, xf = [], []
    E.extend([(s, A[0]), (s, B[0]), (s, C[0])])
    xf.extend([Fraction(1, 3), Fraction(1, 3), Fraction(1, 3)])
    E.extend([(A[-1], t), (B[-1], t), (C[-1], t)])
    xf.extend([Fraction(1, 3), Fraction(1, 3), Fraction(1, 3)])
    for i in range(k - 1):
        w = f + b if (i == 0 or i == k - 2) else f
        E.extend([(A[i], A[i + 1]), (B[i], B[i + 1]), (C[i], C[i + 1])])
        xf.extend([w, w, w])
    for i in range(k - 2):
        E.extend([(A[i], A[i + 2]), (B[i], B[i + 2]), (C[i], C[i + 2])])
        xf.extend([b, b, b])
    # Layer triangle on (A_i, B_i, C_i): each gets 2 edges of weight w_tri so 2 * w_tri = 2 - used
    for i in range(k):
        if i == 0 or i == k - 1:
            used = Fraction(1, 3) + (f + b) + b
        else:
            used = 2 * f + 2 * b
        wt = (2 - used) / 2
        if wt > 0:
            E.extend([(A[i], B[i]), (B[i], C[i]), (C[i], A[i])])
            xf.extend([wt, wt, wt])
    prefix_cuts = [[s] + [v for j in range(i + 1) for v in (A[j], B[j], C[j])] for i in range(k - 1)]
    return n, E, xf, s, t, prefix_cuts


def main():
    validate_path_hk()
    t0 = time.time()
    configs = []

    # Family J1: k in 3..5, parameters (f, b) with denoms in {3,4,5,6}
    j1_params = [
        (Fraction(1, 3), Fraction(1, 6)),
        (Fraction(1, 3), Fraction(1, 4)),
        (Fraction(2, 5), Fraction(1, 5)),
        (Fraction(1, 4), Fraction(1, 4)),
        (Fraction(1, 2), Fraction(1, 8)),
        (Fraction(3, 8), Fraction(1, 8)),
        (Fraction(1, 3), Fraction(1, 3)),
        (Fraction(1, 2), Fraction(1, 6)),
        (Fraction(3, 5), Fraction(1, 10)),
        (Fraction(2, 3), Fraction(1, 12)),
    ]
    for k in (3, 4, 5):
        for f, b in j1_params:
            configs.append((f"J1_k{k}_f{f}_b{b}", build_j1_skip2(k, f, b)))

    # Family J2: alternating cuts
    j2_params = [
        (Fraction(1, 3), Fraction(1, 2), Fraction(1, 6)),
        (Fraction(1, 4), Fraction(1, 2), Fraction(1, 8)),
        (Fraction(2, 5), Fraction(3, 5), Fraction(1, 5)),
        (Fraction(1, 3), Fraction(2, 3), Fraction(1, 12)),
        (Fraction(1, 4), Fraction(3, 4), Fraction(1, 8)),
    ]
    for k in (3, 4, 5):
        for f1, f2, b in j2_params:
            configs.append((f"J2_k{k}_{f1}_{f2}_b{b}", build_j2_asym(k, f1, f2, b)))

    # Family J3: 3-vertex layers (k=3,4 => n=11,14)
    j3_params = [
        (Fraction(1, 3), Fraction(1, 12)),
        (Fraction(1, 4), Fraction(1, 8)),
        (Fraction(2, 5), Fraction(1, 10)),
        (Fraction(1, 3), Fraction(1, 6)),
        (Fraction(5, 12), Fraction(1, 12)),
    ]
    for k in (3, 4):
        for f, b in j3_params:
            configs.append((f"J3_k{k}_f{f}_b{b}", build_j3_triple(k, f, b)))

    out_dir = os.path.join(HERE, 'out')
    os.makedirs(out_dir, exist_ok=True)
    tsv_path = os.path.join(out_dir, 'jump_chains.tsv')

    best = {'law2p': 0.0, 'law2': 0.0, 'Pmax': 0.0, 'Pnr': 0.0}
    rows_out = []
    for name, (n, E, xf, s, t, pcuts) in configs:
        ok, why = check_path_sep(n, E, xf, s, t)
        if not ok:
            continue
        x = [float(w) for w in xf]
        c_rank = len(E) - n + 1
        if c_rank > 14:
            continue
        n_narrow, n_jump, max_cr, cvals = analyze_narrow_and_jumps(n, E, x, s, t, prefix_cuts=pcuts)
        if n_narrow < 2 or n_jump < 1:
            continue
        rig = {i for i, w in enumerate(xf) if w == 1}
        g = glaw.Gadget(n, E, x, rig, s, t)
        l2p = g.maximize(a=(2, 1, 0))
        l2 = g.maximize(a=(2, 0, 1))
        pmax = g.maximize(a=(1, 0, 0))
        pnr = nonrigid_p_gap(n, E, x, s, t)[0] if n <= 16 else -1.0

        for k, v in [('law2p', l2p[0]), ('law2', l2[0]), ('Pmax', pmax[0]), ('Pnr', pnr)]:
            if v > best[k] + 1e-6:
                best[k] = v
                print(f"[{name}] n={n} nar={n_narrow} jmp={n_jump} NEW BEST {k}={v:.6f} cuts={cvals[:4]}", flush=True)
        if l2p[0] > 4.0 + 1e-6 or l2[0] > 4.0 + 1e-6 or pmax[0] > 1.5 + 1e-6 or pnr > 1.5 + 1e-6:
            print(f"!!! ALERT JUMP CHAIN {name}: l2p={l2p[0]:.6f} l2={l2[0]:.6f} P={pmax[0]:.6f} Pnr={pnr:.6f}", flush=True)
            json.dump({'name': name, 'n': n, 's': s, 't': t, 'E': E, 'x': [str(w) for w in xf],
                       'l2p': l2p[0], 'l2': l2[0], 'Pmax': pmax[0], 'Pnr': pnr},
                      open(os.path.join(out_dir, f'ALERT_{name}.json'), 'w'))

        rows_out.append((name, n, len(E), c_rank, len(rig), n_narrow, n_jump, max_cr, l2p[0], l2[1], l2[0], l2[1], pmax[0], pnr))

    with open(tsv_path, 'w') as fo:
        fo.write("# name\tn\tm\tc\tnrig\tn_narrow\tn_jump\tmax_cross\tlaw2p\tlaw2p_ub\tlaw2\tlaw2_ub\tPmax\tP_nonrigid\n")
        for r in sorted(rows_out, key=lambda r: (-r[8], -r[12])):
            fo.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]}\t{r[4]}\t{r[5]}\t{r[6]}\t{r[7]}\t"
                     f"{r[8]:.6f}\t{r[9]:.6f}\t{r[10]:.6f}\t{r[11]:.6f}\t{r[12]:.6f}\t{r[13]:.6f}\n")
    print(f"DONE jump_chains: {len(rows_out)}/{len(configs)} feasible w/ jumps ({time.time()-t0:.1f}s) best={best}", flush=True)


if __name__ == '__main__':
    main()
