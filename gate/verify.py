#!/usr/bin/env python3
"""
Exact verification gate for a claimed counterexample to the 4/3 conjecture
for metric TSP (subtour-elimination LP).

Standard library only. All arithmetic is exact (int / fractions.Fraction).

Certificate format (JSON):
{
  "n": int,
  "cost": n x n matrix of ints or rational strings "p/q",
  "x": [[i, j, "p/q"], ...]   # nonzero SEP-point entries, i != j, each pair once
  "tour": [v0, v1, ..., v_{n-1}]   # optional: an optimal tour (upper bound on OPT)
}

Checks:
  1. cost is symmetric, zero diagonal, nonnegative, triangle inequality for all triples.
  2. x: 0 <= x_e <= 1, x(delta(v)) = 2 for all v, global min cut of x >= 2
     (exact Stoer-Wagner; for n <= MAXBRUTE also brute-force over all cuts).
  3. OPT computed exactly by Held-Karp DP (integer arithmetic after scaling);
     if a tour is given, its cost must equal the computed OPT.
  4. ratio OPT / (c.x) compared exactly with 4/3.

Exit code 0 and prints "COUNTEREXAMPLE VERIFIED" only if OPT > 4/3 * c.x.
Library use: `check(cert) -> dict` returns all computed quantities.
"""
import json
import sys
from fractions import Fraction
from itertools import combinations
from math import lcm

MAXBRUTE = 18     # brute-force cut cross-check up to this n
MAXHK = 18        # pure python Held-Karp limit (memory/time on a small laptop)


class GateError(Exception):
    pass


def Q(v):
    if isinstance(v, bool):
        raise GateError("boolean is not a number")
    if isinstance(v, int):
        return Fraction(v)
    if isinstance(v, str):
        return Fraction(v)
    if isinstance(v, Fraction):
        return v
    raise GateError(f"non-exact number {v!r} (floats are not accepted)")


def check_metric(c):
    n = len(c)
    for i in range(n):
        if len(c[i]) != n:
            raise GateError("cost matrix not square")
        if c[i][i] != 0:
            raise GateError(f"c[{i}][{i}] != 0")
        for j in range(n):
            if c[i][j] != c[j][i]:
                raise GateError(f"asymmetric at {i},{j}")
            if c[i][j] < 0:
                raise GateError(f"negative cost at {i},{j}")
    for i in range(n):
        ci = c[i]
        for j in range(n):
            cij = ci[j]
            cj = c[j]
            for k in range(n):
                if cij > ci[k] + c[k][j]:
                    raise GateError(f"triangle inequality violated: c[{i}][{j}]={cij} > c[{i}][{k}]+c[{k}][{j}]={ci[k]}+{c[k][j]}")
    return True


def stoer_wagner(n, w):
    """Exact global min cut value of symmetric weight matrix w (Fractions). Returns (value, side)."""
    w = [row[:] for row in w]
    groups = [[i] for i in range(n)]
    active = list(range(n))
    best = None
    best_side = None
    while len(active) > 1:
        a0 = active[0]
        in_a = {a0}
        conn = {v: w[a0][v] for v in active if v != a0}
        order = [a0]
        while conn:
            v = max(conn, key=lambda u: conn[u])
            cut_of_phase = conn.pop(v)
            order.append(v)
            in_a.add(v)
            for u in conn:
                conn[u] += w[v][u]
        s, t = order[-2], order[-1]
        if best is None or cut_of_phase < best:
            best = cut_of_phase
            best_side = list(groups[t])
        # merge t into s
        groups[s].extend(groups[t])
        for u in active:
            if u != s and u != t:
                w[s][u] += w[t][u]
                w[u][s] = w[s][u]
        active.remove(t)
    return best, best_side


def brute_min_cut(n, w):
    """Minimum over all S with 0 in S, S != V, of w(delta(S)). Exact. Gray-code enumeration."""
    # S always contains vertex 0 ; enumerate subsets of {1..n-1} excluding full set
    inS = [False] * n
    inS[0] = True
    cut = sum(w[0][v] for v in range(1, n))
    best = cut  # S = {0}
    m = n - 1
    g_prev = 0
    for k in range(1, 1 << m):
        g = k ^ (k >> 1)
        diff = g ^ g_prev
        b = diff.bit_length() - 1
        v = b + 1
        # toggle v
        delta = 0
        for u in range(n):
            if u == v:
                continue
            if inS[u]:
                delta -= w[v][u] if not inS[v] else -w[v][u]
            else:
                delta += w[v][u] if not inS[v] else -w[v][u]
        # moving v into S: edges to S stop being cut (-), edges to outside become cut (+)
        # moving v out of S: reverse.
        inS[v] = not inS[v]
        cut += delta
        g_prev = g
        if g != (1 << m) - 1 and cut < best:
            best = cut
    return best


def check_x(n, xlist):
    w = [[Fraction(0)] * n for _ in range(n)]
    seen = set()
    for item in xlist:
        if len(item) != 3:
            raise GateError("x entry must be [i, j, value]")
        i, j, v = item
        if not (isinstance(i, int) and isinstance(j, int)) or isinstance(i, bool) or isinstance(j, bool):
            raise GateError("x indices must be ints")
        if not (0 <= i < n and 0 <= j < n) or i == j:
            raise GateError(f"bad edge {i},{j}")
        key = (min(i, j), max(i, j))
        if key in seen:
            raise GateError(f"edge {key} listed twice")
        seen.add(key)
        v = Q(v)
        if v < 0 or v > 1:
            raise GateError(f"x{key}={v} out of [0,1]")
        w[i][j] = v
        w[j][i] = v
    for v in range(n):
        d = sum(w[v])
        if d != 2:
            raise GateError(f"degree of {v} is {d} != 2")
    mc, side = stoer_wagner(n, w)
    if mc < 2:
        raise GateError(f"subtour constraint violated: cut {sorted(side)} has x-value {mc} < 2")
    result = {"mincut_sw": mc}
    if n <= MAXBRUTE:
        bm = brute_min_cut(n, w)
        if bm != mc:
            raise GateError(f"INTERNAL: Stoer-Wagner {mc} != brute force {bm}")
        result["mincut_brute"] = bm
    return w, result


def held_karp(n, c):
    """Exact optimal tour length for integer cost matrix c (python ints). Returns (opt, tour)."""
    if n <= 3:
        t = list(range(n))
        return sum(c[t[i]][t[(i + 1) % n]] for i in range(n)), t
    m = n - 1  # vertices 1..n-1 encoded as bits 0..m-1 ; start at vertex 0
    INF = None
    full = 1 << m
    # dp[mask] is a list of length m: best path 0 -> ... -> (j+1) visiting exactly mask (contains j)
    dp = [None] * full
    for j in range(m):
        row = [INF] * m
        row[j] = c[0][j + 1]
        dp[1 << j] = row
    cc = [[c[a + 1][b + 1] for b in range(m)] for a in range(m)]
    # iterate masks in increasing popcount order is not needed: increasing integer order suffices
    for mask in range(1, full):
        cur = dp[mask]
        if cur is None:
            # compute
            row = [INF] * m
            mm = mask
            while mm:
                lb = mm & -mm
                j = lb.bit_length() - 1
                mm ^= lb
                prev = dp[mask ^ lb]
                best = INF
                for i, val in enumerate(prev):
                    if val is not None:
                        cand = val + cc[i][j]
                        if best is None or cand < best:
                            best = cand
                row[j] = best
            dp[mask] = row
    last = dp[full - 1]
    opt = None
    lastj = None
    for j in range(m):
        cand = last[j] + c[j + 1][0]
        if opt is None or cand < opt:
            opt, lastj = cand, j
    # reconstruct
    tour = []
    mask = full - 1
    j = lastj
    while True:
        tour.append(j + 1)
        val = dp[mask][j]
        pmask = mask ^ (1 << j)
        if pmask == 0:
            break
        prev = dp[pmask]
        found = None
        for i in range(m):
            if prev[i] is not None and prev[i] + cc[i][j] == val:
                found = i
                break
        mask, j = pmask, found
    tour.append(0)
    tour.reverse()
    return opt, tour


def tour_cost(c, t):
    n = len(c)
    if sorted(t) != list(range(n)):
        raise GateError("tour is not a permutation of 0..n-1")
    return sum(c[t[i]][t[(i + 1) % n]] for i in range(n))


def check(cert, verbose=False, hk_limit=MAXHK):
    n = cert["n"]
    if not isinstance(n, int) or n < 3:
        raise GateError("n must be an int >= 3")
    craw = cert["cost"]
    if len(craw) != n:
        raise GateError("cost matrix has wrong size")
    cq = [[Q(v) for v in row] for row in craw]
    check_metric(cq)
    # scale to integers (scaling preserves metric property and the ratio)
    L = 1
    for row in cq:
        for v in row:
            L = lcm(L, v.denominator)
    ci = [[int(v * L) for v in row] for row in cq]
    w, cutinfo = check_x(n, cert["x"])
    cx = sum(cq[i][j] * w[i][j] for i in range(n) for j in range(i + 1, n))
    if cx <= 0:
        raise GateError("c.x must be positive")
    if n > hk_limit:
        raise GateError(f"n={n} exceeds Held-Karp limit {hk_limit}; use the external exact OPT cross-check")
    opt_int, hk_tour = held_karp(n, ci)
    opt = Fraction(opt_int, L)
    if tour_cost(ci, hk_tour) != opt_int:
        raise GateError("INTERNAL: Held-Karp reconstructed tour does not match DP value")
    if "tour" in cert and cert["tour"] is not None:
        tc = Fraction(tour_cost(ci, cert["tour"]), L)
        if tc != opt:
            raise GateError(f"claimed tour has cost {tc}, Held-Karp optimum is {opt}")
    ratio = opt / cx
    # exact comparison with 4/3 using integers
    num, den = opt.numerator * cx.denominator, opt.denominator * cx.numerator  # ratio = num/den
    is_ce = 3 * num > 4 * den
    res = {
        "n": n, "cx": cx, "opt": opt, "ratio": ratio, "ratio_float": float(ratio),
        "exceeds_4_3": is_ce, "hk_tour": hk_tour, **cutinfo,
    }
    return res


def main(argv):
    if len(argv) < 2:
        print("usage: verify.py certificate.json")
        return 2
    with open(argv[1]) as f:
        cert = json.load(f)
    try:
        r = check(cert)
    except GateError as e:
        print("REJECTED:", e)
        return 1
    print(f"n = {r['n']}")
    print(f"c.x (SEP upper bound) = {r['cx']}")
    print(f"min cut of x = {r['mincut_sw']}")
    print(f"OPT (Held-Karp, exact) = {r['opt']}   tour {r['hk_tour']}")
    print(f"ratio OPT/c.x = {r['ratio']} = {r['ratio_float']:.12f}")
    if r["exceeds_4_3"]:
        print("COUNTEREXAMPLE VERIFIED: OPT > 4/3 * c.x")
        return 0
    print("not a counterexample (ratio <= 4/3)")
    return 3


if __name__ == "__main__":
    sys.exit(main(sys.argv))
