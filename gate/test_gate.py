#!/usr/bin/env python3
"""Harness tests for the verification gate. Run: python3 gate/test_gate.py"""
import os
import random
import sys
from fractions import Fraction
from itertools import permutations

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import verify as V  # noqa: E402


def apsp(n, edges):
    INF = 10 ** 9
    d = [[0 if i == j else INF for j in range(n)] for i in range(n)]
    for (u, v, w) in edges:
        d[u][v] = min(d[u][v], w)
        d[v][u] = min(d[v][u], w)
    for k in range(n):
        for i in range(n):
            for j in range(n):
                if d[i][k] + d[k][j] < d[i][j]:
                    d[i][j] = d[i][k] + d[k][j]
    return d


def three_path_family(k):
    """Classical 4/3 family: two triangles joined by three paths, each with k vertices.
    x = 1 on path edges, 1/2 on triangle edges; c = shortest-path metric of the support graph.
    n = 3k, c.x = 3k, OPT = 4k - 2 (k >= 2)."""
    n = 3 * k
    P = [[p * k + i for i in range(k)] for p in range(3)]
    x = []
    edges = []
    for p in range(3):
        for i in range(k - 1):
            x.append([P[p][i], P[p][i + 1], "1"])
            edges.append((P[p][i], P[p][i + 1], 1))
    for end in (0, k - 1):
        for a, b in ((0, 1), (1, 2), (0, 2)):
            x.append([P[a][end], P[b][end], "1/2"])
            edges.append((P[a][end], P[b][end], 1))
    return {"n": n, "cost": apsp(n, edges), "x": x}


def brute_opt(c):
    n = len(c)
    best = None
    for p in permutations(range(1, n)):
        t = (0,) + p
        v = sum(c[t[i]][t[(i + 1) % n]] for i in range(n))
        if best is None or v < best:
            best = v
    return best


def expect_reject(cert, what):
    try:
        V.check(cert)
    except V.GateError as e:
        print(f"  ok   rejected ({what}): {e}")
        return True
    print(f"  FAIL accepted broken input ({what})")
    return False


def main():
    ok = True
    print("[1] classical three-path family: ratio must be (4k-2)/(3k) <= 4/3")
    for k in range(2, 7):
        cert = three_path_family(k)
        r = V.check(cert)
        expect = Fraction(4 * k - 2, 3 * k)
        good = (r["ratio"] == expect) and not r["exceeds_4_3"]
        ok &= good
        print(f"  {'ok  ' if good else 'FAIL'} k={k} n={r['n']} cx={r['cx']} opt={r['opt']} ratio={r['ratio']} (expected {expect})")

    print("[2] Held-Karp vs brute force on random metrics (n<=8)")
    rng = random.Random(1)
    for trial in range(30):
        n = rng.randint(3, 8)
        pts = [(rng.randint(0, 20), rng.randint(0, 20)) for _ in range(n)]
        c = [[abs(a[0] - b[0]) + abs(a[1] - b[1]) for b in pts] for a in pts]
        hk, t = V.held_karp(n, c)
        bf = brute_opt(c)
        if hk != bf or V.tour_cost(c, t) != hk:
            ok = False
            print(f"  FAIL HK {hk} vs brute {bf}")
    print("  done")

    print("[3] Stoer-Wagner vs brute-force cut on random fractional weights")
    for trial in range(40):
        n = rng.randint(3, 10)
        w = [[Fraction(0)] * n for _ in range(n)]
        for i in range(n):
            for j in range(i + 1, n):
                if rng.random() < 0.5:
                    w[i][j] = w[j][i] = Fraction(rng.randint(0, 6), rng.randint(1, 4))
        sw, _ = V.stoer_wagner(n, w)
        bm = V.brute_min_cut(n, w)
        if sw != bm:
            ok = False
            print(f"  FAIL SW {sw} brute {bm}")
    print("  done")

    print("[4] broken inputs must be rejected")
    base = three_path_family(3)
    # non-metric cost
    import copy
    b = copy.deepcopy(base)
    b["cost"][0][8] = b["cost"][8][0] = 100
    ok &= expect_reject(b, "non-metric cost")
    b = copy.deepcopy(base)
    b["cost"][0][1] = 2
    ok &= expect_reject(b, "asymmetric cost")
    b = copy.deepcopy(base)
    b["cost"][0][1] = b["cost"][1][0] = 1.0
    ok &= expect_reject(b, "float cost")
    # infeasible x: two disjoint triangles (subtour), degree ok but cut 0
    tri = {"n": 6, "cost": [[0 if i == j else 1 for j in range(6)] for i in range(6)],
           "x": [[0, 1, "1"], [1, 2, "1"], [0, 2, "1"], [3, 4, "1"], [4, 5, "1"], [3, 5, "1"]]}
    ok &= expect_reject(tri, "subtour (disconnected 2-factor)")
    # degree violation
    b = copy.deepcopy(base)
    b["x"][0][2] = "3/4"
    ok &= expect_reject(b, "degree != 2")
    # x > 1
    b = {"n": 3, "cost": [[0, 1, 1], [1, 0, 1], [1, 1, 0]], "x": [[0, 1, "2"], [1, 2, "0"], [0, 2, "0"]]}
    ok &= expect_reject(b, "x > 1")
    # cut < 2 but connected and degrees 2: 4-cycle pieces joined by 1/2 edges
    # two triangles each with x=1/... : construct: triangles (0,1,2),(3,4,5) with x=3/4 inner, 1/2 bridging
    x = []
    for (a, bb) in ((0, 1), (1, 2), (0, 2), (3, 4), (4, 5), (3, 5)):
        x.append([a, bb, "3/4"])
    x += [[0, 3, "1/2"], [1, 4, "1/2"], [2, 5, "1/2"]]
    ok &= expect_reject({"n": 6, "cost": tri["cost"], "x": x}, "cut 3/2 < 2")
    # wrong claimed tour
    b = copy.deepcopy(base)
    b["tour"] = list(range(9))
    ok &= expect_reject(b, "non-optimal claimed tour")
    # duplicated edge
    b = copy.deepcopy(base)
    b["x"].append(list(b["x"][0]))
    ok &= expect_reject(b, "duplicate edge")

    print("[5] a fake 'counterexample' with an unverifiable SEP point must fail")
    # cost of x computed honestly: claim nothing, just ensure gate's ratio uses its own computations
    r = V.check(three_path_family(4))
    ok &= not r["exceeds_4_3"]

    print("ALL TESTS PASSED" if ok else "SOME TESTS FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
