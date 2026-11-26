#!/usr/bin/env python3
"""Hill-climb over square-point templates in the rigid-arm model.
Squares Q_1..Q_k (4-cycles, x=1/2), M = perfect matching on the 4k vertices joining different squares (x=1, rigid).
Mutation: pick two M-edges (a,b),(c,d) -> (a,c),(b,d) or (a,d),(b,c).  Objective: rigid limit gap (+ theta refine).
usage: square_search.py k seed iters out.jsonl"""
import sys, os, json, random
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'engine'))
import numpy as np
import rigid, core


def build(k, M):
    E = []
    for q in range(k):
        b = 4 * q
        E += [(b, b + 1), (b + 1, b + 2), (b + 2, b + 3), (b, b + 3)]
    rig = set()
    for (a, c) in M:
        rig.add(len(E))
        E.append((min(a, c), max(a, c)))
    return E, rig


def feasible(n0, E, rig):
    X = np.zeros((n0, n0))
    for i, (a, b) in enumerate(E):
        X[a, b] += 1.0 if i in rig else 0.5
        X[b, a] = X[a, b]
    return core.mincut_float(n0, X)[0] >= 2 - 1e-9


def evaluate(k, M):
    n0 = 4 * k
    E, rig = build(k, M)
    if not feasible(n0, E, rig):
        return -1, None
    t = rigid.Template(n0, E, [1.0 if i in rig else 0.5 for i in range(len(E))], rig)
    lb, ub, l = t.gap(max_iter=300)
    return lb, l


def main():
    k, seed, iters, out = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    rng = random.Random(seed)
    n0 = 4 * k
    while True:
        verts = list(range(n0))
        rng.shuffle(verts)
        M = [(verts[2 * i], verts[2 * i + 1]) for i in range(n0 // 2)]
        if all(a // 4 != b // 4 for a, b in M):
            g, _ = evaluate(k, M)
            if g > 0:
                break
    best = g
    with open(out, 'a') as fo:
        for it in range(iters):
            M2 = list(M)
            i, j = rng.sample(range(len(M2)), 2)
            (a, b), (c, d) = M2[i], M2[j]
            if rng.random() < 0.5:
                M2[i], M2[j] = (a, c), (b, d)
            else:
                M2[i], M2[j] = (a, d), (b, c)
            if any(p // 4 == q // 4 for p, q in M2):
                continue
            g2, l = evaluate(k, M2)
            if g2 < 0:
                continue
            if g2 >= best - 1e-9:
                if g2 > best + 1e-9:
                    print(f"k={k} it={it} gap {g2:.6f}", flush=True)
                    fo.write(json.dumps({"k": k, "gap": g2, "M": M2, "l": [round(v, 6) for v in l]}) + "\n")
                    fo.flush()
                M, best = M2, g2
    print("final best", best)


if __name__ == '__main__':
    main()
