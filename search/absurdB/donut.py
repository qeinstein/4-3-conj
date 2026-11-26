"""Inspect square donut worst-case lengths / tours (to learn what blocks it)."""
import sys
from common import rigid, check_sep, np, frac_str


def donut(k, twist=False):
    E, x = [], []
    for i in range(k):
        L1, L2, R2, R1 = 4 * i, 4 * i + 1, 4 * i + 2, 4 * i + 3
        E += [(L1, L2), (L2, R2), (R2, R1), (R1, L1)]
        x += [0.5] * 4
    for i in range(k):
        j = (i + 1) % k
        R1, R2 = 4 * i + 3, 4 * i + 2
        L1, L2 = 4 * j, 4 * j + 1
        if twist and i == k - 1:
            L1, L2 = L2, L1
        E += [(R1, L1), (R2, L2)]
        x += [1.0, 1.0]
    return 4 * k, E, x


if __name__ == '__main__':
    k = int(sys.argv[1]); tw = len(sys.argv) > 2
    n0, E, x = donut(k, tw)
    print(check_sep(n0, E, x))
    rig = {i for i, v in enumerate(x) if v == 1}
    t = rigid.Template(n0, E, x, rig)
    lb, ub, ln = t.gap(max_iter=400)
    print('gap', lb, ub, frac_str(lb))
    s = ln.sum() and (ln / ln[ln > 1e-9].min())
    for i, e in enumerate(E):
        print(e, x[i], round(float(ln[i] / ln[ln > 1e-9].min()), 3))
    cost, o, y = t.min_tour(ln)
    print('tour', cost, 'odd arms', o, 'y', {E[f]: v for f, v in y.items() if v})
