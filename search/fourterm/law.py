#!/usr/bin/env python3
"""Direct test of the 4-terminal law: max_l (2 r(l) + m(l)) / x.l over child lengths l >= 0, where
r = min of the 6 pair passes, m = min over all patterns charged 2b (detours, double pass, 2-terminal even covers,
pair+1 extra active terminal).  Law: <= 4.  (Row generation; float search.)"""
import json, os, sys
from fractions import Fraction
import numpy as np
from scipy.optimize import linprog
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from seed import eval_all, PATTERNS, CHG, IS_PAIR  # noqa

M2 = np.array([c == 2.0 and not p for c, p in zip(CHG, IS_PAIR)])


def law_lp(m, E, x, terms, max_iter=500, tol=1e-8):
    ne = len(E); x = np.asarray(x, float)
    l = np.ones(ne) / x.sum()
    A = []; best = (0, None); ub = np.inf
    for it in range(max_iter):
        vals, rows = eval_all(m, E, l, terms)
        v = 2 * vals[IS_PAIR].min() + vals[M2].min()
        if v > best[0]:
            best = (v, l.copy())
        for p in np.nonzero(IS_PAIR)[0]:
            A.append(np.r_[-rows[p], 1.0, 0.0])
        for p in np.nonzero(M2)[0]:
            A.append(np.r_[-rows[p], 0.0, 1.0])
        res = linprog(np.r_[np.zeros(ne), -2.0, -1.0], A_ub=np.array(A), b_ub=np.zeros(len(A)),
                      A_eq=np.r_[x, 0.0, 0.0][None, :], b_eq=[1.0],
                      bounds=[(0, None)] * ne + [(None, None)] * 2, method="highs")
        ub = -res.fun; l = res.x[:ne]
        if ub - best[0] < tol:
            break
    return best[0], ub, best[1]


if __name__ == "__main__":
    kids = json.load(open(os.path.join(HERE, "out", "children.json")))
    lo, hi = int(sys.argv[1]), int(sys.argv[2])
    with open(os.path.join(HERE, "out", f"law_{lo}_{hi}.jsonl"), "a") as fo:
        for i in range(lo, min(hi, len(kids))):
            c = kids[i]
            lb, ub, l = law_lp(c["m"], [tuple(e) for e in c["E"]], [float(Fraction(s)) for s in c["x"]], c["terms"])
            fo.write(json.dumps(dict(i=i, m=c["m"], lb=lb, ub=ub, l=[round(float(t), 9) for t in l])) + "\n")
            fo.flush()
            print(i, c["m"], round(lb, 6), round(ub, 6), flush=True)
