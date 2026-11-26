#!/usr/bin/env python3
"""Adversarial seed variant: for each terminal pair p, the tour may pass ONLY via pair p (other pair passes
forbidden; all detour/double/multi patterns allowed). adv ratio = max_p ratio_p  (HEURISTIC upper envelope:
a parent could at best force the worst pair everywhere)."""
import json, os, sys
from fractions import Fraction
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from seed import seed_lp, PATTERNS, IS_PAIR  # noqa

kids = json.load(open(os.path.join(HERE, "out", "children.json")))
lo, hi = int(sys.argv[1]), int(sys.argv[2])
with open(os.path.join(HERE, "out", f"adv_{lo}_{hi}.jsonl"), "a") as fo:
    for i in range(lo, min(hi, len(kids))):
        c = kids[i]
        x = [float(Fraction(s)) for s in c["x"]]
        E = [tuple(e) for e in c["E"]]
        best = (0, None)
        for p in np.nonzero(IS_PAIR)[0]:
            keep = [q for q in range(len(PATTERNS)) if not IS_PAIR[q] or q == p]
            lb, ub, l, bb = seed_lp(c["m"], E, x, c["terms"], keep=keep)
            if lb > best[0]:
                best = (lb, ub, PATTERNS[p], [round(float(t), 9) for t in l], bb)
        fo.write(json.dumps(dict(i=i, src=c["src"], m=c["m"], lb=best[0], ub=best[1], pair=best[2], l=best[3], b=best[4])) + "\n")
        fo.flush()
        print(i, c["m"], round(best[0], 6), best[2], flush=True)
