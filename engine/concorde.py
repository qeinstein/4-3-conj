"""Concorde wrapper (exact TSP for integer symmetric matrices)."""
import os
import subprocess
import tempfile

import numpy as np

BIN = os.path.join(os.path.dirname(os.path.abspath(__file__)), "concorde_bin")


def solve(cint, seed=1, timeout=3600):
    c = np.asarray(cint, dtype=np.int64)
    n = c.shape[0]
    assert (c == c.T).all() and c.max() < 2 ** 31
    with tempfile.TemporaryDirectory() as td:
        p = os.path.join(td, "p.tsp")
        with open(p, "w") as f:
            f.write(f"NAME: p\nTYPE: TSP\nDIMENSION: {n}\nEDGE_WEIGHT_TYPE: EXPLICIT\n"
                    f"EDGE_WEIGHT_FORMAT: FULL_MATRIX\nEDGE_WEIGHT_SECTION\n")
            for i in range(n):
                f.write(" ".join(str(int(v)) for v in c[i]) + "\n")
            f.write("EOF\n")
        r = subprocess.run([BIN, "-s", str(seed), "-o", "p.sol", "p.tsp"], cwd=td, capture_output=True,
                           text=True, timeout=timeout)
        out = r.stdout
        with open(os.path.join(td, "p.sol")) as f:
            toks = f.read().split()
        tour = [int(t) for t in toks[1:1 + n]]
    val = int(sum(c[tour[i], tour[(i + 1) % n]] for i in range(n)))
    opt_line = [l for l in out.splitlines() if "Optimal Solution" in l]
    if not opt_line:
        raise RuntimeError("concorde did not report optimal solution:\n" + out[-2000:])
    rep = float(opt_line[0].split(":")[1])
    if abs(rep - val) > 0.5:
        raise RuntimeError(f"concorde value mismatch {rep} vs {val}")
    return val, tour, out
