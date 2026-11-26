#!/usr/bin/env python3
"""Engine A over every vertex in a bonndata list (Boyd format). Resumable.
usage: run_bonndata.py <listfile> <outfile> [start] [step]
Output lines: index \t gap \t lengths(json) ; floats (search only)."""
import json
import os
import sys
from fractions import Fraction

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "engine"))
import core  # noqa: E402


def parse_boyd(line, n=None):
    vals = line.split()
    m = len(vals)
    if n is None:
        n = int(round((1 + (1 + 8 * m) ** 0.5) / 2))
    assert n * (n - 1) // 2 == m
    E, x = [], []
    k = 0
    for i in range(n):
        for j in range(i + 1, n):
            v = Fraction(vals[k])
            k += 1
            if v != 0:
                E.append((i, j))
                x.append(v)
    return n, E, x


def iter_vertices(path):
    with open(path) as f:
        idx = 0
        for line in f:
            if line.startswith("c") or not line.strip():
                continue
            yield idx, line
            idx += 1


def main():
    path, out = sys.argv[1], sys.argv[2]
    start = int(sys.argv[3]) if len(sys.argv) > 3 else 0
    step = int(sys.argv[4]) if len(sys.argv) > 4 else 1
    done = set()
    if os.path.exists(out):
        with open(out) as f:
            for line in f:
                done.add(int(line.split("\t")[0]))
    best = 0
    with open(out, "a") as fo:
        for idx, line in iter_vertices(path):
            if idx % step != start % step or idx in done:
                continue
            n, E, x = parse_boyd(line)
            if all(v == 1 for v in x):
                g, l = 1.0, [1.0] * len(E)
            else:
                g, l, _ = core.gap_of_point(n, E, [float(v) for v in x], tol=1e-9)
            fo.write(f"{idx}\t{g:.12f}\t{json.dumps([round(float(t), 9) for t in l])}\n")
            fo.flush()
            if g > best:
                best = g
                print(f"[{os.path.basename(path)}] idx {idx} new best {g:.9f}", flush=True)
    print("done; best", best)


if __name__ == "__main__":
    main()
