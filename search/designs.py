#!/usr/bin/env python3
"""Structured designs evaluated exactly with the gadget algebra (engine/galg.py) + worst-case LP (hubopt.worst_case).
Each design: a function(net) -> build(ln) that returns (closed tour value, coef)."""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'engine'))
import galg as A  # noqa: E402
from hubopt import Net, worst_case  # noqa: E402


class Assembler:
    """keeps a gadget plus a list naming its current terminals; join(name1, name2, p) adds an arm."""

    def __init__(self, net, ln, rigid=True):
        self.net, self.ln, self.rigid = net, ln, rigid
        self.g = None
        self.names = []

    def add(self, gadget, names):
        self.g = gadget if self.g is None else A.union(self.g, gadget)
        self.names += list(names)

    def join(self, a, b, p):
        i, j = self.names.index(a), self.names.index(b)
        self.g = A.arm(self.g, i, j, p, self.ln, self.rigid)
        self.names = [t for t in self.names if t not in (a, b)]


def cycle_gadget(net, ln, ps):
    """1/2-cycle of length k=len(ps); terminal i at vertex i."""
    k = len(ps)
    return A.graph_gadget(net, ln, k, [(i, (i + 1) % k, ps[i]) for i in range(k)], list(range(k)))


def thick_prism(s, attach="adjacent", rigid=True):
    """two hexagon hubs H0,H1 (1/2-cycles of length 6); three ladders of s squares each.
    ladder j attaches to hexagon vertices (2j,2j+1) ('adjacent') or (j, j+3) ('opposite')."""
    net = Net()
    hexp = [[net.param(0.5) for _ in range(6)] for _ in range(2)]
    sq = [[[net.param(0.5) for _ in range(4)] for _ in range(s)] for _ in range(3)]
    # arms: per ladder, (s+1) rungs-pairs: arm pairs between consecutive pieces: hub0 - sq0 - sq1 ... - sq_{s-1} - hub1
    arms = [[[net.param(1.0) for _ in range(2)] for _ in range(s + 1)] for _ in range(3)]

    def att(j):
        return (2 * j, 2 * j + 1) if attach == "adjacent" else (j, j + 3)

    def half(ln, h, sq_range):
        asm = Assembler(net, ln, rigid)
        asm.add(cycle_gadget(net, ln, hexp[h]), [("H%d" % h, v) for v in range(6)])
        ends = []
        for j in range(3):
            prev = [("H%d" % h, att(j)[0]), ("H%d" % h, att(j)[1])]
            for q in sq_range:
                ai = q if h == 0 else q + 1
                asm.add(cycle_gadget(net, ln, sq[j][q]), [("S", j, q, v) for v in range(4)])
                if h == 0:
                    asm.join(prev[0], ("S", j, q, 0), arms[j][ai][0])
                    asm.join(prev[1], ("S", j, q, 1), arms[j][ai][1])
                    prev = [("S", j, q, 3), ("S", j, q, 2)]
                else:
                    asm.join(prev[0], ("S", j, q, 3), arms[j][ai][0])
                    asm.join(prev[1], ("S", j, q, 2), arms[j][ai][1])
                    prev = [("S", j, q, 0), ("S", j, q, 1)]
            ends.append(prev)
        return asm, ends

    def build(ln):
        m = s // 2
        a0, e0 = half(ln, 0, range(m))
        a1, e1 = half(ln, 1, list(range(m, s))[::-1])
        asm = Assembler(net, ln, rigid)
        asm.add(a0.g, a0.names)
        asm.add(a1.g, a1.names)
        for j in range(3):
            asm.join(e0[j][0], e1[j][0], arms[j][m][0])
            asm.join(e0[j][1], e1[j][1], arms[j][m][1])
        return A.closed_value(asm.g)
    return net, build


if __name__ == "__main__":
    for attach in ("adjacent", "opposite"):
        for s in (0, 1, 2):
            net, build = thick_prism(s, attach)
            lb, ub, ln = worst_case(build, net)
            print(f"thick prism attach={attach} s={s}: gap {lb:.6f} (ub {ub:.6f})", flush=True)
