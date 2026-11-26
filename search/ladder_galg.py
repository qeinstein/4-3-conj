#!/usr/bin/env python3
"""Exact evaluation of long-ladder prisms with the gadget algebra (no TSP solver, any ladder length).
Ladder = chain of one-rung units (rung: rigid x=1; rails: x=1/2).  Three ladders; at each end the six rail-ends are paired
by a 1/2-matching (hub) -- matching choice + rung parity decide whether zigzag routes close (twist mechanism).
Worst-case lengths by LP row generation (hubopt.worst_case); per-ladder shared lengths (rung, top rail, bottom rail)
plus free hub-edge lengths.  usage: ladder_galg.py sA sB sC [hub1] [hub2]  (hubs as e.g. 03-15-24 over ends
0..5 = (ladder k, top)=2k, (ladder k, bottom)=2k+1)"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'engine'))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import galg as A  # noqa: E402
from hubopt import Net, worst_case  # noqa: E402
from designs import Assembler  # noqa: E402


def unit(net, ln, prung):
    asm = Assembler(net, ln, True)
    asm.add(A.vertex_gadget(net, ln, 3), [("t", "r"), ("t", "l"), ("t", "R")])
    asm.add(A.vertex_gadget(net, ln, 3), [("u", "r"), ("u", "l"), ("u", "R")])
    asm.join(("t", "r"), ("u", "r"), prung)
    order = [("t", "l"), ("u", "l"), ("t", "R"), ("u", "R")]
    return reorder(asm, order)


def reorder(asm, order):
    # galg terminal order is positional; rebuild a gadget whose terminals follow `order`
    perm = [asm.names.index(o) for o in order]
    d = {}
    for (par, part), vc in asm.g.cost.items():
        inv = {old: new for new, old in enumerate(perm)}
        par2 = tuple(par[perm[i]] for i in range(len(perm)))
        part2 = A.canon([[inv[t] for t in cls] for cls in part])
        cur = d.get((par2, part2))
        if cur is None or vc[0] < cur[0]:
            d[(par2, part2)] = vc
    return A.G(len(order), d)


def chain(net, ln, g1, g2, ptop, pbot):
    """g = [lt, lb, rt, rb]; join g1.rt-g2.lt (top rail), g1.rb-g2.lb (bottom rail)"""
    asm = Assembler(net, ln, False)
    asm.add(g1, [("a", "lt"), ("a", "lb"), ("a", "rt"), ("a", "rb")])
    asm.add(g2, [("b", "lt"), ("b", "lb"), ("b", "rt"), ("b", "rb")])
    asm.join(("a", "rt"), ("b", "lt"), ptop)
    asm.join(("a", "rb"), ("b", "lb"), pbot)
    return reorder(asm, [("a", "lt"), ("a", "lb"), ("b", "rt"), ("b", "rb")])


def ladder(net, ln, s, prung, ptop, pbot):
    g = unit(net, ln, prung)
    out = None
    k = s
    while k:                         # binary composition: O(log s) joins
        if k & 1:
            out = g if out is None else chain(net, ln, out, g, ptop, pbot)
        k >>= 1
        if k:
            g = chain(net, ln, g, g, ptop, pbot)
    return out


def parse_hub(sx):
    return [(int(p[0]), int(p[1])) for p in sx.split('-')]


def build_prism(ss, hub1, hub2):
    net = Net()
    P = [(net.param(1.0), net.param(0.5), net.param(0.5)) for _ in range(3)]   # rung, top rail, bottom rail
    for k in range(3):   # LP weight of a shared parameter = x * (number of edges using it)
        net.xcoef[P[k][0]] = 1.0 * ss[k]
        net.xcoef[P[k][1]] = 0.5 * (ss[k] - 1)
        net.xcoef[P[k][2]] = 0.5 * (ss[k] - 1)
    H1 = [net.param(0.5) for _ in hub1]
    H2 = [net.param(0.5) for _ in hub2]

    def closed(ln):
        asm = Assembler(net, ln, False)
        for k in range(3):
            g = ladder(net, ln, ss[k], *P[k])
            asm.add(g, [("L", 2 * k), ("L", 2 * k + 1), ("R", 2 * k), ("R", 2 * k + 1)])
            # join hub edges whose both ends are already present
            for (e, p) in list(zip(hub1, H1)) + list(zip([(a, b) for a, b in hub2], H2)):
                pass
        for (a, b), p in zip(hub1, H1):
            asm.join(("L", a), ("L", b), p)
        for (a, b), p in zip(hub2, H2):
            asm.join(("R", a), ("R", b), p)
        return A.closed_value(asm.g)
    return net, closed


if __name__ == "__main__":
    ss = list(map(int, sys.argv[1:4]))
    hub1 = parse_hub(sys.argv[4]) if len(sys.argv) > 4 else [(0, 2), (1, 4), (3, 5)]
    hub2 = parse_hub(sys.argv[5]) if len(sys.argv) > 5 else [(0, 2), (1, 4), (3, 5)]
    net, closed = build_prism(ss, hub1, hub2)
    lb, ub, ln = worst_case(closed, net, max_iter=400, tol=1e-8)
    print(f"ladders {ss} hub1 {hub1} hub2 {hub2}: gap {lb:.6f} (ub {ub:.6f})", flush=True)
