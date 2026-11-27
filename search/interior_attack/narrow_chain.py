#!/usr/bin/env python3
"""Construct explicit narrow-cut chains (1 < x(delta(S)) < 2) and non-cubic interior gadgets
to test breaking the 3.5-interior law: 2P + T <= 4 L_R + 4 L_N + 3.5 L_I.
Also diagnoses tightest 3.5-attaining gadgets from t14 to inspect the obstruction."""
import os
import sys
import time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'engine'))
sys.path.insert(0, os.path.join(ROOT, 'search', 'gadgethunt'))

import core  # noqa: E402
import glaw  # noqa: E402
from util import interior_mask, read_templates  # noqa: E402


def verify_path_lp(n, E, x, s, t, tol=1e-7):
    """Check degrees (1 at s,t; 2 elsewhere) and min s-t cut >= 1, min non-st cut >= 2."""
    deg = np.zeros(n)
    W = np.zeros((n, n))
    for (u, v), w in zip(E, x):
        deg[u] += w
        deg[v] += w
        W[u, v] += w
        W[v, u] += w
    for v in range(n):
        target = 1.0 if v in (s, t) else 2.0
        if abs(deg[v] - target) > tol:
            return False, f"deg[{v}]={deg[v]} != {target}"
    # Close s-t with x=1 and check Stoer-Wagner min-cut >= 2
    W[s, t] += 1.0
    W[t, s] += 1.0
    val, _ = core.mincut_float(n, W)
    if val < 2.0 - tol:
        return False, f"mincut={val}"
    return True, "ok"


def build_3rail_half(k, cross='tri_rungs'):
    """3-rail 1/2 chain of k layers (narrow cut x(delta)=3/2 between layers -> ALL edges interior!)."""
    # Each layer i=0..k-1 has 3 vertices: 3*i + 0,1,2.
    # s = 0 (degree 1: e.g. two 1/2 edges to layer 1? No, at layer 0 we need 3 half-edges leaving -> deg 1.5,
    # Wait: s has deg 1, so s connects to two vertices of layer 0, or s is a degree-2 vertex with 2 half-edges and
    # a 1/2-triangle absorbs the 3rd! Let's make layer 0..k-1 with 3 vertices each, s connects to L0_0, L0_1 (1/2 each),
    # and L0_0-L0_2, L0_1-L0_2, L0_2-L1_2... let's balance degrees cleanly!)
    E, x = [], []
    # s=0, t=1, layers 0..k-1 at vertices 2 + 3*i + {0,1,2}
    def v(layer, r):
        return 2 + 3 * layer + r

    n = 2 + 3 * k
    s, t = 0, 1
    # s connects to v(0,0), v(0,1) with 1/2
    E += [(s, v(0, 0)), (s, v(0, 1))]; x += [0.5, 0.5]
    if cross == 'tri_rungs':
        # Layer 0: v00-v02 (1/2), v01-v02 (1/2), v02 -> v12 (1/2)? Wait: deg(v00)=1/2+1/2=1 -> need 1 more!
        # Give each layer a rigid rung (x=1) or 1/2-triangle + 3 rails of 1/2!
        # Wait: at layer i, 3 rails enter from i-1 (each 1/2) and 3 rails leave to i+1 (each 1/2) -> total 3!
        # Remaining degree per layer of 3 vertices = 3*2 - 3 = 3! E.g. a 1/2-triangle inside layer i (sum 3*1/2 * 2 = 3)!
        # Check deg: each vertex in layer i gets 1/2(in) + 1/2(out) + 1/2 + 1/2 (internal triangle) = 2!
        # Wait: at layer 0, v00, v01 get 1/2 from s, v02 needs 1/2 from somewhere -> give v(0,0)-v(0,2) x=1? No, 1/2!
        # Actually, connect s to v(0,0) with 1/2, v(0,1) with 1/2; inside layer 0: v(0,0)-v(0,1) x=0, v(0,0)-v(0,2) x=1/2, v(0,1)-v(0,2) x=1/2,
        # Wait: then deg(v02) = 1/2 + 1/2 + 1/2(out) = 1.5! Need +1/2! Connect s? No, s is deg 1.
        # Put 4 vertices in layer 0? Or connect v(0,2) to v(1,2) with x=1 (still narrow cut 1/2+1/2+1=2? No, that's 2!).
        # Wait: 3 rails of 1/2 between layers gives cut = 3/2 (NARROW!).
        # Inside layer 0, total degree needed for 3 vertices = 6. Rails out = 3/2, edge from s = 1 -> remaining internal sum = 7/2 (7 half-edges -> impossible since internal sum of degrees is even!).
        # Parity check: sum of degrees of layer 0 = 2*|L0| (even). Edges leaving L0 = 1 (to s) + 3/2 (to L1) = 5/2 (NOT EVEN)!
        # AHA! Sum of cut values leaving any set S with all vertices of degree 2 (except s,t) MUST BE EVEN?
        # No, sum_{v in L0} deg(v) = 2|L0| = 2|E(L0)| + x(delta(L0)), wait: x(delta(L0)) can be fractional, e.g. 5/2,
        # and 2*x(E(L0)) = 2|L0| - 5/2 = 6 - 2.5 = 3.5! That works with x = 1/2 and 1/4, OR if cut to L1 is 3/2 and to s is 1:
        # e.g. x(v00,v01)=1/2, x(v00,v02)=3/4, x(v01,v02)=1/2 -> sum 7/4 -> 2*7/4 = 3.5!
        # Wait: if we want PURE 1/2, then at layer 0 either 4 vertices or 2 rails of 1/2 + 1/2? No, cut to s=1 and cut to L1=3/2 => sum=5/2 => 2*x(E(L0)) is half-integer, so x(E(L0)) has a 1/4-edge, OR let L0 attach to s with 1 and to L1 with 1+1/2=3/2? Still 5/2!
        # Wait: with 1/2-edges ONLY, a cut crossing to s is 1, so the cut from L0 to L1 MUST have integer sum (so 2, not 3/2), UNLESS s is inside L0!
        # RIGHT! Put s = v(0,0) (deg 1: two 1/2-edges inside L0? Wait: deg(s)=1 + deg(v01)=2 + deg(v02)=2 -> sum = 5! Then cut to L1 = 3/2 => 2*x(E(L0)) = 5 - 3/2 = 7/2 -> still 1/4! To get pure 1/2 with cut 3/2, put s + 1 vertex? No: 1 + 2 = 3, cut 3/2 => 2*x(E) = 3 - 3/2 = 3/2 -> still 1/4!
        # Wait: sum of x(delta(S)) for S containing s MUST satisfy: sum_{v in S} deg(v) = 2|S| - 1 = odd!
        # So for pure half-integrality, x(delta(S)) = 3/2 MEANS 2*x(E(S)) = (2|S| - 1) - 3/2 = integer - 1/2 -> wait: 2*x(E(S)) IS AN INTEGER when x in {0, 1/2, 1}!! So x(delta(S)) = 3/2 is IMPOSSIBLE with x in {0, 1/2, 1} on an induced set S unless |S|... wait: 2*x(E(S)) is ALWAYS an integer when x_e in (1/2)Z!!
        # PROOF: deg(v) is integer => sum_{v in S} deg(v) is integer => 2*x(E(S)) is integer => x(delta(S)) = int - int = INTEGER!!
        # WHAT A REALIZATION! In ANY half-integral SEP point, EVERY cut x(delta(S)) is an INTEGER!!
        # So a narrow cut 1 < x(delta(S)) < 2 is IMPOSSIBLE in a half-integral path-LP point!!
        return None
    return None


def build_narrow_chain(layers, rail_w, cross_w, kind='skew3'):
    """Build genuine narrow-cut chains (1 < x(delta(S)) < 2) using non-half-integral denominators!
    - '2rail_23': 2 rails of x=2/3 (cut = 4/3) + rigid/fractional cross-cells (x in {1/3, 2/3, 1}).
    - '2rail_34': 2 rails of x=3/4 (cut = 3/2) + 1/4 cross-edges / rigid arms.
    - '3rail_13_23': 3 rails of (1/2, 1/2, 1/3) or (2/3, 1/3, 1/3) -> cut = 4/3!
    - '4rail_38': 4 rails of 3/8 (cut = 3/2).
    """
    E, x = [], []
    if kind == '2rail_23':
        # s=0 connects to (a0, b0) by (2/3, 1/3)? No, deg(s)=1: e.g. s--u0 (1), u0 splits!
        # Each cell i=0..layers-1 has 4 vertices: a_i, b_i, c_i, d_i:
        # Incoming rails (2/3, 2/3) hit a_i, b_i. Outgoing rails (2/3, 2/3) leave c_i, d_i.
        # Inside cell i: a_i--b_i (1/3), a_i--c_i (1), b_i--d_i (1), c_i--d_i (1/3)?
        # Check deg: a_i gets 2/3(in) + 1/3 + 1 = 2! c_i gets 1 + 1/3 + 2/3(out) = 2!
        # Wait: then cut between a_i,b_i and c_i,d_i is 1 + 1 = 2 (not narrow), while cut between layers IS 2/3 + 2/3 = 4/3 (NARROW)!
        # What about non-rigid cross inside cell i? a_i--c_i (2/3), a_i--d_i (2/3), b_i--c_i (2/3), b_i--d_i (2/3)?
        # Deg(a_i) = 2/3(in) + 2/3 + 2/3 = 2! Deg(c_i) = 2/3 + 2/3 + 2/3(out) = 2!
        # Check mincut: every cut has >= 4/3 (s-t) or >= 2 (non-st: a_i has deg 2, {a_i,b_i} has 4/3 + 4*2/3 = 4 >= 2)!
        # Wait: what if cell i has a 6-vertex prism/gadget or rigid diagonal?
        s, t = 0, 1
        n = 2 + 4 * layers
        def cell(i, r): return 2 + 4 * i + r
        # s--a0 (2/3), s--b0 (1/3)? Wait: cut {s} = 1, cut {s, a0, b0} needs 4/3 to next layer -> sum deg = 5,
        # 2x(E) = 5 - 4/3 = 11/3 -> denominator 6! Let's use s--u0 (1) then u0--a0 (2/3), u0--b0 (1/3)...
        # Simpler: s connects to cell(0,0) with 2/3 and cell(0,1) with 1/3 -> wait: {0,1} can't have cut 4/3 if deg(s)=1!
        # Wait: sum_{v in S} deg(v) = 2|S| - 1. So 2*x(E(S)) = 2|S| - 1 - 4/3 = 2|S| - 7/3 -> x(E(S)) = |S| - 7/6!
        # So we just need one 1/3-vertex or 1/6-edge at s/t, OR s connects to 0 (2/3) and 1 (1/3), and inside cell 0:
        # 2=a0, 3=b0, 4=c0, 5=d0: s-a0 (2/3), s-b0 (1/3), a0-b0 (1/3), b0-c0 (1), a0-d0 (1/3)? Wait: check degs!
        # Let's build the symmetric 2-rail 2/3-chain starting from s with s--v0 (1/3), s--v1 (2/3)... wait:
        # Why not s--v0 (1/2), s--v1 (1/2), and transition v0,v1 -> rails (2/3, 2/3)?
        # Try: s--u0 (1/2), s--u1 (1/2), u0--u1 (1/2), u0--a0 (1), u1--b0 (1) -> cut {s,u0,u1} = 2.
        # How do you get cut 4/3 from s (deg 1) in a 2/3-point?
        # s--a0 (2/3), s--b0 (1/3), a0--b0 (2/3), a0--c0 (2/3), b0--d0 (1) -> deg(a0)=2, deg(b0)=2!
        # Then c0, d0 have 2/3 + 1 = 5/3! Put c0--d0 (1/3) -> deg(c0)=1, deg(d0)=4/3? No, we want 2/3+2/3 leaving!
        # Use Python LP to find exact SEP-feasible path-LP gadgets with narrow cuts? Or construct exact balanced ones!
        pass
    return None


def build_custom_narrow_gadgets():
    """Explicit exact path-LP gadgets with narrow cuts (1 < x(delta(S)) < 2),
    built by chaining exact 2/3- or 3/4-modules whose internal sum of degrees satisfies parity."""
    gadgets = []

    # Family 1: 3/4-chains (cuts = 3/2). Notice at s: s->u0 (1/2), s->u1 (1/2), u0-u1 (1/4)?
    # Check: 2|S|-1 - 3/2 = 2|S| - 5/2 -> x(E(S)) = |S| - 5/4 (quarter-integral!).
    # Example start cap S = {s, a, b}: s-a (1/2), s-b (1/2), a-b (3/4)? Then x(E(S)) = 7/4 = 3 - 5/4!
    # Check remaining degs: a needs 3/4 out, b needs 3/4 out -> total out = 3/2! EXACTLY 3/4 + 3/4!
    # Now middle module M_i = {a_i, b_i, c_i, d_i} (2 rails of 3/4 in, 2 rails of 3/4 out):
    # Internal possibilities on {a, b, c, d} (each vertex needs 5/4 internal degree):
    #   Opt A (K4-like): a-c (3/4), b-d (3/4), a-b (1/4), c-d (1/4), a-d (1/4), b-c (1/4) -> deg = 3/4+1/4+1/4 = 5/4!
    #   Opt B (rigid diagonals + 1/4 square): a-c (1), b-d (1), a-b (1/4), c-d (1/4)? Wait: deg = 1 + 1/4 = 5/4!
    #     Wait: if a-c(1), b-d(1), a-b(1/4), c-d(1/4), then cut {s..a_i, b_i} has 1 + 1 = 2 (not narrow),
    #     while cut BETWEEN modules M_{i-1} and M_i has 3/4 + 3/4 = 3/2 (NARROW!).
    #   Opt C (twisted/crossed 6-vertex cell): 6 vertices per cell with x in {1/4, 1/2, 3/4, 1}!
    for k in (2, 3, 4, 5):
        for opt in ('A', 'B', 'AB'):
            E, x = [], []
            s, t = 0, 1
            # start cap: 2, 3
            a0, b0 = 2, 3
            E += [(s, a0), (s, b0), (a0, b0)]
            x += [0.5, 0.5, 0.75]
            prev = (a0, b0)
            nxt_v = 4
            for i in range(k):
                a, b, c, d = nxt_v, nxt_v + 1, nxt_v + 2, nxt_v + 3
                nxt_v += 4
                E += [(prev[0], a), (prev[1], b)]
                x += [0.75, 0.75]
                use_a = (opt == 'A') or (opt == 'AB' and i % 2 == 0)
                if use_a:
                    E += [(a, c), (b, d), (a, b), (c, d), (a, d), (b, c)]
                    x += [0.75, 0.75, 0.25, 0.25, 0.25, 0.25]
                else:
                    E += [(a, c), (b, d), (a, b), (c, d)]
                    x += [1.0, 1.0, 0.25, 0.25]
                prev = (c, d)
            # end cap: a1, b1
            a1, b1 = nxt_v, nxt_v + 1
            nxt_v += 2
            E += [(prev[0], a1), (prev[1], b1), (a1, b1), (a1, t), (b1, t)]
            x += [0.75, 0.75, 0.75, 0.5, 0.5]
            ok, msg = verify_path_lp(nxt_v, E, x, s, t)
            if not ok:
                raise RuntimeError(f"3/4 chain failed: {msg}")
            gadgets.append((f"chain34_k{k}_{opt}", nxt_v, E, x, s, t))

    # Clean 3-rail (2/3, 2/3, 1/3) chain (cut = 5/3 < 2, ALL edges interior!)
    for k in (2, 3, 4, 5):
        E, x = [], []
        s, t = 0, 1
        a0, b0, c0 = 2, 3, 4
        E += [(s, a0), (s, b0), (a0, b0), (a0, c0), (b0, c0)]
        x += [2/3, 1/3, 1/3, 1/3, 1.0]
        p0, p1, p2 = a0, c0, b0  # capacities out: 2/3, 2/3, 1/3
        nxt_v = 5
        for i in range(k):
            a, b, c, d = nxt_v, nxt_v + 1, nxt_v + 2, nxt_v + 3
            nxt_v += 4
            E += [(p0, a), (p1, b), (p2, c)]
            x += [2/3, 2/3, 1/3]
            E += [(a, d), (b, c), (b, d), (c, d)]
            x += [1.0, 1/3, 1/3, 2/3]
            p0, p1, p2 = b, c, a
        a1, b1, c1 = nxt_v, nxt_v + 1, nxt_v + 2
        nxt_v += 3
        E += [(p0, a1), (p1, b1), (p2, c1)]
        x += [2/3, 2/3, 1/3]
        E += [(a1, c1), (b1, c1), (a1, b1), (a1, t), (c1, t)]
        x += [1/3, 1.0, 1/3, 2/3, 1/3]
        ok, msg = verify_path_lp(nxt_v, E, x, s, t)
        if not ok:
            raise RuntimeError(f"5/3 chain failed: {msg}")
        gadgets.append((f"chain53_k{k}", nxt_v, E, x, s, t))

    # Family 3: 4/3-narrow chain with 1/6-edges at caps, pure {1/3, 2/3, 1} in interior (2 rails of 2/3 -> cut 4/3!)
    for k in (2, 3, 4, 5):
        E, x = [], []
        s, t = 0, 1
        a0, b0 = 2, 3
        E += [(s, a0), (s, b0), (a0, b0)]
        x += [0.5, 0.5, 5/6]
        p0, p1 = a0, b0
        nxt_v = 4
        for i in range(k):
            a, b, c, d = nxt_v, nxt_v + 1, nxt_v + 2, nxt_v + 3
            nxt_v += 4
            E += [(p0, a), (p1, b)]
            x += [2/3, 2/3]
            if i % 2 == 0:
                E += [(a, c), (b, d), (a, b), (c, d)]
                x += [1.0, 1.0, 1/3, 1/3]
            else:
                E += [(a, c), (b, d), (a, d), (b, c)]
                x += [2/3, 2/3, 2/3, 2/3]
            p0, p1 = c, d
        a1, b1 = nxt_v, nxt_v + 1
        nxt_v += 2
        E += [(p0, a1), (p1, b1), (a1, b1), (a1, t), (b1, t)]
        x += [2/3, 2/3, 5/6, 0.5, 0.5]
        ok, msg = verify_path_lp(nxt_v, E, x, s, t)
        if not ok:
            raise RuntimeError(f"4/3 chain failed: {msg}")
        gadgets.append((f"chain43_k{k}", nxt_v, E, x, s, t))

    return gadgets


def interior_mask_fast(g, tol=1e-7):
    """Exact polynomial-time interior_mask using s-t max-flow (0 memory overhead for n>=20)."""
    import networkx as nx
    G = nx.Graph()
    for v in range(g.n):
        G.add_node(v)
    for (a, b), w in zip(g.E, g.x):
        if G.has_edge(a, b):
            G[a][b]['capacity'] += float(w)
        else:
            G.add_edge(a, b, capacity=float(w))
    s, t = g.s, g.t
    out = np.zeros(g.m)
    for j, (u, v) in enumerate(g.E):
        if g.x[j] > 1.0 - tol:
            continue
        if s in (u, v) or t in (u, v):
            # delta({s}) or delta({t}) has x-value 1
            continue
        narrow = False
        for a, b in ((u, v), (v, u)):
            H = G.copy()
            H.add_edge(s, a, capacity=100.0)
            H.add_edge(b, t, capacity=100.0)
            val = nx.minimum_cut_value(H, s, t, capacity='capacity')
            if val <= 1.0 + tol:
                narrow = True
                break
        if not narrow:
            out[j] = 1.0
    return out


def diagnose_t14_tightest():
    """Inspect top interior-score gadgets in t14 to see why slope <= 3.5."""
    t14_path = os.path.join(ROOT, 'results', 'templates', 't14.txt')
    best_int = []
    t0 = time.time()
    for idx, (n, E, x) in enumerate(read_templates(t14_path)):
        if idx > 200:
            break
        for k, xv in enumerate(x):
            if xv != 1:
                continue
            g = glaw.gadget_from_sep(n, E, x, k)
            im = interior_mask_fast(g)
            if (im * g.x).sum() >= 0.3:
                lb, ub, l, vals = g.maximize(a=(2, 1, 0), share=0.3, share_mask=im)
                if lb > 3.849:
                    best_int.append((lb, idx, E[k], vals, im, l, g))
                    break
    best_int.sort(key=lambda r: -r[0])
    print(f"\nDiagnostic: found {len(best_int)} t14 gadgets hitting >= 3.849 at share=0.3 ({time.time()-t0:.1f}s)")
    for lb, idx, edge, vals, im, l, g in best_int[:5]:
        rig_share = sum(g.x[e] * l[e] for e in g.rigid)
        int_share = sum(g.x[e] * l[e] for e in range(g.m) if im[e] > 0.5)
        nar_share = 1.0 - rig_share - int_share
        print(f"  t14 #{idx} {edge}: obj={lb:.6f} P={vals['P']:.5f} T={vals['T']:.5f} T2={vals['T2']:.5f} "
              f"shares(R={rig_share:.3f}, N={nar_share:.3f}, I={int_share:.3f})")


def main():
    os.makedirs(os.path.join(HERE, 'out'), exist_ok=True)
    gadgets = build_custom_narrow_gadgets()
    out_path = os.path.join(HERE, 'out', 'narrow_chains.tsv')
    with open(out_path, 'w') as fo:
        fo.write("# name\tn\tm\tc\tlaw2p\tPmax\tint30\tint100\n")
        for name, n, E, x, s, t in gadgets:
            rig = {i for i, v in enumerate(x) if v > 1.0 - 1e-7}
            g = glaw.Gadget(n, E, x, rig, s, t)
            if g.c > 13:
                print(f"skip {name} (c={g.c} too large)")
                continue
            im = interior_mask_fast(g)
            if n <= 14:
                assert np.allclose(im, interior_mask(g)), f"mismatch on {name}"
            int_cap = float((im * g.x).sum())
            l2p = g.maximize(a=(2, 1, 0))[0]
            pmax = g.maximize(a=(1, 0, 0))[0]
            int30 = g.maximize(a=(2, 1, 0), share=0.3, share_mask=im)[0] if int_cap >= 0.3 - 1e-7 else 0.0
            int100 = g.maximize(a=(2, 1, 0), share=min(0.99, int_cap), share_mask=im)[0] if int_cap > 0.1 else 0.0
            fo.write(f"{name}\t{n}\t{g.m}\t{g.c}\t{l2p:.7f}\t{pmax:.7f}\t{int30:.7f}\t{int100:.7f}\n")
            print(f"{name:16s} n={n:2d} m={g.m:2d} c={g.c:2d} int_cap={int_cap:.3f} | "
                  f"law2p={l2p:.6f} Pmax={pmax:.6f} int30={int30:.6f} int_all={int100:.6f}", flush=True)
            if l2p > 4.000001 or pmax > 1.500001 or int30 > 3.851:
                print(f"!!! ALERT {name}: law2p={l2p:.6f} Pmax={pmax:.6f} int30={int30:.6f}", flush=True)
    diagnose_t14_tightest()


if __name__ == '__main__':
    main()
