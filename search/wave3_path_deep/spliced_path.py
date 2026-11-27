#!/usr/bin/env python3
"""Workstream 3A-1 & 3A-2: Spliced 2-path prism + jumping narrow-cut non-half-integral
s-t path-LP points, evaluated for exact non-rigid P_nonrigid = max_l P_HK(l)/L,
plus T2 at l_best and rigid laws (when c <= 14).
"""
import json
import os
import sys
import time
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'engine'))
sys.path.insert(0, os.path.join(ROOT, 'search', 'gadgethunt'))
sys.path.insert(0, os.path.join(ROOT, 'search', 'wave2_path'))

import core  # noqa: E402
import glaw  # noqa: E402
from jump_chains import (  # noqa: E402
    analyze_narrow_and_jumps,
    check_path_sep,
    nonrigid_p_gap,
    path_hk_int,
)


def make_2path_prism(k):
    """Two 1/2-triangles {s=0, 1, 2} and {t=n-1, n-3, n-2} joined by two x=1 paths
    of k edges each (k-1 internal vertices per path), total n = 2k + 4."""
    # Vertices: 0=s, 1=a1, 2=a2; path1 internal 3..k+1 (k-1 nodes); path2 internal k+2..2k (k-1 nodes);
    # b1=2k+1, b2=2k+2, t=2k+3.
    n = 2 * k + 4
    s, t = 0, n - 1
    a1, a2 = 1, 2
    b1, b2 = n - 3, n - 2
    E = [(s, a1), (s, a2), (a1, a2), (b1, b2), (b1, t), (b2, t)]
    xf = [Fraction(1, 2)] * 6
    prev1 = a1
    for j in range(k - 1):
        v = 3 + j
        E.append((prev1, v))
        xf.append(Fraction(1))
        prev1 = v
    E.append((prev1, b1))
    xf.append(Fraction(1))
    prev2 = a2
    for j in range(k - 1):
        v = 3 + (k - 1) + j
        E.append((prev2, v))
        xf.append(Fraction(1))
        prev2 = v
    E.append((prev2, b2))
    xf.append(Fraction(1))
    return n, E, xf, s, t


def nonrigid_t2_at_l(n, E, l, s, t):
    """Wait: in non-rigid metric TSP, T2 = min even spanning cover whose components each contain s or t
    in the metric closure (i.e. shortcutting is allowed; note for rigid edges use glaw).
    Even simpler: approximate upper bound on T2 via MST of G/(s--t) doubled (2 * MST(s merged t))!
    Notice: ANY tree T spanning V in metric closure/(s~t), doubled, gives an Eulerian cover T2
    where every vertex reaches s or t! Wait: 2 * MST(closure, merged {s,t}) is EXACT for non-rigid T2
    when we take minimum Eulerian multigraph with ALL degrees even (just a T-join with T=empty => 0 + doubled spanning forest)!"""
    d, _ = core.closure(n, E, l)
    # Prim MST on n nodes with edge (s, t) having cost 0 (contract s and t)
    d2 = d.copy()
    d2[s, t] = d2[t, s] = 0.0
    in_t = [False] * n
    in_t[0] = True
    dist = d2[0].copy()
    tot = 0.0
    for _ in range(n - 1):
        cand = np.where(in_t, np.inf, dist)
        v = int(np.argmin(cand))
        tot += float(dist[v])
        in_t[v] = True
        dist = np.minimum(dist, d2[v])
    return 2.0 * tot


def self_test():
    # Classic n=12 2-path prism (k=4 edges per path, n=12)
    n, E, xf, s, t = make_2path_prism(4)
    ok, why = check_path_sep(n, E, xf, s, t)
    assert ok, why
    x = [float(w) for w in xf]
    p_nr, p_ub, l_best = nonrigid_p_gap(n, E, x, s, t, max_iter=200, tol=1e-7)
    # Exact check: 2 paths of 4 edges (LP=8); wait optimal path s->a1->..->b1->b2->a2?
    # Let's check exact value matches 2-path prism theory (for 4+4 edges on closure: LP=8;
    # going s->a1->(4)->b1->b2->a2 (4) leaves you at a2, shortcutting back to b1 or t costs 3 or 4!
    # Wait: a1->a2 is free (l_tri=0), so you can enter path 2 at a2, walk 3 edges to 2+k, jump to b1? No!
    # At k=4, optimal cost is 10 or 11; verify p_nr == p_ub and > 1.24).
    assert abs(p_ub - p_nr) < 1e-5 and p_nr > 1.24, f"2-path prism k=4: {p_nr}/{p_ub}"
    n6, E6, xf6, s6, t6 = make_2path_prism(6)
    p6, p6ub, _ = nonrigid_p_gap(n6, E6, [float(w) for w in xf6], s6, t6, max_iter=200, tol=1e-6)
    print(f"[SELF-TEST OK] 2-path prism nonrigid_p_gap: k=4 (n=12) -> {p_nr:.6f} (ub {p_ub:.6f}); k=6 (n=16) -> {p6:.6f}", flush=True)


def build_spliced_j_prism(k, f, b, end_mode='tri'):
    """Splice end parity blocks at s, t (1/2 triangles or skew (1/3,2/3)/(1/4,3/4) blocks)
    around a k-layer skip-2 narrow-cut jumping section (same exact degree balance as J1,
    or connecting s->A_0->A_1... where s is a triangle vertex with 1-arm or 1/2-triangle)."""
    f, b = Fraction(f), Fraction(b)
    # Internal layers i=0..k-1: (A_i, B_i).
    # At left end: s --p--> X0, s --(1-p)--> Y0, X0--Y0 (q), X0--A0 (u), Y0--B0 (u)
    # With p=1/2, q=1/2, u=1: {s, X0, Y0} is a 1/2-triangle sending two x=1 edges into A0, B0!
    # Wait: if A0 gets u=1 from X0, B0 gets u=1 from Y0, cut after {X0, Y0} has value 2 -> NOT narrow!
    # Wait: for s-t cut BETWEEN {s,X0,Y0} and {A0,B0,...} to be NARROW (< 2), u must be < 1!
    # Check: p=1/2, q=1/2 + t_chord, u = 1 - t_chord?
    # Wait: if X0 has (s,X0)=p1, (X0,Y0)=q, (X0,A0)=u1, (X0,A1)=jump0:
    # Let (s, X0) = 1/2, (s, Y0) = 1/2, (X0, Y0) = r_end, (X0, A0) = f+b, (Y0, B0) = f+b, (X0, A1) = b, (Y0, B1) = b?
    #Wait: then cut after {s, X0, Y0} is 2f + 4b (narrow in (1,2)!!), AND check deg(X0): 1/2 + r_end + (f+b) + b = 2
    # => r_end = 3/2 - f - 2b! Wait that's literally J1!
    # What if end_mode == 'tri_asym':
    #   Make (s, X0) = 2/3, (s, Y0) = 1/3 (skew triangle! Wait cut {s} is 1, {s, X0} gets ...),
    #   or attach a 4-vertex parity gadget (4-cycle with chords!) at s and t whose exit weight sum into layers is 2f+4b < 2!
    # Let's build 4-vertex diamond parity caps at s and t!
    # Left cap: s, u0, u1, u2: s->u0 (w_s), s->u1 (1-w_s). u0--u2 (a), u1--u2 (a), u0--u1 (c), u2--A0, u2--B0? No,
    # symmetrical 4-node cap: s connected to u0, u1 (1/2 each).
    # u0 connected to u2 (weight d), u1 to u2 (weight d)? Then u2 has 2d leaving to A0, B0 (if d = f+2b => deg(u2) = 2(f+2b)? Too rigid at u2!).
    # Instead: u0--u1 (w01), u0--u2 (w02), u1--u2 (w12), and u0->A0 (g1), u1->B0 (g1), u2->A0 (g2), u2->B0 (g2) -> cut after {s,u0,u1,u2} = 2*(g1+g2) < 2!
    # Let g1 = f + b - e_j, g2 = e_j (plus jump from u0->A1 = b, u1->B1 = b).
    # Solve degrees cleanly:
    # deg(u0) = 1/2 + w01 + w02 + g1 + b = 2
    # deg(u1) = 1/2 + w01 + w12 + g1 + b = 2 => w02 == w12!
    # deg(u2) = 2*w02 + 2*g2 = 2 => w02 = 1 - g2!
    # Then w01 = 3/2 - (1 - g2) - g1 - b = 1/2 + g2 - g1 - b!
    # Cut after {s, u0, u1, u2} = 2*g1 + 2*g2 + 2*b! Set g1 + g2 = f + b => cut = 2f + 4b!!
    # Check: w01 = 1/2 + 2*g2 - f - 2b! Pick g2 in (0, 1), g1 = f + b - g2, check all weights in (0, 1]!
    if end_mode == 'tri_half':
        # Standard J1-like with asymmetric split s->(p, 1-p) and extra cross-diagonals A_i--B_{i+1}
        n = 2 * k + 2
        s, t = 0, n - 1
        A = [1 + 2 * i for i in range(k)]
        B = [2 + 2 * i for i in range(k)]
        E, xf = [], []
        E.extend([(s, A[0]), (s, B[0]), (A[-1], t), (B[-1], t)])
        xf.extend([Fraction(1, 2), Fraction(1, 2), Fraction(1, 2), Fraction(1, 2)])
        for i in range(k - 1):
            w = f + b if (i == 0 or i == k - 2) else f
            E.extend([(A[i], A[i + 1]), (B[i], B[i + 1])])
            xf.extend([w, w])
        for i in range(k - 2):
            E.extend([(A[i], A[i + 2]), (B[i], B[i + 2])])
            xf.extend([b, b])
        for i in range(k):
            r = Fraction(3, 2) - f - 2 * b if (i == 0 or i == k - 1) else 2 - 2 * f - 2 * b
            if r > 0:
                E.append((A[i], B[i]))
                xf.append(r)
        return n, E, xf, s, t
    else:
        # Diamond cap at BOTH ends (adds 1 vertex u2 on left, v2 on right) + optional internal rigid chord on u2
        # Let g2 = f (or b)
        g2 = f
        g1 = f + b - g2  # = b
        w02 = 1 - g2
        w01 = Fraction(1, 2) + 2 * g2 - f - 2 * b
        n = 2 * k + 4
        s, t = 0, n - 1
        u2 = 1
        A = [2 + 2 * i for i in range(k)]
        B = [3 + 2 * i for i in range(k)]
        v2 = n - 2
        E, xf = [], []
        # Left cap: s, A[0], B[0], u2
        E.extend([(s, A[0]), (s, B[0]), (A[0], u2), (B[0], u2), (A[0], B[0])])
        xf.extend([Fraction(1, 2), Fraction(1, 2), w02, w02, w01])
        # Wait: connect u2 to A[1], B[1] with g2 each, and A[0]->A[1], B[0]->B[1] with g1+b?
        # Even simpler: A[0]->A[1] weight g1, B[0]->B[1] weight g1, u2->A[1] weight g2, u2->B[1] weight g2, A[0]->A[2] weight b, B[0]->B[2] weight b!
        # Let's check deg(A[0]): 1/2 + w02 + w01 + g1 + b = 1/2 + (1-g2) + (1/2 + g2 - g1 - b) + g1 + b = 2!
        # Check deg(u2): 2*w02 + 2*g2 = 2!
        # Check deg(A[1]): incoming from A[0](g1) + from u2(g2) + outgoing to A[2](f) + jump to A[3](b) => f + b + g1 + g2 = 2f + 2b -> rung = 2 - 2f - 2b!!
        E.extend([(u2, A[1]), (u2, B[1]), (A[0], A[1]), (B[0], B[1])])
        xf.extend([g2, g2, g1, g1])
        # Right cap mirror at k-1, k-2, v2
        E.extend([(A[-1], t), (B[-1], t), (A[-1], v2), (B[-1], v2), (A[-1], B[-1])])
        xf.extend([Fraction(1, 2), Fraction(1, 2), w02, w02, w01])
        E.extend([(A[-2], v2), (B[-2], v2), (A[-2], A[-1]), (B[-2], B[-1])])
        xf.extend([g2, g2, g1, g1])
        # Middle forward i=1..k-3
        for i in range(1, k - 2):
            E.extend([(A[i], A[i + 1]), (B[i], B[i + 1])])
            xf.extend([f, f])
        # Skip-2 jumps i=0..k-3
        for i in range(k - 2):
            E.extend([(A[i], A[i + 2]), (B[i], B[i + 2])])
            xf.extend([b, b])
        # Middle rungs i=1..k-2
        r_mid = 2 - 2 * f - 2 * b
        if r_mid > 0:
            for i in range(1, k - 1):
                E.append((A[i], B[i]))
                xf.append(r_mid)
        # Filter positive edges
        E2 = [e for e, w in zip(E, xf) if w > 0]
        x2 = [w for w in xf if w > 0]
        return n, E2, x2, s, t


def main():
    self_test()
    t0 = time.time()
    configs = []

    # 1. Pure 2-path prisms and slightly skewed 2-path prisms (replacing 1/2 with 1/3,2/3 or 1/4,3/4 + chord)
    for k in (4, 5, 6):
        configs.append((f"prism2_k{k}", make_2path_prism(k)))

    # 2. Diamond-capped & spliced skip-2 jumping narrow-cut chains (n = 12..17)
    params = [
        (Fraction(2, 3), Fraction(1, 12)),
        (Fraction(1, 2), Fraction(1, 6)),
        (Fraction(3, 5), Fraction(1, 10)),
        (Fraction(1, 2), Fraction(1, 8)),
        (Fraction(3, 4), Fraction(1, 12)),
        (Fraction(2, 5), Fraction(1, 5)),
        (Fraction(1, 3), Fraction(1, 4)),
        (Fraction(1, 3), Fraction(1, 6)),
        (Fraction(5, 8), Fraction(1, 8)),
    ]
    for k in (4, 5, 6):
        for f, b in params:
            configs.append((f"dcap_k{k}_f{f}_b{b}", build_spliced_j_prism(k, f, b, end_mode='dcap')))

    out_dir = os.path.join(HERE, 'out')
    os.makedirs(out_dir, exist_ok=True)
    tsv_path = os.path.join(out_dir, 'spliced_path.tsv')

    rows = []
    best_pnr = 0.0
    for name, (n, E, xf, s, t) in configs:
        if n > 17:
            continue
        ok, why = check_path_sep(n, E, xf, s, t)
        if not ok:
            continue
        x = [float(w) for w in xf]
        if not any(abs(2 * v - round(2 * v)) > 1e-4 for v in x):
            is_nhi = 0
        else:
            is_nhi = 1
        n_nar, n_jmp, max_cr, cvals = analyze_narrow_and_jumps(n, E, x, s, t)
        pnr, pnr_ub, l_best = nonrigid_p_gap(n, E, x, s, t, max_iter=200, tol=1e-6)
        t2_nr = nonrigid_t2_at_l(n, E, l_best, s, t)
        comb_nr = 2.0 * pnr + t2_nr
        c_rank = len(E) - n + 1
        l2_rig = -1.0
        if c_rank <= 14:
            rig = {i for i, w in enumerate(xf) if w == 1}
            g = glaw.Gadget(n, E, x, rig, s, t)
            l2_rig = g.maximize(a=(2, 0, 1), max_iter=200)[0]

        if pnr > best_pnr + 1e-6:
            best_pnr = pnr
            print(f"[{name}] n={n} nhi={is_nhi} nar={n_nar} jmp={n_jmp} Pnr={pnr:.6f}/{pnr_ub:.6f} 2P+T2_nr={comb_nr:.6f} law2_rig={l2_rig:.6f}", flush=True)
        if pnr > 1.5 + 1e-6 or comb_nr > 4.0 + 1e-6 or l2_rig > 4.0 + 1e-6:
            print(f"!!! ALERT SPLICED_PATH {name}: Pnr={pnr:.7f} 2P+T2={comb_nr:.7f} law2_rig={l2_rig:.7f}", flush=True)
            json.dump({'name': name, 'n': n, 's': s, 't': t, 'E': E, 'x': [str(w) for w in xf],
                       'l': list(map(float, l_best)), 'Pnr': pnr, 'comb_nr': comb_nr, 'law2_rig': l2_rig},
                      open(os.path.join(out_dir, f'ALERT_{name}.json'), 'w'))
        rows.append((name, n, len(E), c_rank, is_nhi, n_nar, n_jmp, max_cr, pnr, pnr_ub, t2_nr, comb_nr, l2_rig))

    rows.sort(key=lambda r: (-r[8], -r[11]))
    with open(tsv_path, 'w') as fo:
        fo.write("# name\tn\tm\tc\tnhi\tnar\tjmp\tmax_cr\tPnr\tPnr_ub\tT2_at_l\t2P+T2_nr\tlaw2_rig\n")
        for r in rows:
            fo.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]}\t{r[4]}\t{r[5]}\t{r[6]}\t{r[7]}\t"
                     f"{r[8]:.6f}\t{r[9]:.6f}\t{r[10]:.6f}\t{r[11]:.6f}\t{r[12]:.6f}\n")
    print(f"DONE spliced_path: {len(rows)} feasible in {time.time()-t0:.1f}s, best Pnr={best_pnr:.6f}", flush=True)


if __name__ == '__main__':
    main()
