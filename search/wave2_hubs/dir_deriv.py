#!/usr/bin/env python3
"""Workstream 2A-2: Exact Directional-Derivative Perturbation at 4/3-Tight Rigid Templates.

Given a 4/3-tight template (n0, E, x, rigid) with l* satisfying OPT(l*) / (x.l*) = 4/3
and zero-length edges Z = {e : l*[e] == 0}:
Computes exact directional derivative:
  D = max_{delta >= 0, x.delta = 1, delta|_{E\Z} = 0} min_{T in OPT(l*)} T . delta
If D > 4/3 + 1e-6, then l* + eps * delta gives a strict > 4/3 rigid-limit counterexample!
"""
import itertools
import json
import os
import sys
import time
from fractions import Fraction

import numpy as np
from scipy.optimize import linprog, milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'engine'))
sys.path.insert(0, os.path.join(ROOT, 'search', 'theta_hunt'))

import rigid  # noqa: E402
from common import assign_theta, f_cycles, is_sep_feasible, read_templates  # noqa: E402


def min_tour_restricted(tpl, l_star, opt_star, delta, tol=1e-7):
    """Exact minimum of delta(T) over all parity-feasible connected structures T
    with l_star(T) <= opt_star + tol."""
    E, R, N, n0 = tpl.E, tpl.R, tpl.N, tpl.n0
    nR, nN = len(R), len(N)
    nv = nR + 2 * nN + n0
    io = {e: i for i, e in enumerate(R)}
    iy = {e: nR + i for i, e in enumerate(N)}
    iu = {e: nR + nN + i for i, e in enumerate(N)}
    ik = lambda v: nR + 2 * nN + v  # noqa: E731

    # Cost = delta(T) = sum_{e in R} delta[e]*(2 - o[e]) + sum_{f in N} delta[f]*y[f]
    const_d = sum(2.0 * delta[e] for e in R)
    c = np.zeros(nv)
    for e in R:
        c[io[e]] = -delta[e]
    for f in N:
        c[iy[f]] = delta[f]
        c[iu[f]] = 1e-9

    # Constant for l_star: sum_{e in R} 2*l_star[e] - sum l_star[e]*o[e] + sum l_star[f]*y[f] <= opt_star + tol
    const_l = sum(2.0 * l_star[e] for e in R)

    lb = np.zeros(nv)
    ub = np.zeros(nv)
    ub[:nR] = 1
    ub[nR:nR + nN] = 2
    ub[nR + nN:nR + 2 * nN] = 1
    ub[nR + 2 * nN:] = 3
    integrality = np.ones(nv)

    while True:
        lo, hi = [], []
        A = lil_matrix((n0 + nN + 1 + len(tpl.cuts), nv))
        r = 0
        for v in range(n0):
            for ei, (a, b) in enumerate(E):
                if a == v or b == v:
                    if ei in io:
                        A[r, io[ei]] += 1
                    else:
                        A[r, iy[ei]] += 1
            A[r, ik(v)] = -2
            lo.append(0); hi.append(0); r += 1
        for f in N:
            A[r, iu[f]] = 1
            A[r, iy[f]] = -1
            lo.append(-np.inf); hi.append(0); r += 1
        # Optimality constraint in l_star:
        for e in R:
            if abs(l_star[e]) > 1e-12:
                A[r, io[e]] = -l_star[e]
        for f in N:
            if abs(l_star[f]) > 1e-12:
                A[r, iy[f]] = l_star[f]
        lo.append(-np.inf)
        hi.append(opt_star - const_l + tol)
        r += 1
        for cut in tpl.cuts:
            for f in cut:
                A[r, iu[f]] = 1
            lo.append(1); hi.append(np.inf); r += 1

        res = milp(c, constraints=LinearConstraint(A.tocsr(), lo, hi), integrality=integrality,
                   bounds=Bounds(lb, ub), options={'mip_rel_gap': 1e-9})
        if res.status != 0:
            raise RuntimeError("min_tour_restricted failed: " + str(res.message))
        sol = np.rint(res.x).astype(int)
        pairs = [E[e] for e in R] + [E[f] for f in N if sol[iy[f]] >= 1]
        comps = rigid._components(n0, pairs)
        if len(comps) == 1:
            o = {e: int(sol[io[e]]) for e in R}
            y = {f: int(sol[iy[f]]) for f in N}
            val_d = sum(delta[e] * (2 - o[e]) for e in R) + sum(delta[f] * y[f] for f in N)
            val_l = sum(l_star[e] * (2 - o[e]) for e in R) + sum(l_star[f] * y[f] for f in N)
            assert abs(val_l - opt_star) <= 1e-5, f"l_star drifted: {val_l} vs {opt_star}"
            return val_d, tpl.row(o, y)
        for comp in comps:
            S = set(comp)
            cut = frozenset(f for f in N if (E[f][0] in S) != (E[f][1] in S))
            if not cut:
                raise RuntimeError("template disconnected")
            if cut not in tpl.cuts:
                tpl.cuts.append(cut)


def directional_derivative(n0, E, x, rig, l_star, max_iter=300, tol=1e-6):
    """Exact max_{delta >= 0, x.delta = 1, delta=0 where l*>0} min_{T in OPT(l*)} T.delta."""
    tpl = rigid.Template(n0, E, x, rig)
    m = len(E)
    l_star = np.asarray(l_star, float)
    l_star = l_star / (tpl.x @ l_star)
    opt_star, _, _ = tpl.min_tour(l_star)

    zero_edges = [i for i in range(m) if l_star[i] < 1e-7]
    if not zero_edges:
        return opt_star, opt_star, np.zeros(m), opt_star
    # Init delta uniform over zero_edges
    delta = np.zeros(m)
    zsum = sum(tpl.x[i] for i in zero_edges)
    for i in zero_edges:
        delta[i] = 1.0 / zsum

    rows = []
    best, best_d, ub = 0.0, delta.copy(), np.inf
    for it in range(max_iter):
        val_d, row = min_tour_restricted(tpl, l_star, opt_star, delta)
        if val_d > best:
            best, best_d = val_d, delta.copy()
        rows.append(row)
        Rm = np.array(rows)
        Aub = np.hstack([-Rm, np.ones((len(rows), 1))])
        bub = np.zeros(len(rows))
        bnds = [(0.0, None) if i in zero_edges else (0.0, 0.0) for i in range(m)] + [(None, None)]
        res = linprog(np.r_[np.zeros(m), -1.0], A_ub=Aub, b_ub=bub,
                      A_eq=np.r_[tpl.x, 0.0][None, :], b_eq=[1.0],
                      bounds=bnds, method='highs')
        if res.status != 0:
            raise RuntimeError("dir_deriv LP failed: " + res.message)
        ub = -float(res.fun)
        delta = res.x[:m]
        if ub - best < tol:
            break
    return opt_star, best, ub, best_d


def self_test():
    # 6-vertex prism: 2 triangles (0,1,2), (3,4,5) + rigid arms (0,3),(1,4),(2,5)
    E = [(0, 1), (0, 2), (1, 2), (3, 4), (3, 5), (4, 5), (0, 3), (1, 4), (2, 5)]
    x = [0.5] * 6 + [1.0] * 3
    rig = {6, 7, 8}
    l_star = [0.0] * 6 + [1.0 / 3.0] * 3
    opt_s, lb, ub, d = directional_derivative(6, E, x, rig, l_star)
    # 6-prism optimal tours at l_arms=1/3, l_tri=0 use 1 edge in one triangle + 2 edges in the other -> 3 * (1/3) = 1.0
    assert abs(opt_s - 4.0 / 3.0) < 1e-6 and abs(lb - 1.0) < 1e-5 and abs(ub - 1.0) < 1e-5, f"prism: opt={opt_s} lb={lb} ub={ub}"
    print(f"[SELF-TEST OK] 6-prism OPT(l*)={opt_s:.6f}, dir_deriv={lb:.6f} (ub {ub:.6f})", flush=True)


def glue_two_hubs_prism(h1, h2):
    """Glue two 3-terminal hubs (as generated by hub_conn_law) via 3 rigid arms."""
    n1, n2 = h1['n'], h2['n']
    E = list(h1['E']) + [(u + n1, v + n1) for u, v in h2['E']]
    x = [float(Fraction(s)) for s in h1['x']] + [float(Fraction(s)) for s in h2['x']]
    for k in range(3):
        E.append((h1['terms'][k], n1 + h2['terms'][k]))
        x.append(1.0)
    n0 = n1 + n2
    rig = {i for i, v in enumerate(x) if v > 1.0 - 1e-7}
    # tight l*: 1/3 on the 3 bridge arms, 0 elsewhere
    l_star = [0.0] * (len(E) - 3) + [1.0 / 3.0] * 3
    return n0, E, x, rig, l_star


def main():
    self_test()
    t0 = time.time()
    out_dir = os.path.join(HERE, 'out')
    os.makedirs(out_dir, exist_ok=True)

    instances = []

    # 1. g18 from lit/ideation_1.md §0.6 lines 118-120
    E_g18 = [(0, 3), (0, 5), (0, 7), (1, 4), (1, 5), (2, 4), (2, 6), (2, 7), (3, 6), (3, 7),
             (8, 15), (8, 16), (9, 13), (9, 14), (9, 15), (10, 13), (10, 14),
             (10, 15), (11, 14), (11, 16), (11, 17), (12, 16), (12, 17),
             (1, 12), (6, 13), (4, 17), (5, 8)]
    M_g18 = {1, 3, 7, 8, 10, 12, 16, 19, 22}
    x_g18 = [1.0 if i in M_g18 else 0.5 for i in range(len(E_g18))]
    # Compute tight l_star on g18
    lb_g18, _, l_g18 = rigid.Template(18, E_g18, x_g18, M_g18).gap(max_iter=300)
    instances.append(('g18', 18, E_g18, x_g18, M_g18, l_g18))

    # 2. Wave 1 theta_hunt 4/3 hits: t12 idx=104, t14 idx=388
    t12 = list(read_templates(os.path.join(ROOT, 'results', 'templates', 't12.txt')))
    t14 = list(read_templates(os.path.join(ROOT, 'results', 'templates', 't14.txt')))
    for label, (nt, Et, Mt) in [('t12_104', t12[104]), ('t14_388', t14[388])]:
        cycles = f_cycles(nt, Et, Mt)
        even_idx = [i for i, c in enumerate(cycles) if len(c) % 2 == 0]
        added = False
        for theta, th_s in [(0.25, '1_4'), (1.0 / 3.0, '1_3')]:
            if added:
                break
            for mask in range(1, 1 << len(even_idx)):
                chosen = {even_idx[b] for b in range(len(even_idx)) if mask >> b & 1}
                thetas = [theta if i in chosen else 0.5 for i in range(len(cycles))]
                for bits in itertools.product((0, 1), repeat=len(chosen)):
                    signs = [0] * len(cycles)
                    for ci, b in zip(sorted(chosen), bits):
                        signs[ci] = b
                    xv = assign_theta(nt, Et, Mt, cycles, thetas, signs)
                    if not is_sep_feasible(nt, Et, xv):
                        continue
                    lb, _, ls = rigid.Template(nt, Et, xv, Mt).gap(max_iter=300)
                    if abs(lb - 4.0 / 3.0) < 1e-4:
                        instances.append((f"{label}_th{th_s}", nt, Et, xv, Mt, ls))
                        added = True
                        break
                if added:
                    break

    # 3. Coupled Prism + Top/High-H_conn & NHI 3-hubs from top_hubs.json
    hubs_path = os.path.join(out_dir, 'top_hubs.json')
    if os.path.exists(hubs_path):
        top_hubs = json.load(open(hubs_path))
        tri_hub = {'n': 3, 'E': [(0, 1), (0, 2), (1, 2)], 'x': ['1/2', '1/2', '1/2'], 'terms': [0, 1, 2], 'src': 'tri'}
        # Pick up to 15 diverse high-H_conn hubs (including positive frac_share_hc=1.0 ones!)
        picked = []
        nhi_high = [hd for hd in top_hubs if any(Fraction(s).denominator > 2 for s in hd['x'])]
        others = [hd for hd in top_hubs if hd not in nhi_high]
        for hd in nhi_high[:8] + others[:7]:
            picked.append(hd)
        for hd in picked:
            n0, E, x, rig, ls = glue_two_hubs_prism(hd, hd)
            if n0 <= 22:
                instances.append((f"self_{hd['src']}", n0, E, x, rig, ls))
            n0t, Et, xt, rigt, lst = glue_two_hubs_prism(hd, tri_hub)
            if n0t <= 22:
                instances.append((f"tri_{hd['src']}", n0t, Et, xt, rigt, lst))
        for i in range(min(4, len(picked))):
            for j in range(i + 1, min(4, len(picked))):
                n0, E, x, rig, ls = glue_two_hubs_prism(picked[i], picked[j])
                if n0 <= 22:
                    instances.append((f"cross_{picked[i]['src']}_{picked[j]['src']}", n0, E, x, rig, ls))

    tsv_path = os.path.join(out_dir, 'dir_deriv.tsv')
    best_dd = 0.0
    rows = []
    for name, n0, E, x, rig, ls in instances:
        # Zero out tiny numerical noise in l_star
        ls_clean = np.where(np.asarray(ls) < 1e-5, 0.0, np.asarray(ls))
        if ls_clean.sum() == 0:
            continue
        ls_clean = ls_clean / (np.asarray(x) @ ls_clean)
        opt_s, dd_lb, dd_ub, delta = directional_derivative(n0, E, x, rig, ls_clean, max_iter=200)
        if dd_lb > best_dd + 1e-6:
            best_dd = dd_lb
            print(f"[{name}] n0={n0} OPT*={opt_s:.6f} NEW BEST dir_deriv={dd_lb:.6f} (ub {dd_ub:.6f})", flush=True)
        if dd_lb > 4.0 / 3.0 + 1e-6:
            print(f"!!! ALERT DIR_DERIV > 4/3 ON {name}: {dd_lb:.7f}", flush=True)
            json.dump({'name': name, 'n0': n0, 'E': E, 'x': list(map(float, x)),
                       'l_star': list(map(float, ls_clean)), 'delta': list(map(float, delta)),
                       'opt_star': opt_s, 'dir_deriv': dd_lb},
                      open(os.path.join(out_dir, f'ALERT_dd_{name}.json'), 'w'))
        rows.append((name, n0, len(E), opt_s, dd_lb, dd_ub))

    with open(tsv_path, 'w') as fo:
        fo.write("# name\tn0\tm\tOPT_star\tdd_lb\tdd_ub\n")
        for r in sorted(rows, key=lambda r: -r[4]):
            fo.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]:.6f}\t{r[4]:.6f}\t{r[5]:.6f}\n")
    print(f"DONE dir_deriv: {len(rows)} instances in {time.time()-t0:.1f}s, max dir_deriv={best_dd:.6f}", flush=True)


if __name__ == '__main__':
    main()
