#!/usr/bin/env python3
"""Workstream 2C: Non-prism skew 4-port complementary pairing & positive-fractional-share gluing.

1. Validates glue4.gap(..., min_frac_share=0.35) vs rigid.Template.gap(min_frac_share=0.35).
2. Streams ports.json keeping ONLY the 7 target skew port types to minimize RAM (<1.2 GiB).
3. Filters out hidden-prism pieces (3-arm internal cuts isolating >=3 vertices).
4. Profiles each non-prism piece with a 6D fractional-length port-bias vector, pairs pieces with
   complementary biases across valid permutations, evaluates min_frac_share=0.35, and checks
   min_frac_share=0.0 on any pair >= 1.24.
"""
import itertools
import json
import math
import os
import random
import sys
import time
from collections import defaultdict
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(ROOT, 'engine'))

import glue4  # noqa: E402
import rigid  # noqa: E402

TARGET_TYPES = [
    '1/4/1/4/3/4/3/4',
    '1/4/1/2/1/2/3/4',
    '1/4/1/4/1/2/1',
    '1/6/1/3/1/2/1',
    '1/6/1/2/1/2/5/6',
    '1/3/1/3/2/3/2/3',
    '1/3/1/2/1/2/2/3',
]


def to_piece(d):
    x = [float(Fraction(s)) for s in d['x']]
    return glue4.Piece4(d['m'], d['E'], x, d['terms'])


def validate_min_frac(pieces_by_type):
    rng = random.Random(99)
    checked = 0
    for pt in TARGET_TYPES:
        plist = pieces_by_type.get(pt, [])
        small = [d for d in plist if d['m'] <= 10]
        if not small:
            continue
        da, db = rng.choice(small), rng.choice(small)
        pA, pB = to_piece(da), to_piece(db)
        pw = [float(Fraction(s)) for s in da['pweights']]
        perms = valid_perms(da['pweights'])
        perm = rng.choice(perms)
        lb_g, ub_g, _ = glue4.gap(pA, pB, perm, pw, max_iter=300, tol=1e-7, min_frac_share=0.35)
        n, E, x, rig = glue4.build_composite_graph(pA, pB, perm, pw)
        lb_r, ub_r, _ = rigid.Template(n, E, x, rig).gap(max_iter=300, tol=1e-7, min_frac_share=0.35)
        diff = abs(lb_g - lb_r)
        print(f"[VAL min_frac] {pt}: glue4={lb_g:.6f} vs rigid={lb_r:.6f} diff={diff:.2e}", flush=True)
        if diff > 1e-5:
            raise RuntimeError(f"min_frac_share mismatch: {diff}")
        checked += 1
        if checked >= 3:
            break
    print("[SELF-TEST OK] glue4 min_frac_share=0.35 matches rigid.Template.", flush=True)


def valid_perms(pweights):
    out = []
    for p in itertools.permutations(range(4)):
        if all(pweights[p[i]] == pweights[i] for i in range(4)):
            out.append(list(p))
    return out


def has_internal_3arm_cut(d):
    """True if 3 internal x=1 edges separate a component with >=3 vertices and 0 terminals (hidden prism hub)."""
    x = [Fraction(s) for s in d['x']]
    ones = [i for i, w in enumerate(x) if w == 1]
    if len(ones) < 3:
        return False
    m = d['m']
    E = d['E']
    tset = set(d['terms'])
    for e1, e2, e3 in itertools.combinations(ones, 3):
        cut = {e1, e2, e3}
        adj = [[] for _ in range(m)]
        for i, (u, v) in enumerate(E):
            if i not in cut:
                adj[u].append(v)
                adj[v].append(u)
        comp = [-1] * m
        comps = []
        for s in range(m):
            if comp[s] == -1:
                comp[s] = len(comps)
                q = [s]
                for v in q:
                    for w in adj[v]:
                        if comp[w] == -1:
                            comp[w] = comp[s]
                            q.append(w)
                comps.append(q)
        if len(comps) != 2:
            continue
        for cverts in comps:
            if len(cverts) >= 3 and not (tset & set(cverts)):
                return True
    return False


def piece_profile(d, rmask_p):
    """Return 6D port-bias vector on uniform fractional internal lengths + Piece4 object."""
    p = to_piece(d)
    fr = np.array([0.0 if i in p.rigid else p.x[i] for i in range(p.m)])
    if fr.sum() < 1e-9:
        return None, None
    l_frac = np.where(fr > 0, 1.0 / fr.sum(), 0.0)
    res = p.eval_all(l_frac)

    def min_over(O_mask, A_mask):
        best = 1e9
        for (om, am, sig), (v, _) in res.items():
            if om == O_mask and am == A_mask:
                if v < best:
                    best = v
        return best if best < 1e8 else 2.0

    # Canonical A_mask containing rigid ports and minimal active ports
    def best_A(O_mask):
        am = O_mask | rmask_p
        return am if am != 0 else 0b0001

    v_0 = min_over(0, best_A(0))
    v_01 = min_over(0b0011, 0b0011 | rmask_p)
    v_23 = min_over(0b1100, 0b1100 | rmask_p)
    v_02 = min_over(0b0101, 0b0101 | rmask_p)
    v_13 = min_over(0b1010, 0b1010 | rmask_p)
    v_all = res.get((0b1111, 0b1111, (0b1111,)), (res.get((0, 0b1111, (0b1111,)), (2.0,))[0],))[0]
    # Connected vs split penalty at A=0b1111, O=0b1100 (or O=0)
    O_ref = 0b1100 if (0b1100, 0b1111, (0b1111,)) in res else 0
    vc = res.get((O_ref, 0b1111, (0b1111,)), (2.0,))[0]
    split_vals = [v for (om, am, sig), (v, _) in res.items() if om == O_ref and am == 0b1111 and len(sig) >= 2]
    vs = min(split_vals) if split_vals else vc
    vec = np.array([v_0, v_01 - v_23, v_02 - v_13, v_all, vc - vs, v_23], dtype=float)
    return vec, p


def main():
    t0 = time.time()
    ports_path = os.path.join(HERE, 'out', 'ports.json')
    print(f"Loading target types from {ports_path}...", flush=True)
    with open(ports_path) as f:
        all_pieces = json.load(f)

    target_set = set(TARGET_TYPES)
    by_type = defaultdict(list)
    for d in all_pieces:
        if d['ptype'] in target_set:
            by_type[d['ptype']].append(d)
    del all_pieces  # release memory right away!
    print({pt: len(by_type[pt]) for pt in TARGET_TYPES}, flush=True)

    validate_min_frac(by_type)

    rng = random.Random(2026)
    out_dir = os.path.join(HERE, 'out')
    os.makedirs(out_dir, exist_ok=True)
    tsv_path = os.path.join(out_dir, 'nonprism_results.tsv')

    best_f35 = 0.0
    best_f00 = 0.0
    rows_out = []

    for pt in TARGET_TYPES:
        plist = by_type[pt]
        if not plist:
            continue
        pw = [float(Fraction(s)) for s in plist[0]['pweights']]
        rmask_p = sum(1 << i for i, w in enumerate(pw) if w > 1.0 - 1e-7)
        perms = valid_perms(plist[0]['pweights'])

        # Prioritize NHI internal edges and m >= 8, sample up to 500
        def is_nhi_piece(d):
            return any(Fraction(s).denominator > 2 for s in d['x'])

        nhi_list = [d for d in plist if is_nhi_piece(d) and d['m'] >= 7]
        hi_list = [d for d in plist if not is_nhi_piece(d) and d['m'] >= 8]
        cand_pool = (rng.sample(nhi_list, min(350, len(nhi_list))) +
                     rng.sample(hi_list, min(200, len(hi_list))))
        if not cand_pool:
            cand_pool = plist[:min(400, len(plist))]

        profiled = []
        skipped_prism = 0
        for d in cand_pool:
            if has_internal_3arm_cut(d):
                skipped_prism += 1
                continue
            vec, p = piece_profile(d, rmask_p)
            if vec is not None:
                profiled.append((vec, d, p))

        if len(profiled) < 4:
            print(f"[{pt}] too few non-prism pieces ({len(profiled)}, skipped {skipped_prism})", flush=True)
            continue

        V = np.array([x[0] for x in profiled])
        V_norm = (V - V.mean(0)) / np.maximum(V.std(0), 1e-6)

        # Pick diverse extreme pieces along 6 basis directions & opposite axes
        chosen_idx = set()
        for dim in range(V_norm.shape[1]):
            order = np.argsort(V_norm[:, dim])
            for k in list(order[:3]) + list(order[-3:]):
                chosen_idx.add(int(k))
        # Plus random extras up to 24
        rest = [i for i in range(len(profiled)) if i not in chosen_idx]
        if rest and len(chosen_idx) < 24:
            chosen_idx.update(rng.sample(rest, min(24 - len(chosen_idx), len(rest))))
        chosen = [profiled[i] for i in sorted(chosen_idx)]

        # Score candidate pairings (i, j, perm) by complementary bias vector dot product (more negative = better)
        # Map A's profile into approximate complementarity via anti-correlation of normalized vectors
        pair_cands = []
        for i in range(len(chosen)):
            vi = V_norm[sorted(chosen_idx)[i]]
            for j in range(i, len(chosen)):
                vj = V_norm[sorted(chosen_idx)[j]]
                comp_score = float(vi @ vj)  # smaller (more negative) => opposing extremes!
                pair_cands.append((comp_score, i, j))
        pair_cands.sort(key=lambda t: t[0])

        tested = 0
        pt_best35 = 0.0
        for _, i, j in pair_cands[:35]:
            _, da, pA = chosen[i]
            _, db, pB = chosen[j]
            for perm in perms[:4]:
                lb35, ub35, l35 = glue4.gap(pA, pB, perm, pw, max_iter=250, tol=1e-6, min_frac_share=0.35)
                tested += 1
                if lb35 > pt_best35:
                    pt_best35 = lb35
                if lb35 > best_f35 + 1e-6:
                    best_f35 = lb35
                    print(f"[{pt}] {da['src']}+{db['src']} perm={perm} NEW BEST f35={lb35:.6f}/{ub35:.6f}", flush=True)
                lb00, ub00, fs00 = -1.0, -1.0, -1.0
                if lb35 >= 1.24:
                    lb00, ub00, l00 = glue4.gap(pA, pB, perm, pw, max_iter=300, tol=1e-7, min_frac_share=0.0)
                    x_all = np.concatenate([pA.x, pB.x, np.asarray(pw, float)])
                    rig_all = set(pA.rigid) | {pA.m + k for k in pB.rigid} | {pA.m + pB.m + k for k, w in enumerate(pw) if w > 1 - 1e-7}
                    fs00 = float(sum(x_all[k] * l00[k] for k in range(len(x_all)) if k not in rig_all))
                    if lb00 > best_f00 + 1e-6:
                        best_f00 = lb00
                        print(f"  -> unconstrained f00={lb00:.6f}/{ub00:.6f} frac_share={fs00:.3f}", flush=True)
                    if lb00 > 4.0 / 3.0 + 1e-6:
                        print(f"!!! ABOVE 4/3 NONPRISM SKEW4: {pt} {da['src']}+{db['src']} perm={perm} gap={lb00:.7f}", flush=True)
                        json.dump({'ptype': pt, 'srcA': da['src'], 'srcB': db['src'], 'perm': perm,
                                   'pA': da, 'pB': db, 'l': list(map(float, l00)), 'gap': lb00, 'fs': fs00},
                                  open(os.path.join(out_dir, f'ABOVE_nonprism_{tested}.json'), 'w'))
                rows_out.append((pt, str(da['src']), str(db['src']), str(perm), pA.m, pB.m,
                                 lb35, ub35, lb00, ub00, fs00))
        print(f"[{pt}] skipped_prism={skipped_prism}/{len(cand_pool)} profiled={len(profiled)} "
              f"glued={tested} best_f35={pt_best35:.6f} ({time.time()-t0:.1f}s)", flush=True)

    rows_out.sort(key=lambda r: (-r[6], -r[8]))
    with open(tsv_path, 'w') as fo:
        fo.write("# ptype\tsrcA\tsrcB\tperm\tmA\tmB\tlb_f35\tub_f35\tlb_f00\tub_f00\tfs00\n")
        for r in rows_out:
            fo.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]}\t{r[4]}\t{r[5]}\t"
                     f"{r[6]:.6f}\t{r[7]:.6f}\t{r[8]:.6f}\t{r[9]:.6f}\t{r[10]:.4f}\n")
    print(f"DONE scan_nonprism: {len(rows_out)} pairs in {time.time()-t0:.1f}s, "
          f"best_f35={best_f35:.6f} best_f00={best_f00:.6f}", flush=True)


if __name__ == '__main__':
    main()
