#!/usr/bin/env python3
"""Validate poracle4/glue4 against rigid.Template, score skew 4-port pieces, and run 4-port gluing scans."""
import itertools
import json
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


def load_pieces(path):
    with open(path) as f:
        data = json.load(f)
    return data


def to_piece(d):
    x = [float(Fraction(s)) for s in d['x']]
    return glue4.Piece4(d['m'], d['E'], x, d['terms'])


def validate_random(pieces, count=5):
    by_type = defaultdict(list)
    for d in pieces:
        if d['m'] <= 10:
            by_type[d['ptype']].append(d)
    rng = random.Random(42)
    target_types = ['1/4/1/4/3/4/3/4', '1/4/1/2/1/2/3/4', '1/4/1/4/1/2/1', '1/3/1/3/2/3/2/3', '1/3/1/3/1/3/1']
    picked = []
    for pt in target_types:
        if len(by_type[pt]) >= 1:
            a = rng.choice(by_type[pt])
            b = rng.choice(by_type[pt])
            picked.append((a, b))
    while len(picked) < count:
        pt = rng.choice([k for k, v in by_type.items() if v])
        picked.append((rng.choice(by_type[pt]), rng.choice(by_type[pt])))

    for idx, (da, db) in enumerate(picked[:count]):
        pA = to_piece(da)
        pB = to_piece(db)
        pw = [float(Fraction(s)) for s in da['pweights']]
        # value-preserving random perm
        groups = defaultdict(list)
        for i, w in enumerate(da['pweights']):
            groups[w].append(i)
        perm = [0] * 4
        for w, idxs in groups.items():
            idxs2 = list(idxs)
            rng.shuffle(idxs2)
            for i, j in zip(idxs, idxs2):
                perm[i] = j
        lb_g, ub_g, _ = glue4.gap(pA, pB, perm, pw, max_iter=300, tol=1e-7)
        n, E, x, rig = glue4.build_composite_graph(pA, pB, perm, pw)
        lb_r, ub_r, _ = rigid.Template(n, E, x, rig).gap(max_iter=300, tol=1e-7)
        diff = abs(lb_g - lb_r)
        print(f"val[{idx}] {da['ptype']} m=({da['m']},{db['m']}) perm={perm}: "
              f"glue4={lb_g:.7f} (ub {ub_g:.7f}) vs rigid={lb_r:.7f} (ub {ub_r:.7f}) diff={diff:.2e}", flush=True)
        if diff > 1e-5:
            raise RuntimeError(f"MISMATCH on val[{idx}]: {diff}")


def valid_perms(pweights):
    """All permutations of 0..3 preserving pweights."""
    out = []
    for p in itertools.permutations(range(4)):
        if all(pweights[p[i]] == pweights[i] for i in range(4)):
            out.append(list(p))
    return out


def piece_pressure(d):
    """Fast heuristic pressure score on uniform internal lengths using only 2 direct poracle4 queries."""
    p = to_piece(d)
    m = p.m
    l_unif = np.ascontiguousarray(np.ones(m) / p.x.sum(), dtype=float)
    order = (glue4.ctypes.c_int * m)(*np.argsort(l_unif, kind='stable').tolist())
    lp = l_unif.ctypes.data_as(glue4._P(glue4.ctypes.c_double))
    pw = [float(Fraction(s)) for s in d['pweights']]
    rmask = sum(1 << i for i, w in enumerate(pw) if w > 1 - 1e-7)
    heavy_O = 0b1100
    heavy_A = heavy_O | rmask
    bm1 = (glue4.ctypes.c_int * 4)(heavy_A, 0, 0, 0)
    v_conn = glue4._lib.poracle4(
        p.n, p.m, p.eu, p.ev, lp, p.rmask, p.J0[heavy_O], p.c, p.basis,
        p.c_terms, heavy_A, 1, bm1, order, p.mult
    ) if p.J0[heavy_O] is not None else 0.0
    bm4 = (glue4.ctypes.c_int * 4)(0b1111, 0, 0, 0)
    v_all = glue4._lib.poracle4(
        p.n, p.m, p.eu, p.ev, lp, p.rmask, p.J0[0], p.c, p.basis,
        p.c_terms, 0b1111, 1, bm4, order, p.mult
    )
    return max(v_conn if v_conn < 1e200 else 0.0, v_all if v_all < 1e200 else 0.0)


def main():
    pieces = load_pieces(os.path.join(HERE, 'out', 'ports.json'))
    print(f"Loaded {len(pieces)} skew pieces", flush=True)
    if '--fast' not in sys.argv:
        validate_random(pieces, count=5)

    # Group by ptype
    by_type = defaultdict(list)
    for d in pieces:
        by_type[d['ptype']].append(d)

    skip1 = '--part2' in sys.argv
    out_path = os.path.join(HERE, 'out', 'glue_results_part2.tsv' if skip1 else 'glue_results.tsv')
    t0 = time.time()
    best_gap = 0.0
    total_glued = 0

    # Priority port types (explicit high-value skew types first, then other even-denom)
    explicit_prio = [
        '1/4/1/4/3/4/3/4', '1/4/1/2/1/2/3/4', '1/4/1/4/1/2/1',
        '1/6/1/3/1/2/1', '1/6/1/6/2/3/1', '1/3/1/2/1/2/2/3',
        '1/6/1/3/2/3/5/6', '1/6/1/2/1/2/5/6', '1/3/1/3/2/3/2/3',
    ]
    if skip1:
        prio = explicit_prio[1:]
        prio = [pt for pt in prio if pt != '1/4/1/4/1/2/1' and pt in by_type]
    else:
        prio_rank = {pt: i for i, pt in enumerate(explicit_prio)}
        prio = sorted(
            by_type.keys(),
            key=lambda pt: (
                0 if pt in prio_rank else 1,
                prio_rank.get(pt, 999),
                0 if any(Fraction(w).denominator % 2 == 0 for w in by_type[pt][0]['pweights']) else 1,
                -len(by_type[pt]),
            ),
        )

    rng = random.Random(123)
    with open(out_path, 'w') as fo:
        fo.write("# ptype\tsrcA\tsrcB\tperm\tmA\tmB\tlb\tub\n")
        for pt in prio:
            plist = by_type[pt]
            pw = [float(Fraction(w)) for w in plist[0]['pweights']]
            perms = valid_perms(plist[0]['pweights'])
            small = [d for d in plist if d['src'][0] <= 10]
            if len(plist) > 40:
                sample = plist if len(plist) <= 2500 else rng.sample(plist, 2500)
                scored = sorted(sample, key=lambda d: (-piece_pressure(d), d['m']))
                top = scored[:15]
            else:
                top = plist[:15]

            max_p = 25 if skip1 else 80
            cap_small = 12 if skip1 else (25 if pt == '1/3/1/3/1/3/1' else 35)
            pairs_to_run = []
            seen_pair = set()
            for i in range(len(small)):
                for j in range(i, len(small)):
                    key = (small[i]['key'], small[j]['key'])
                    if key not in seen_pair:
                        seen_pair.add(key)
                        pairs_to_run.append((small[i], small[j]))
                    if len(pairs_to_run) >= cap_small:
                        break
                if len(pairs_to_run) >= cap_small:
                    break
            if pt != '1/3/1/3/1/3/1':
                for i in range(len(top)):
                    for j in range(i, len(top)):
                        key = tuple(sorted((top[i]['key'], top[j]['key'])))
                        if key not in seen_pair:
                            seen_pair.add(key)
                            pairs_to_run.append((top[i], top[j]))
                        if len(pairs_to_run) >= max_p:
                            break
                    if len(pairs_to_run) >= max_p:
                        break

            if not pairs_to_run:
                continue

            pt_best = 0.0
            for da, db in pairs_to_run:
                pA = to_piece(da)
                pB = to_piece(db)
                # Deduplicate perms if A == B? Still cheap (<= 4 perms for skew ports!)
                for perm in perms:
                    lb, ub, _ = glue4.gap(pA, pB, perm, pw, max_iter=250, tol=1e-6)
                    total_glued += 1
                    pt_best = max(pt_best, lb)
                    if lb > best_gap:
                        best_gap = lb
                        print(f"[NEW BEST] {pt} {da['src']} + {db['src']} perm={perm} "
                              f"lb={lb:.6f} (ub {ub:.6f}) ({time.time()-t0:.1f}s)", flush=True)
                    if lb > 1.25 or lb > pt_best - 1e-6:
                        fo.write(f"{pt}\t{da['src']}\t{db['src']}\t{perm}\t{da['m']}\t{db['m']}\t{lb:.7f}\t{ub:.7f}\n")
                    if lb > 1.333334:
                        print(f"!!! BREAKTHROUGH 4-PORT: {pt} {da['src']} + {db['src']} perm={perm} lb={lb:.7f}",
                              flush=True)
                        fo.flush()
            fo.flush()
            print(f"ptype {pt:22s}: count={len(plist):5d} pairs={len(pairs_to_run):4d} perms={len(perms)} "
                  f"pt_best={pt_best:.6f} ({time.time()-t0:.1f}s)", flush=True)
            if time.time() - t0 > 360:
                print("Time budget reached for scan_glue, stopping cleanly.", flush=True)
                break
    print(f"scan_glue DONE total_glued={total_glued} best_gap={best_gap:.6f} ({time.time()-t0:.1f}s)")


if __name__ == '__main__':
    main()
