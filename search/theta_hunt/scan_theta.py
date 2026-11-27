"""Scan non-half-integral theta-cyclic and heterogeneous-theta templates.

Usage:
  scan_theta.py <template_file> <mode> <out_tsv> [start] [step]
Modes:
  all    : uniform theta in {1/3, 2/5, 1/4, 3/8} + heterogeneous mixes (for t12, t14, sq4, sq5)
  t16_u  : uniform theta in {1/3, 1/4} on even-cycle templates of t16 (fast disconnected-1/4 + uncertified scan)
  t16_h  : heterogeneous (1/2 + 1/4, 1/2 + 1/3) on multi-cycle templates of t16
"""
import itertools
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(ROOT, 'engine'))
sys.path.insert(0, os.path.join(ROOT, 'search', 'gadgethunt'))

import common  # noqa: E402
import rigid  # noqa: E402
import glaw  # noqa: E402
from util import interior_mask  # noqa: E402
from tscan import whash  # noqa: E402


def eval_uncertified(n, E, M, x, idx, tag):
    """Run exact rigid-limit gap + 2-terminal gadget laws on an uncertified (n, E, M, x)."""
    t = rigid.Template(n, E, x, M)
    lb, ub, l_best = t.gap(max_iter=400, tol=1e-7)
    max_law2p = 0.0
    max_pmax = 0.0
    max_int20 = 0.0
    hs = set()
    for k in sorted(M):
        h = whash(n, E, x, k)
        if h in hs:
            continue
        hs.add(h)
        g = glaw.gadget_from_sep(n, E, x, k)
        l2p = g.maximize(a=(2, 1, 0))[0]
        pmax = g.maximize(a=(1, 0, 0))[0]
        max_law2p = max(max_law2p, l2p)
        max_pmax = max(max_pmax, pmax)
    return lb, ub, max_law2p, max_pmax, 0.0


def gen_configs(cycles, mode):
    """Yield (label, thetas, signs) for a cycle decomposition."""
    k = len(cycles)
    even_idx = [i for i, c in enumerate(cycles) if len(c) % 2 == 0]
    if not even_idx:
        return
    if mode == 'all':
        if len(even_idx) == k:
            for th, th_s in [(1/3, '1/3'), (2/5, '2/5'), (1/4, '1/4'), (3/8, '3/8')]:
                for signs in itertools.product((0, 1), repeat=k):
                    yield f"u_{th_s}", [th] * k, list(signs)
        if k >= 2:
            for th, th_s in [(1/4, '1/4'), (1/3, '1/3')]:
                # assign th to subset of even cycles (nonempty, and not all if all are even so at least one 1/2 remains)
                for mask in range(1, 1 << len(even_idx)):
                    chosen = {even_idx[b] for b in range(len(even_idx)) if mask >> b & 1}
                    if len(chosen) == k:
                        continue
                    thetas = [th if i in chosen else 0.5 for i in range(k)]
                    chosen_list = sorted(chosen)
                    for bits in itertools.product((0, 1), repeat=len(chosen_list)):
                        signs = [0] * k
                        for ci, b in zip(chosen_list, bits):
                            signs[ci] = b
                        yield f"h_{th_s}_{len(chosen)}", thetas, signs
    elif mode == 't16_u':
        if len(even_idx) == k:
            for th, th_s in [(1/3, '1/3'), (1/4, '1/4')]:
                for signs in itertools.product((0, 1), repeat=k):
                    yield f"u_{th_s}", [th] * k, list(signs)
    elif mode == 't16_q4_disc':
        if len(even_idx) == k:
            for signs in itertools.product((0, 1), repeat=k):
                yield "q4_disc", [0.25] * k, list(signs)
    elif mode == 't16_h':
        if k >= 2:
            for th, th_s in [(1/4, '1/4'), (1/3, '1/3')]:
                for mask in range(1, 1 << len(even_idx)):
                    chosen = {even_idx[b] for b in range(len(even_idx)) if mask >> b & 1}
                    if len(chosen) == k:
                        continue
                    thetas = [th if i in chosen else 0.5 for i in range(k)]
                    chosen_list = sorted(chosen)
                    for bits in itertools.product((0, 1), repeat=len(chosen_list)):
                        signs = [0] * k
                        for ci, b in zip(chosen_list, bits):
                            signs[ci] = b
                        yield f"h_{th_s}_{len(chosen)}", thetas, signs


def main():
    path = sys.argv[1]
    mode = sys.argv[2]
    out_path = sys.argv[3]
    start = int(sys.argv[4]) if len(sys.argv) > 4 else 0
    step = int(sys.argv[5]) if len(sys.argv) > 5 else 1
    os.makedirs(os.path.dirname(os.path.abspath(out_path)), exist_ok=True)
    done = set()
    if os.path.exists(out_path):
        with open(out_path) as f:
            for line in f:
                if not line.startswith('#') and line.strip():
                    done.add(int(line.split('\t')[0]))

    t0 = time.time()
    n_sep = 0
    n_uncert = 0
    n_heavy_disc = 0
    best_gap = 0.0
    best_l2p = 0.0
    best_int = 0.0

    with open(out_path, 'a') as fo:
        if os.path.getsize(out_path) == 0:
            fo.write("# idx\tlabel\tcm\theavy_comps\tlb\tub\tlaw2p\tpmax\tint20\tx_str\n")
        for idx, (n, E, M) in enumerate(common.read_templates(path)):
            if idx % step != start or idx in done:
                continue
            cycles = common.f_cycles(n, E, M)
            seen_keys = set()
            any_written = False
            for label, thetas, signs in gen_configs(cycles, mode):
                x = common.assign_theta(n, E, M, cycles, thetas, signs)
                hc = len(common.heavy_components(n, E, M, x))
                if mode == 't16_q4_disc' and hc <= 1:
                    continue
                if not common.is_sep_feasible(n, E, x):
                    continue
                key = common.canonical_x_key(n, E, x)
                if key in seen_keys:
                    continue
                seen_keys.add(key)
                n_sep += 1
                if hc > 1:
                    n_heavy_disc += 1
                cm, npms, ncl = common.gen_clean_mass(n, E, M, x)
                if cm < 1.0 - 1e-9:
                    n_uncert += 1
                    lb, ub, l2p, pmax, int20 = eval_uncertified(n, E, M, x, idx, label)
                    best_gap = max(best_gap, lb)
                    best_l2p = max(best_l2p, l2p)
                    best_int = max(best_int, int20)
                    xs = ','.join(f"{v:.6g}" for v in x)
                    fo.write(f"{idx}\t{label}\t{cm:.6f}\t{hc}\t{lb:.7f}\t{ub:.7f}\t{l2p:.7f}\t{pmax:.7f}\t{int20:.7f}\t{xs}\n")
                    fo.flush()
                    any_written = True
                    if lb > 1.333334 or l2p > 4.000001 or pmax > 1.500001:
                        print(f"!!! ALERT idx={idx} {label} lb={lb:.6f} law2p={l2p:.6f} pmax={pmax:.6f} int20={int20:.6f}",
                              flush=True)
            if not any_written:
                fo.write(f"{idx}\tCERT_ALL\t1.0\t0\t0\t0\t0\t0\t0\t\n")
            if (idx // step) % 50 == 0:
                print(f"[{os.path.basename(path)} {mode} s={start}] idx={idx} sep={n_sep} heavy_disc={n_heavy_disc} "
                      f"uncert={n_uncert} best_gap={best_gap:.6f} law2p={best_l2p:.6f} int20={best_int:.6f} "
                      f"({time.time()-t0:.1f}s)", flush=True)
    print(f"DONE {os.path.basename(path)} {mode} s={start}: sep={n_sep} heavy_disc={n_heavy_disc} "
          f"uncert={n_uncert} best_gap={best_gap:.6f} law2p={best_l2p:.6f} int20={best_int:.6f} ({time.time()-t0:.1f}s)",
          flush=True)


if __name__ == '__main__':
    main()
