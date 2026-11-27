"""Explicit multi-component theta-cyclic & hybrid prism/donut grafts (n0 = 16..32)."""
import os
import random
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(ROOT, 'engine'))

import common  # noqa: E402
import rigid  # noqa: E402


def build_multicomp_theta(p, c_len, theta, mode='cycle', seed=0):
    """Build p components, each a c_len-cycle alternating M (x=1) and M_{1-theta} (x=1-theta).
    Then join the p vertices per component via a 1-regular matching (x=theta edges) across components.
    Note: c_len must be even >= 6 for theta=1/3 or >= 8 for theta=1/4."""
    rng = random.Random(seed)
    n = p * c_len
    E = []
    M = set()
    x = []
    # internal M and (1-theta) edges around each c_len-cycle
    for comp in range(p):
        off = comp * c_len
        for i in range(c_len):
            u, v = off + i, off + ((i + 1) % c_len)
            ei = len(E)
            E.append((u, v))
            if i % 2 == 0:
                M.add(ei)
                x.append(1.0)
            else:
                x.append(1.0 - theta)
    # connect components with theta-edges (1 edge per vertex)
    if mode == 'cycle':
        # pair comp i to comp i+1 with c_len/2 edges each
        half = c_len // 2
        for comp in range(p):
            nxt = (comp + 1) % p
            u_pool = [comp * c_len + 2 * j for j in range(half)]
            v_pool = [nxt * c_len + 2 * j + 1 for j in range(half)]
            rng.shuffle(v_pool)
            for u, v in zip(u_pool, v_pool):
                E.append((u, v))
                x.append(theta)
    elif mode == 'k4' and p == 4:
        # distribute c_len edges between the 6 pairs of components (each vertex gets 1 cross edge)
        # for c_len=6: 2 edges per pair of components; for c_len=8: 2-3 edges per pair
        slots = [[comp * c_len + i for i in range(c_len)] for comp in range(4)]
        for s in slots:
            rng.shuffle(s)
        pairs = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
        per_pair = c_len // 3
        for a, b in pairs:
            for _ in range(per_pair):
                u = slots[a].pop()
                v = slots[b].pop()
                E.append((min(u, v), max(u, v)))
                x.append(theta)
        rem = [v for s in slots for v in s]
        # pair remaining vertices across different components
        while rem:
            u = rem.pop(0)
            cand = [v for v in rem if v // c_len != u // c_len]
            if not cand:
                return None
            v = rng.choice(cand)
            rem.remove(v)
            E.append((min(u, v), max(u, v)))
            x.append(theta)
    else:
        # random cross-component matching
        verts = list(range(n))
        for _ in range(200):
            rng.shuffle(verts)
            pool = list(verts)
            pairs = []
            ok = True
            while pool:
                u = pool.pop()
                cand = [i for i, v in enumerate(pool) if v // c_len != u // c_len]
                if not cand:
                    ok = False
                    break
                j = rng.choice(cand)
                v = pool.pop(j)
                pairs.append((min(u, v), max(u, v)))
            if ok and len(set(pairs)) == len(pairs) and len(set(pairs) & set(E)) == 0:
                for e in pairs:
                    E.append(e)
                    x.append(theta)
                break
        else:
            return None
    if len(set(E)) != len(E):
        return None
    return n, E, M, x


def build_hybrid_graft(kind, seed=0):
    """Hybrid prism/donut grafts combining 1/2-cycles and 1/3 or 1/4 cycles (n0 = 18..24)."""
    # Use a 6-cycle (M + M_{2/3}) coupled via 1/3-edges to 1/2-triangles/squares?
    # Wait: vertex degrees in x=1 + x=2/3 + x=1/3 must sum to 2, so 1/3 edges must pair with 2/3 edges,
    # whereas 1/2-cycles pair with 1/2-edges or 1-edges!
    # So to couple a 1/2-cycle with a 1/3-cycle, the coupling edges are M-arms (x=1) and the cycles alternate
    # inside F! Wait: in a cubic graph (G, M), EVERY vertex has ONE M-edge and TWO F-edges;
    # the two F-edges at a vertex belong to the SAME F-cycle, so theta_i is constant per F-cycle!
    # Thus heterogeneous theta_i means: cycle C_1 alternates (1/2, 1/2), cycle C_2 alternates (theta, 1-theta),
    # and M-arms connect vertices of C_1 to C_2!
    rng = random.Random(seed)
    if kind == 'tri_6_6':
        # 2 triangles (size 3, 1/2) + 2 6-cycles (1/3, 2/3), n0 = 18
        lens = [3, 3, 6, 6]
        ths = [0.5, 0.5, 1/3, 1/3]
    elif kind == 'tri_8_8':
        # 2 triangles + 2 8-cycles (1/4, 3/4), n0 = 22
        lens = [3, 3, 8, 8]
        ths = [0.5, 0.5, 1/4, 1/4]
    elif kind == 'sq_8_8':
        # 2 squares (1/2) + 2 8-cycles (1/4, 3/4), n0 = 24
        lens = [4, 4, 8, 8]
        ths = [0.5, 0.5, 1/4, 1/4]
    elif kind == 'tri_12':
        # 2 triangles + 1 12-cycle (1/4, 3/4), n0 = 18
        lens = [3, 3, 12]
        ths = [0.5, 0.5, 1/4]
    else:
        raise ValueError(kind)

    n = sum(lens)
    E, x = [], []
    off = 0
    for L, th in zip(lens, ths):
        for i in range(L):
            E.append((off + i, off + (i + 1) % L))
            x.append(0.5 if th == 0.5 else (th if i % 2 == 0 else 1.0 - th))
        off += L
    # random M matching (no self-loops or parallel edges)
    for _ in range(200):
        verts = list(range(n))
        rng.shuffle(verts)
        M_edges = [(min(verts[2*i], verts[2*i+1]), max(verts[2*i], verts[2*i+1])) for i in range(n // 2)]
        if len(set(M_edges) & set(E)) == 0:
            M = set(range(len(E), len(E) + len(M_edges)))
            E2 = E + M_edges
            x2 = x + [1.0] * len(M_edges)
            return n, E2, M, x2
    return None


def main():
    part2 = '--part2' in sys.argv
    out_path = os.path.join(HERE, 'out', 'multicomp_part2.tsv' if part2 else 'multicomp.tsv')
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    t0 = time.time()
    if part2:
        configs = [
            ('th1/4_p2_rnd', lambda s: build_multicomp_theta(2, 8, 1/4, 'rand', s), 20),
            ('th1/4_p3_cyc', lambda s: build_multicomp_theta(3, 8, 1/4, 'cycle', s), 8),
            ('th1/4_p3_rnd', lambda s: build_multicomp_theta(3, 8, 1/4, 'rand', s), 8),
            ('th1/4_p4_rnd', lambda s: build_multicomp_theta(4, 8, 1/4, 'rand', s), 4),
            ('hyb_tri_6_6',  lambda s: build_hybrid_graft('tri_6_6', s), 20),
            ('hyb_tri_8_8',  lambda s: build_hybrid_graft('tri_8_8', s), 10),
            ('hyb_sq_8_8',   lambda s: build_hybrid_graft('sq_8_8', s), 6),
            ('hyb_tri_12',   lambda s: build_hybrid_graft('tri_12', s), 20),
        ]
    else:
        configs = [
            ('th1/3_p3_cyc', lambda s: build_multicomp_theta(3, 6, 1/3, 'cycle', s), 20),
            ('th1/3_p3_rnd', lambda s: build_multicomp_theta(3, 6, 1/3, 'rand', s), 30),
            ('th1/3_p4_k4',  lambda s: build_multicomp_theta(4, 6, 1/3, 'k4', s), 25),
            ('th1/3_p4_rnd', lambda s: build_multicomp_theta(4, 6, 1/3, 'rand', s), 25),
            ('th1/4_p2_rnd', lambda s: build_multicomp_theta(2, 8, 1/4, 'rand', s), 30),
            ('th1/4_p3_cyc', lambda s: build_multicomp_theta(3, 8, 1/4, 'cycle', s), 20),
            ('th1/4_p3_rnd', lambda s: build_multicomp_theta(3, 8, 1/4, 'rand', s), 20),
            ('th1/4_p4_rnd', lambda s: build_multicomp_theta(4, 8, 1/4, 'rand', s), 15),
            ('hyb_tri_6_6',  lambda s: build_hybrid_graft('tri_6_6', s), 30),
            ('hyb_tri_8_8',  lambda s: build_hybrid_graft('tri_8_8', s), 20),
            ('hyb_sq_8_8',   lambda s: build_hybrid_graft('sq_8_8', s), 15),
            ('hyb_tri_12',   lambda s: build_hybrid_graft('tri_12', s), 30),
        ]
    rows = []
    best_overall = 0.0
    with open(out_path, 'w') as fo:
        fo.write("# name\tseed\tn0\tfeasible\theavy_comps\tcm\tlb\tub\n")
        for name, gen, nseeds in configs:
            n_feas = 0
            n_uncert = 0
            b_lb = 0.0
            b_ub = 0.0
            for s in range(nseeds):
                res = gen(s)
                if res is None:
                    continue
                n, E, M, x = res
                if not common.is_sep_feasible(n, E, x):
                    continue
                n_feas += 1
                hc = len(common.heavy_components(n, E, M, x))
                cm = -2.0
                if n <= 20:
                    cm, _, _ = common.gen_clean_mass(n, E, M, x)
                if cm < 1.0 - 1e-9:
                    if cm >= -1.0:
                        n_uncert += 1
                    t = rigid.Template(n, E, x, M)
                    max_it = 300 if n <= 20 else 120
                    lb, ub, _ = t.gap(max_iter=max_it, tol=1e-6)
                    b_lb = max(b_lb, lb)
                    b_ub = max(b_ub, ub)
                    best_overall = max(best_overall, lb)
                    fo.write(f"{name}\t{s}\t{n}\t1\t{hc}\t{cm:.6f}\t{lb:.6f}\t{ub:.6f}\n")
                    fo.flush()
                    if lb > 1.333334:
                        print(f"!!! ALERT {name} s={s} lb={lb:.6f} ub={ub:.6f}", flush=True)
                else:
                    fo.write(f"{name}\t{s}\t{n}\t1\t{hc}\t{cm:.6f}\t0\t0\n")
            print(f"{name:14s}: feas={n_feas}/{nseeds} uncert={n_uncert} best_lb={b_lb:.6f} best_ub={b_ub:.6f} ({time.time()-t0:.1f}s)", flush=True)
            rows.append((name, n_feas, n_uncert, b_lb, b_ub))
    print(f"multicomp DONE best_lb={best_overall:.6f} in {time.time()-t0:.1f}s")


if __name__ == '__main__':
    main()
