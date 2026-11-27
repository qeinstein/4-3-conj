#!/usr/bin/env python3
"""Workstream 2A-1: 3-Terminal Connected Hub Law scan.

Tests whether any 3-terminal hub H (one side of a 3-edge cut of x=1 arms, 3 <= |H| <= 11)
violates the Connected Hub Law:
  H_conn = max_{l >= 0, x_H.l = 1} (c_conn(01) + c_conn(02) + c_conn(12)) / L_H <= 4
or achieves high mixed score:
  H_mix  = max_{l >= 0, x_H.l = 1} ((2/3)*sum c_conn + (1/3)*sum c_split) / L_H.

Uses libjoracle.so for c_conn (zmode=0) and libporacle4.so for c_split (nb=2).
"""
import ctypes
import itertools
import json
import math
import os
import sys
import time
from fractions import Fraction

import networkx as nx
import numpy as np
from scipy.optimize import linprog

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'search'))
sys.path.insert(0, os.path.join(ROOT, 'search', 'gadgethunt'))
sys.path.insert(0, os.path.join(ROOT, 'search', 'skew4'))

from run_bonndata import parse_boyd, iter_vertices  # noqa: E402
from util import read_templates  # noqa: E402
import glaw  # noqa: E402
import glue4  # noqa: E402

_P = ctypes.POINTER


class Hub3:
    def __init__(self, n, E, x, terms):
        self.n = int(n)
        self.E = [tuple(map(int, e)) for e in E]
        self.x = np.asarray(x, float)
        self.terms = [int(t) for t in terms]
        assert len(self.terms) == 3 and len(set(self.terms)) == 3
        self.m = len(self.E)
        assert self.n <= 14 and self.m <= 64
        self.rigid = {i for i, v in enumerate(self.x) if v > 1.0 - 1e-7}
        self.rmask = sum(1 << i for i in self.rigid)
        self.eu = (ctypes.c_int * self.m)(*[a for a, b in self.E])
        self.ev = (ctypes.c_int * self.m)(*[b for a, b in self.E])
        self.c_terms = (ctypes.c_int * 4)(self.terms[0], self.terms[1], self.terms[2], self.terms[2])
        self.mult = (ctypes.c_int * self.m)()

        # BFS tree and fundamental cycles
        adj = [[] for _ in range(self.n)]
        for ei, (a, b) in enumerate(self.E):
            adj[a].append((b, ei))
            adj[b].append((a, ei))
        par = {0: (None, None)}
        q = [0]
        for v in q:
            for w, ei in adj[v]:
                if w not in par:
                    par[w] = (v, ei)
                    q.append(w)
        if len(par) != self.n:
            raise ValueError("disconnected hub")
        tree = {par[v][1] for v in par if par[v][1] is not None}

        def path_mask(u, v):
            anc_u = []
            a = u
            while a is not None:
                anc_u.append(a)
                a = par[a][0]
            depth = {a: k for k, a in enumerate(anc_u)}
            mask = 0
            b = v
            while b not in depth:
                mask ^= 1 << par[b][1]
                b = par[b][0]
            a = u
            while a != b:
                mask ^= 1 << par[a][1]
                a = par[a][0]
            return mask

        basis = [path_mask(a, b) | (1 << ei) for ei, (a, b) in enumerate(self.E) if ei not in tree]
        self.c = len(basis)
        self.basis = (ctypes.c_uint64 * max(1, self.c))(*basis)
        self.J0 = {
            (0, 1): path_mask(self.terms[0], self.terms[1]),
            (0, 2): path_mask(self.terms[0], self.terms[2]),
            (1, 2): path_mask(self.terms[1], self.terms[2]),
        }

    def query_pair(self, l, a, b, split=False):
        l = np.ascontiguousarray(l, dtype=float)
        order = (ctypes.c_int * self.m)(*np.argsort(l, kind='stable').tolist())
        lp = l.ctypes.data_as(_P(ctypes.c_double))
        J0 = self.J0[(a, b)]
        if not split:
            v = glaw._lib.joracle(
                self.n, self.m, self.eu, self.ev, lp, self.rmask, J0, self.c, self.basis,
                0, self.terms[a], self.terms[b], order, self.mult
            )
            return float(v), np.array(self.mult[:], dtype=float)
        else:
            O_mask = (1 << a) | (1 << b)
            c_idx = 3 - a - b
            bm = (ctypes.c_int * 4)(O_mask, 1 << c_idx, 0, 0)
            v = glue4._lib.poracle4(
                self.n, self.m, self.eu, self.ev, lp, self.rmask, J0, self.c, self.basis,
                self.c_terms, 0b0111, 2, bm, order, self.mult
            )
            if v >= 1e200:
                raise RuntimeError("infeasible split query")
            return float(v), np.array(self.mult[:], dtype=float)

    def maximize(self, w_conn=1.0, w_split=0.0, min_frac_share=0.0, max_iter=350, tol=1e-7):
        """Maximize w_conn * sum c_conn + w_split * sum c_split over x.l = 1, l >= 0."""
        pairs = [(0, 1), (0, 2), (1, 2)]
        modes = []
        if w_conn != 0:
            for p in pairs:
                modes.append(('conn', p, w_conn))
        if w_split != 0:
            for p in pairs:
                modes.append(('split', p, w_split))
        K = len(modes)
        m = self.m
        rows = [[] for _ in range(K)]
        fr = np.array([0.0 if e in self.rigid else self.x[e] for e in range(m)])
        ar = np.array([self.x[e] if e in self.rigid else 0.0 for e in range(m)])
        if min_frac_share > 0 and fr.sum() > 0:
            if ar.sum() > 0:
                ln = np.where(fr > 0, min_frac_share / fr.sum(), (1.0 - min_frac_share) / ar.sum())
            else:
                ln = np.where(fr > 0, 1.0 / fr.sum(), 0.0)
        else:
            ln = np.ones(m) / self.x.sum()

        best, bl, ub = -np.inf, ln.copy(), np.inf
        lq = ln
        alpha = 0.5
        for it in range(max_iter):
            tot = 0.0
            for mi, (kind, (a, b), wt) in enumerate(modes):
                v, r = self.query_pair(lq, a, b, split=(kind == 'split'))
                rows[mi].append(r)
                tot += wt * v
            feasible = (min_frac_share <= 0) or (fr @ lq >= min_frac_share - 1e-7)
            if feasible and tot > best:
                best, bl = tot, lq.copy()

            nv = m + K
            A_list, b_list = [], []
            for mi in range(K):
                for r in rows[mi]:
                    row = np.zeros(nv)
                    row[:m] = -r
                    row[m + mi] = 1.0
                    A_list.append(row)
                    b_list.append(0.0)
            if min_frac_share > 0 and fr.sum() > 0:
                row = np.zeros(nv)
                row[:m] = -fr
                A_list.append(row)
                b_list.append(-min_frac_share)
            cobj = np.zeros(nv)
            for mi, (_, _, wt) in enumerate(modes):
                cobj[m + mi] = -wt
            bnds = [(0.0, None)] * m + [(0.0, 20.0)] * K
            Aeq = np.r_[self.x, np.zeros(K)][None, :]
            res = linprog(cobj, A_ub=np.array(A_list), b_ub=np.array(b_list),
                          A_eq=Aeq, b_eq=[1.0], bounds=bnds, method='highs')
            if res.status != 0:
                raise RuntimeError("hub LP failed: " + res.message)
            ub = -float(res.fun)
            ln = res.x[:m]
            if ub - best < tol:
                break
            lq = alpha * ln + (1.0 - alpha) * bl if it % 5 != 4 else ln
        return best, ub, bl


def self_test():
    # 1/2 triangle hub: n=3, all x=1/2, terms=[0,1,2]; sum(x)=1.5 so unnormalized l=1 gives L_H=1.5, c_conn=2, c_split=1
    h = Hub3(3, [(0, 1), (0, 2), (1, 2)], [0.5, 0.5, 0.5], [0, 1, 2])
    l = np.ones(3)
    for a, b in [(0, 1), (0, 2), (1, 2)]:
        vc, _ = h.query_pair(l, a, b, split=False)
        vs, _ = h.query_pair(l, a, b, split=True)
        assert abs(vc - 2.0) < 1e-9, f"tri c_conn={vc}"
        assert abs(vs - 1.0) < 1e-9, f"tri c_split={vs}"
    l5_norm = np.ones(3) / 1.5
    for a, b in [(0, 1), (0, 2), (1, 2)]:
        vc, _ = h.query_pair(l5_norm, a, b, split=False)
        vs, _ = h.query_pair(l5_norm, a, b, split=True)
        assert abs(vc - 4.0 / 3.0) < 1e-9 and abs(vs - 2.0 / 3.0) < 1e-9
    lb, ub, _ = h.maximize(w_conn=1.0, w_split=0.0)
    assert abs(lb - 4.0) < 1e-6 and abs(ub - 4.0) < 1e-6, f"tri H_conn={lb}/{ub}"
    lb_m, ub_m, _ = h.maximize(w_conn=2.0 / 3.0, w_split=1.0 / 3.0)
    assert abs(lb_m - 10.0 / 3.0) < 1e-6, f"tri H_mix={lb_m}"
    # Verify poracle4 nb=1 matches joracle zmode=0 on triangle and on a n=5 hub
    h5 = Hub3(5, [(0, 3), (3, 4), (4, 1), (4, 2), (3, 2), (1, 2)], [1.0, 0.5, 0.5, 0.5, 0.5, 0.5], [0, 1, 2])
    l5 = np.array([0.2, 0.3, 0.4, 0.1, 0.25, 0.35])
    l5 /= (h5.x @ l5)
    for a, b in [(0, 1), (0, 2), (1, 2)]:
        vc, _ = h5.query_pair(l5, a, b, split=False)
        order = (ctypes.c_int * h5.m)(*np.argsort(l5, kind='stable').tolist())
        lp = l5.ctypes.data_as(_P(ctypes.c_double))
        bm = (ctypes.c_int * 4)(0b0111, 0, 0, 0)
        vp = glue4._lib.poracle4(
            h5.n, h5.m, h5.eu, h5.ev, lp, h5.rmask, h5.J0[(a, b)], h5.c, h5.basis,
            h5.c_terms, 0b0111, 1, bm, order, h5.mult
        )
        assert abs(vc - vp) < 1e-12, f"joracle vs poracle4 mismatch: {vc} vs {vp}"
        vs, _ = h5.query_pair(l5, a, b, split=True)
        assert vs <= vc + 1e-12
    print("[SELF-TEST OK] 1/2-triangle H_conn=4.000000, H_mix=3.333333; joracle==poracle4 verified.", flush=True)


def hub_wl_hash(n, E, xf, terms):
    G = nx.Graph()
    tset = set(terms)
    for v in range(n):
        G.add_node(v, lab='T' if v in tset else 'I')
    for (u, v), w in zip(E, xf):
        G.add_edge(u, v, w=str(w))
    return nx.weisfeiler_lehman_graph_hash(G, node_attr='lab', edge_attr='w', iterations=4)


def extract_3hubs(n, E, xf, seen, src, min_n=3, max_n=11, max_c=14):
    ones = [i for i, w in enumerate(xf) if w == 1]
    if len(ones) < 3:
        return []
    out = []
    for e1, e2, e3 in itertools.combinations(ones, 3):
        cut = {e1, e2, e3}
        adj = [[] for _ in range(n)]
        for i, (u, v) in enumerate(E):
            if i not in cut:
                adj[u].append(v)
                adj[v].append(u)
        comp = [-1] * n
        comps = []
        for s in range(n):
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
        for side in comps:
            if not (min_n <= len(side) <= max_n):
                continue
            sset = set(side)
            terms_in = []
            ok = True
            for ei in cut:
                u, v = E[ei]
                if (u in sset) == (v in sset):
                    ok = False
                    break
                terms_in.append(u if u in sset else v)
            if not ok or len(set(terms_in)) != 3:
                continue
            vmap = {v: i for i, v in enumerate(sorted(side))}
            HE, Hxf = [], []
            for i, (u, v) in enumerate(E):
                if u in sset and v in sset:
                    HE.append((vmap[u], vmap[v]))
                    Hxf.append(xf[i])
            nh = len(side)
            c_rank = len(HE) - nh + 1
            if c_rank > max_c:
                continue
            hterms = [vmap[t] for t in terms_in]
            h = hub_wl_hash(nh, HE, Hxf, hterms)
            if h in seen:
                continue
            seen.add(h)
            out.append({
                'src': src,
                'n': nh,
                'm': len(HE),
                'c': c_rank,
                'E': HE,
                'x': [str(w) for w in Hxf],
                'terms': hterms,
                'key': h,
            })
    return out


def main():
    self_test()
    t0 = time.time()
    seen = set()
    hubs = []

    # 1. vertices8..11.txt (all)
    for nv in (8, 9, 10, 11):
        p = os.path.join(ROOT, 'data', 'bonndata', 'vertices', f'vertices{nv}.txt')
        cnt = 0
        for idx, line in iter_vertices(p):
            n, E, xf = parse_boyd(line, n=nv)
            got = extract_3hubs(n, E, xf, seen, f"v{nv}#{idx}")
            hubs.extend(got)
            cnt += len(got)
        print(f"v{nv}: +{cnt} unique 3-hubs (total {len(hubs)})", flush=True)

    # 2. vertices12.txt (all NHI + stride-15 HI, cap 2000 total)
    p12 = os.path.join(ROOT, 'data', 'bonndata', 'vertices', 'vertices12.txt')
    cnt_nhi = 0
    cnt_hi = 0
    for idx, line in iter_vertices(p12):
        n, E, xf = parse_boyd(line, n=12)
        if not any(v == 1 for v in xf):
            continue
        lcm = 1
        for v in xf:
            lcm = math.lcm(lcm, v.denominator)
        if lcm > 2:
            got = extract_3hubs(n, E, xf, seen, f"v12#{idx}")
            hubs.extend(got)
            cnt_nhi += len(got)
        elif idx % 15 == 0 and len(hubs) < 2200:
            got = extract_3hubs(n, E, xf, seen, f"v12h#{idx}")
            hubs.extend(got)
            cnt_hi += len(got)
        if len(hubs) >= 2400:
            break
    print(f"v12: +{cnt_nhi} NHI +{cnt_hi} HI unique 3-hubs (total {len(hubs)}) ({time.time()-t0:.1f}s)", flush=True)

    # 3. templates t12.txt and t14.txt
    for tname in ('t12.txt', 't14.txt'):
        tp = os.path.join(ROOT, 'results', 'templates', tname)
        cnt = 0
        for idx, (n, E, x) in enumerate(read_templates(tp)):
            xf = [Fraction(1) if v > 0.9 else Fraction(1, 2) for v in x]
            got = extract_3hubs(n, E, xf, seen, f"{tname}#{idx}")
            hubs.extend(got)
            cnt += len(got)
        print(f"{tname}: +{cnt} unique 3-hubs (total {len(hubs)})", flush=True)

    out_dir = os.path.join(HERE, 'out')
    os.makedirs(out_dir, exist_ok=True)
    tsv_path = os.path.join(out_dir, 'hub_laws.tsv')

    best_conn = 0.0
    best_conn_f50 = 0.0
    best_mix = 0.0
    best_mix_f50 = 0.0
    results = []

    for hi, hd in enumerate(hubs):
        x = [float(Fraction(s)) for s in hd['x']]
        hub = Hub3(hd['n'], hd['E'], x, hd['terms'])
        hc_lb, hc_ub, hl = hub.maximize(w_conn=1.0, w_split=0.0)
        hm_lb, hm_ub, hml = hub.maximize(w_conn=2.0 / 3.0, w_split=1.0 / 3.0)
        has_rig = len(hub.rigid) > 0
        if has_rig and hc_lb > 3.5:
            hcf_lb, hcf_ub, _ = hub.maximize(w_conn=1.0, w_split=0.0, min_frac_share=0.5)
        else:
            hcf_lb, hcf_ub = hc_lb, hc_ub
        if has_rig and hm_lb > 3.2:
            hmf_lb, hmf_ub, _ = hub.maximize(w_conn=2.0 / 3.0, w_split=1.0 / 3.0, min_frac_share=0.5)
        else:
            hmf_lb, hmf_ub = hm_lb, hm_ub

        if hc_lb > best_conn + 1e-6:
            best_conn = hc_lb
            print(f"[{hi}/{len(hubs)}] {hd['src']} NEW BEST H_conn={hc_lb:.6f}/{hc_ub:.6f} n={hd['n']} c={hd['c']} rig={len(hub.rigid)}", flush=True)
        if hcf_lb > best_conn_f50 + 1e-6 and has_rig:
            best_conn_f50 = hcf_lb
            print(f"[{hi}/{len(hubs)}] {hd['src']} NEW BEST H_conn_f50={hcf_lb:.6f}", flush=True)
        if hm_lb > best_mix + 1e-6:
            best_mix = hm_lb
            print(f"[{hi}/{len(hubs)}] {hd['src']} NEW BEST H_mix={hm_lb:.6f}/{hm_ub:.6f} n={hd['n']} c={hd['c']} rig={len(hub.rigid)}", flush=True)

        if hc_lb > 4.0 + 1e-6 or hm_lb > 4.0 + 1e-6:
            print(f"!!! HUB LAW VIOLATION {hd['src']}: H_conn={hc_lb:.7f} H_mix={hm_lb:.7f}", flush=True)

        frac_share_hc = sum(x[e] * hl[e] for e in range(hub.m) if e not in hub.rigid)
        results.append((hc_lb, hc_ub, hcf_lb, hm_lb, hmf_lb, frac_share_hc, len(hub.rigid), hd))
        if (hi + 1) % 300 == 0:
            print(f"progress {hi+1}/{len(hubs)} ({time.time()-t0:.1f}s) best H_conn={best_conn:.6f} H_mix={best_mix:.6f}", flush=True)

    results.sort(key=lambda r: (-r[0], -r[3]))
    with open(tsv_path, 'w') as fo:
        fo.write("# src\tn\tm\tc\tnrig\tH_conn\tH_conn_ub\tH_conn_f50\tH_mix\tH_mix_f50\tfrac_share_hc\n")
        for hc_lb, hc_ub, hcf_lb, hm_lb, hmf_lb, fs, nr, hd in results[:400]:
            fo.write(f"{hd['src']}\t{hd['n']}\t{hd['m']}\t{hd['c']}\t{nr}\t"
                     f"{hc_lb:.6f}\t{hc_ub:.6f}\t{hcf_lb:.6f}\t{hm_lb:.6f}\t{hmf_lb:.6f}\t{fs:.4f}\n")

    # Save top 30 diverse hubs (including non-half-integral and rigid-free high H_conn) for dir_deriv.py
    top_hubs = []
    for hc_lb, hc_ub, hcf_lb, hm_lb, hmf_lb, fs, nr, hd in results[:60]:
        hd_copy = dict(hd)
        hd_copy['H_conn'] = hc_lb
        hd_copy['H_conn_f50'] = hcf_lb
        hd_copy['H_mix'] = hm_lb
        top_hubs.append(hd_copy)
    with open(os.path.join(out_dir, 'top_hubs.json'), 'w') as fj:
        json.dump(top_hubs, fj)

    print(f"DONE {len(hubs)} hubs in {time.time()-t0:.1f}s: "
          f"max H_conn={best_conn:.6f}, max H_conn_f50={best_conn_f50:.6f}, max H_mix={best_mix:.6f}", flush=True)


if __name__ == '__main__':
    main()
