#!/usr/bin/env python3
"""ATSP -> STSP encoding with RIGID in/out arms (Santos-style lifting of an easier-to-violate relative).
Half-integral ATSP LP point x = (sigma1 + sigma2)/2 (two derangements / cycle covers) on n cities becomes a symmetric
cubic template on 2n vertices: rigid arm v_in -- v_out (x=1), half-edges v_out -- sigma_k(v)_in (x=1/2).
Bipartite in/out structure + rigid arms force Hamiltonian tours to respect arc directions; reversals cost extra.
ATSP half-integral gap exceeds 4/3 from n=9 (11/8); encoded n0 = 18 is beyond all symmetric verification.
usage: atsp_encode.py n samples seed out.tsv"""
import os
import random
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'engine'))
import numpy as np  # noqa: E402
import clean_cert  # noqa: E402
import core  # noqa: E402
import rigid  # noqa: E402


def derangement(n, rng):
    while True:
        p = list(range(n))
        rng.shuffle(p)
        if all(p[i] != i for i in range(n)):
            return p


def encode(n, s1, s2):
    # in-vertex of city v = v, out-vertex = n + v
    E, x, rig = [], [], []
    for v in range(n):
        rig.append(len(E)); E.append((v, n + v)); x.append(1.0)
    for v in range(n):
        for s in (s1, s2):
            E.append((min(n + v, s[v]), max(n + v, s[v]))); x.append(0.5)
    return 2 * n, E, x, rig


if __name__ == "__main__":
    n, samples, seed, out = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    rng = random.Random(seed)
    best, nc, nu, nf = 0.0, 0, 0, 0
    with open(out, "a") as fo:
        for it in range(samples):
            s1 = derangement(n, rng)
            s2 = derangement(n, rng)
            if any(s1[v] == s2[v] for v in range(n)):
                continue
            n0, E, x, rig = encode(n, s1, s2)
            W = np.zeros((n0, n0))
            for (a, b), v in zip(E, x):
                W[a, b] += v
                W[b, a] += v
            if core.mincut_float(n0, W)[0] < 2 - 1e-9:
                continue
            nf += 1
            cm, _, _ = clean_cert.clean_mass(n0, E, rig)
            if cm is not None and cm >= 1 - 1e-9:
                nc += 1
                continue
            nu += 1
            lb, ub, l = rigid.Template(n0, E, x, set(rig)).gap(max_iter=300)
            fo.write(f"{it}\t{lb:.9f}\t{ub:.9f}\t{s1}\t{s2}\n")
            fo.flush()
            if lb > best + 1e-9:
                best = lb
                print(f"n={n} it {it}: uncertified, rigid gap {lb:.6f} (ub {ub:.6f}) [feasible {nf} cert {nc} unc {nu}]", flush=True)
            if lb > 4 / 3 + 1e-6:
                print(f"!!! ABOVE 4/3: n={n} s1={s1} s2={s2} gap {lb:.9f}", flush=True)
    print(f"done n={n}: feasible {nf}, certified {nc}, uncertified {nu}, best {best}")
