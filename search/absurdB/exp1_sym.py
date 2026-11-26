"""Exp1: highly symmetric cubic supports (generalized Petersen, flower snarks, nonham 18/20) as half-integral
rigid templates (M rigid x=1, 2-factor x=1/2), beyond the exhaustive n0<=16 range."""
import sys
import random
import networkx as nx
from common import report, np

out = open('out/exp1_sym.txt', 'a')


def gp(n, k):
    E = [(i, (i + 1) % n) for i in range(n)] + [(n + i, n + (i + k) % n) for i in range(n)] + [(i, n + i) for i in range(n)]
    E = [tuple(sorted(e)) for e in E]
    return 2 * n, sorted(set(E))


def flower(k):
    # J_k: vertices a_i,b_i,c_i,d_i; a_i center joined to b_i,c_i,d_i; b-cycle; c,d form one 2k-cycle
    A = lambda i: 4 * i; B = lambda i: 4 * i + 1; C = lambda i: 4 * i + 2; D = lambda i: 4 * i + 3  # noqa
    E = []
    for i in range(k):
        j = (i + 1) % k
        E += [(A(i), B(i)), (A(i), C(i)), (A(i), D(i)), (B(i), B(j))]
        if i < k - 1:
            E += [(C(i), C(j)), (D(i), D(j))]
        else:
            E += [(C(i), D(0)), (D(i), C(0))]
    return 4 * k, sorted(tuple(sorted(e)) for e in E)


def perfect_matchings_sample(n0, E, cnt, seed):
    G = nx.Graph(); G.add_edges_from(E)
    rng = random.Random(seed)
    res = set()
    for _ in range(cnt * 20):
        H = G.copy()
        for (a, b) in H.edges:
            H[a][b]['weight'] = rng.random()
        Mt = nx.max_weight_matching(H, maxcardinality=True)
        if len(Mt) * 2 == n0:
            res.add(frozenset(tuple(sorted(e)) for e in Mt))
        if len(res) >= cnt:
            break
    return list(res)


def run(tag, n0, E, M, svals):
    x = [1.0 if e in M else 0.5 for e in E]
    return report(tag, n0, E, x, svals=svals, out=out)


if __name__ == '__main__':
    which = sys.argv[1]
    svals = tuple(float(s) for s in sys.argv[2].split(',')) if len(sys.argv) > 2 else (0.0, 0.3)
    if which == 'gp':
        for n, k in [(9, 2), (9, 4), (10, 3), (11, 2), (12, 5), (13, 5), (15, 4)]:
            n0, E = gp(n, k)
            spokes = {tuple(sorted((i, n + i))) for i in range(n)}
            run(f'GP({n},{k}) spokes', n0, E, spokes, svals)
            for j, M in enumerate(perfect_matchings_sample(n0, E, 3, 1)):
                if set(M) != spokes:
                    run(f'GP({n},{k}) pm{j}', n0, E, set(M), svals)
    elif which == 'flower':
        for k in (5, 7):
            n0, E = flower(k)
            for j, M in enumerate(perfect_matchings_sample(n0, E, 6, 2)):
                run(f'J{k} pm{j}', n0, E, set(M), svals)
