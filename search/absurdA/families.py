"""Parametrised exotic metric families. Each family: (dim, gen(theta)->C) with theta in R^dim (log-scale-ish)."""
import itertools, numpy as np
from ev import graph_metric, metric_closure
from fractal import substitute, DIAMOND, LAAKSO


def _subst_weighted(T, depth, th):
    """recursive substitution; weight of template edge j at level L multiplied by exp(th[L*m+j])"""
    k, tedges = T
    m = len(tedges)
    edges = [(0, 1, 1.0)]
    n = 2
    for L in range(depth):
        new = []
        for (s, t, w) in edges:
            mp = {0: s, 1: t}
            for v in range(2, k):
                mp[v] = n; n += 1
            for j, (a, b, ww) in enumerate(tedges):
                new.append((mp[a], mp[b], w * ww * np.exp(th[L * m + j])))
        edges = new
    C = graph_metric(n, [(a, b) for a, b, w in edges], [w for a, b, w in edges])
    return C


def diamond(depth):
    return 4 * depth, lambda th: _subst_weighted(DIAMOND, depth, th)


def laakso(depth):
    return 6 * depth, lambda th: _subst_weighted(LAAKSO, depth, th)


# Sierpinski graph: level-k gasket; template = triangle corners 0,1,2 -> 3 sub-triangles with midpoints
def sierpinski(level):
    """graph of the level-`level` Sierpinski gasket; edge weight multiplied by exp(th[L*3 + orient])
    for each level L the sub-triangle index; dim = 3*level (which corner sub-triangle at each level)."""
    # vertices as exact coordinates in integer lattice (scaled by 2^level)
    S = 2 ** level
    tris = [((0, 0), (S, 0), (0, S), ())]  # path of sub-triangle indices
    for L in range(level):
        new = []
        for (a, b, c, path) in tris:
            mab = ((a[0] + b[0]) // 2, (a[1] + b[1]) // 2)
            mac = ((a[0] + c[0]) // 2, (a[1] + c[1]) // 2)
            mbc = ((b[0] + c[0]) // 2, (b[1] + c[1]) // 2)
            new += [(a, mab, mac, path + (0,)), (mab, b, mbc, path + (1,)), (mac, mbc, c, path + (2,))]
        tris = new
    pts = sorted(set(p for t in tris for p in t[:3]))
    idx = {p: i for i, p in enumerate(pts)}
    n = len(pts)

    def gen(th):
        E, W = [], []
        for (a, b, c, path) in tris:
            w = np.exp(sum(th[L * 3 + path[L]] for L in range(level)))
            for u, v in ((a, b), (b, c), (a, c)):
                E.append((idx[u], idx[v])); W.append(w)
        return graph_metric(n, E, W)
    return 3 * level, gen


def cantor(k1, k2, p):
    """Cantor dust C_k1 x C_k2 with ratios exp(th) in (0,.5) and l_p norm"""
    def cset(k, r):
        pts = [0.0]
        for L in range(k):
            s = (1 - r) * r ** L
            pts = [q for x in pts for q in (x, x + s)]
        return pts

    def gen(th):
        r1 = 0.5 / (1 + np.exp(-th[0])); r2 = 0.5 / (1 + np.exp(-th[1]))
        A = cset(k1, r1); B = cset(k2, r2)
        P = np.array([(a, b * np.exp(th[2])) for a in A for b in B])
        D = np.abs(P[:, None, :] - P[None, :, :])
        return (D ** p).sum(-1) ** (1 / p) if p < 50 else D.max(-1)
    return 3, gen


def hamming_product(q, d, base='tri'):
    """weighted product of d metrics on q points: d(x,y) = sum_i W_i[x_i,y_i]; each W_i a metric on q points
    param: q*(q-1)/2 weights per coordinate (metric closure applied)"""
    pairs = list(itertools.combinations(range(q), 2))
    pts = list(itertools.product(range(q), repeat=d))
    n = len(pts)
    P = np.array(pts)

    def gen(th):
        th = np.asarray(th).reshape(d, len(pairs))
        C = np.zeros((n, n))
        for i in range(d):
            W = np.zeros((q, q))
            for k, (a, b) in enumerate(pairs):
                W[a, b] = W[b, a] = np.exp(th[i, k])
            W = metric_closure(W)
            C += W[P[:, i][:, None], P[:, i][None, :]]
        return C
    return d * len(pairs), gen


def linf_product(q, d):
    pairs = list(itertools.combinations(range(q), 2))
    pts = list(itertools.product(range(q), repeat=d))
    n = len(pts)
    P = np.array(pts)

    def gen(th):
        th = np.asarray(th).reshape(d, len(pairs))
        C = np.zeros((n, n))
        for i in range(d):
            W = np.zeros((q, q))
            for k, (a, b) in enumerate(pairs):
                W[a, b] = W[b, a] = np.exp(th[i, k])
            W = metric_closure(W)
            C = np.maximum(C, W[P[:, i][:, None], P[:, i][None, :]])
        return C
    return d * len(pairs), gen


def johnson(nn, k, kneser_classes=True):
    """Johnson scheme J(nn,k): d(A,B) = w[|A\\B|-1] (class weights, metric-closed)"""
    S = list(itertools.combinations(range(nn), k))
    n = len(S)
    cls = np.array([[len(set(a) - set(b)) for b in S] for a in S])

    def gen(th):
        w = np.r_[0, np.exp(th)]
        return metric_closure(w[cls])
    return k, gen


def hyperbolic(n, seed=0):
    """n points in the Poincare disk: params = radii scale / angular clustering"""
    rng = np.random.default_rng(seed)
    U = rng.random((n, 2))

    def gen(th):
        R = np.exp(th[0]) * (1 + np.exp(th[1]) * U[:, 0])
        ang = 2 * np.pi * U[:, 1] ** np.exp(th[2])
        # hyperboloid coords
        X = np.c_[np.cosh(R), np.sinh(R) * np.cos(ang), np.sinh(R) * np.sin(ang)]
        B = X[:, None, 0] * X[None, :, 0] - X[:, None, 1] * X[None, :, 1] - X[:, None, 2] * X[None, :, 2]
        return np.arccosh(np.maximum(B, 1.0))
    return 3, gen


def snowflake_prism(a, b, c):
    """Benoit-Boyd 3-path prism graph metric (paths with a,b,c edges) transformed by f(d)=min(d^alpha, M)*..."""
    n = 6 + (a - 1) + (b - 1) + (c - 1)
    E = [(0, 1), (1, 2), (0, 2), (3, 4), (4, 5), (3, 5)]
    nxt = 6
    for (s, t, k) in ((0, 3, a), (1, 4, b), (2, 5, c)):
        prev = s
        for i in range(k - 1):
            E.append((prev, nxt)); prev = nxt; nxt += 1
        E.append((prev, t))
    base = graph_metric(n, E)

    def gen(th):
        al = 1 / (1 + np.exp(-th[0]))  # in (0,1)
        M = np.exp(th[1])
        D = np.minimum(base ** al, M)
        return D
    return 2, gen


FAMILIES = {
    'diamond3': lambda: diamond(3),
    'laakso2': lambda: laakso(2),
    'sierp3': lambda: sierpinski(3),
    'sierp2': lambda: sierpinski(2),
    'cantor_3_2_l1': lambda: cantor(3, 2, 1),
    'cantor_3_2_l2': lambda: cantor(3, 2, 2),
    'cantor_3_2_linf': lambda: cantor(3, 2, 99),
    'ham3_3': lambda: hamming_product(3, 3),
    'ham4_2': lambda: hamming_product(4, 2),
    'ham5_2': lambda: hamming_product(5, 2),
    'ham3x2_linf': lambda: linf_product(3, 3),
    'linf4_2': lambda: linf_product(4, 2),
    'linf5_2': lambda: linf_product(5, 2),
    'J7_2': lambda: johnson(7, 2),
    'J6_3': lambda: johnson(6, 3),
    'J8_2': lambda: johnson(8, 2),
    'hyp20': lambda: hyperbolic(20),
    'hyp30': lambda: hyperbolic(30),
    'prism_snow_18': lambda: snowflake_prism(4, 5, 6),
    'prism_snow_19': lambda: snowflake_prism(5, 5, 6),
}


def two_level(T1, T2, free=False):
    """level-1 template T1, each of its edges replaced by template T2. weights: per (T1-edge, T2-edge) if free,
    else product exp(th1[i]) * exp(th2[j])."""
    k1, e1 = T1
    k2, e2 = T2
    n = k1
    edges = []
    for i, (a, b, w1) in enumerate(e1):
        mp = {0: a, 1: b}
        for v in range(2, k2):
            mp[v] = n; n += 1
        for j, (c, d, w2) in enumerate(e2):
            edges.append((mp[c], mp[d], w1 * w2, i, j))
    m1, m2 = len(e1), len(e2)
    dim = m1 * m2 if free else m1 + m2

    def gen(th):
        W = []
        for (u, v, w, i, j) in edges:
            W.append(w * np.exp(th[i * m2 + j] if free else th[i] + th[m1 + j]))
        return graph_metric(n, [(u, v) for u, v, *_ in edges], W)
    return dim, gen


def mixed_product(qs, mode='sum'):
    pts = list(itertools.product(*[range(q) for q in qs]))
    P = np.array(pts)
    n = len(pts)
    pairs = [list(itertools.combinations(range(q), 2)) for q in qs]
    dim = sum(len(p) for p in pairs)

    def gen(th):
        C = np.zeros((n, n)); off = 0
        for i, q in enumerate(qs):
            W = np.zeros((q, q))
            for k, (a, b) in enumerate(pairs[i]):
                W[a, b] = W[b, a] = np.exp(th[off + k])
            off += len(pairs[i])
            W = metric_closure(W)
            D = W[P[:, i][:, None], P[:, i][None, :]]
            C = C + D if mode == 'sum' else (np.maximum(C, D) if mode == 'max' else C + D ** 2)
        return C if mode != 'l2' else np.sqrt(C)
    return dim, gen


TRI = (3, [(0, 2, .5), (2, 1, .5), (0, 1, 1.0)])          # edge -> triangle (path + chord)
K4T = (4, [(0, 2, .5), (2, 1, .5), (0, 3, .5), (3, 1, .5), (2, 3, .5)])  # diamond with middle rung
FAMILIES.update({
    'laakso_of_diamonds': lambda: two_level(LAAKSO, DIAMOND),            # n = 6 + 6*2 = 18
    'laakso_of_diamonds_free': lambda: two_level(LAAKSO, DIAMOND, True),
    'diamond_of_laakso': lambda: two_level(DIAMOND, LAAKSO),             # 4 + 4*4 = 20
    'k4t_of_k4t': lambda: two_level(K4T, K4T),                          # 4 + 5*2 = 14 (small)
    'laakso_of_k4t': lambda: two_level(LAAKSO, K4T, True),               # 6 + 6*2 = 18
    'diamond_of_k4t_free': lambda: two_level(DIAMOND, (5, [(0, 2, .5), (2, 1, .5), (0, 3, .5), (3, 1, .5), (2, 4, .3), (4, 3, .3)]), True),  # 4+4*3=16
    'prod332_sum': lambda: mixed_product((3, 3, 2), 'sum'),
    'prod332_max': lambda: mixed_product((3, 3, 2), 'max'),
    'prod332_l2': lambda: mixed_product((3, 3, 2), 'l2'),
    'prod63_sum': lambda: mixed_product((6, 3), 'sum'),
    'prod63_max': lambda: mixed_product((6, 3), 'max'),
    'prod92_max': lambda: mixed_product((9, 2), 'max'),
    'hyp18': lambda: hyperbolic(18, 3),
})
