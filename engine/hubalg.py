"""
3-terminal gadget algebra (exact min-plus composition; floats for search).

A gadget has terminals 0,1,2; each terminal has internal x-degree 1 and an external arm (x=1).
State (O, pi): O = set of terminals with ODD internal degree (|O| even), pi = partition of terminals into internal
connectivity classes (each class has an even number of O-members).  cost[state] = min length of an internal
multigraph with that parity/connectivity, every internal component touching a terminal.
L = LP cost (l.x) of the gadget interior.

Arms (x=1, length lam): modes  odd (cost lam, connects), even-connected (2 lam), even-unconnected
(rigid arm: 2 lam in the long-path limit; plain edge: 0).
"""
import itertools

INF = float("inf")
OS = [frozenset(), frozenset({0, 1}), frozenset({0, 2}), frozenset({1, 2})]
PARTS = [((0, 1, 2),), ((0, 1), (2,)), ((0, 2), (1,)), ((1, 2), (0,)), ((0,), (1,), (2,))]


def valid(O, part):
    return all(sum(1 for v in cls if v in O) % 2 == 0 for cls in part)


STATES = [(O, P) for O in OS for P in PARTS if valid(O, P)]


class UF:
    def __init__(self, n):
        self.p = list(range(n))

    def f(self, a):
        while self.p[a] != a:
            self.p[a] = self.p[self.p[a]]
            a = self.p[a]
        return a

    def u(self, a, b):
        self.p[self.f(a)] = self.f(b)


def canon_part(groups):
    return tuple(sorted(tuple(sorted(g)) for g in groups))


PIDX = {canon_part(P): P for P in PARTS}


def half_triangle(t):
    """1/2-triangle on the three terminals, edge length t (x=1/2 each)."""
    cost = {s: INF for s in STATES}
    E = [(0, 1), (1, 2), (0, 2)]
    for m in itertools.product(range(3), repeat=3):
        deg = [0, 0, 0]
        uf = UF(3)
        for (a, b), k in zip(E, m):
            deg[a] += k
            deg[b] += k
            if k:
                uf.u(a, b)
        O = frozenset(v for v in range(3) if deg[v] % 2)
        groups = {}
        for v in range(3):
            groups.setdefault(uf.f(v), []).append(v)
        P = canon_part(groups.values())
        st = (O, PIDX[P])
        c = t * sum(m)
        if c < cost[st]:
            cost[st] = c
    return {"cost": cost, "L": 1.5 * t}


ARM_MODES = [("odd", 1, True), ("evc", 2, True), ("evu", 2, False)]


def arm_modes(lam, rigid=True):
    return [(1, lam, True), (0, 2 * lam, True), (0, 2 * lam if rigid else 0.0, False)]


def compose(children, arms, outs, rigid=True):
    """children: list of gadgets; each child k has terminals (k,0),(k,1),(k,2).
    arms: list of ((k,i),(k2,i2),lam) internal arms. outs: list of 3 child terminals that become composite terminals
    0,1,2 (their external arms are the composite's arms).  Every child terminal appears in exactly one arm or outs."""
    nodes = [(k, i) for k in range(len(children)) for i in range(3)]
    nid = {v: j for j, v in enumerate(nodes)}
    best = {s: INF for s in STATES}
    L = sum(ch["L"] for ch in children) + sum(a[2] for a in arms)
    child_states = [[(s, c) for s, c in ch["cost"].items() if c < INF] for ch in children]
    amodes = [arm_modes(a[2], rigid) for a in arms]
    for combo in itertools.product(*child_states):
        par = {}
        base = 0.0
        for k, ((O, P), c) in enumerate(combo):
            base += c
            for i in range(3):
                par[(k, i)] = 1 if i in O else 0
        # arm parity forced by endpoint parity
        ok = True
        for (u, v, lam) in arms:
            if par[u] != par[v]:
                ok = False
                break
        if not ok:
            continue
        choices = []
        for (u, v, lam), modes in zip(arms, amodes):
            choices.append([md for md in modes if md[0] == par[u]])
        for ach in itertools.product(*choices):
            uf = UF(len(nodes))
            for k, ((O, P), c) in enumerate(combo):
                for cls in P:
                    for a in cls[1:]:
                        uf.u(nid[(k, cls[0])], nid[(k, a)])
            cost = base
            for (u, v, lam), md in zip(arms, ach):
                cost += md[1]
                if md[2]:
                    uf.u(nid[u], nid[v])
            outroots = {uf.f(nid[o]) for o in outs}
            if any(uf.f(nid[v]) not in outroots for v in nodes):
                continue
            O = frozenset(j for j, o in enumerate(outs) if par[o])
            groups = {}
            for j, o in enumerate(outs):
                groups.setdefault(uf.f(nid[o]), []).append(j)
            st = (O, PIDX[canon_part(groups.values())])
            if cost < best[st]:
                best[st] = cost
    return {"cost": best, "L": L}


def theta_close(g1, g2, mu, rigid=True):
    """instance: two gadgets, terminal i of g1 joined to terminal i of g2 by an arm of length mu.
    returns (tour cost, LP cost)."""
    best = INF
    modes = arm_modes(mu, rigid)
    for (s1, c1) in g1["cost"].items():
        if c1 == INF:
            continue
        for (s2, c2) in g2["cost"].items():
            if c2 == INF or s1[0] != s2[0]:
                continue
            O = s1[0]
            for ach in itertools.product(*[[md for md in modes if md[0] == (1 if i in O else 0)] for i in range(3)]):
                uf = UF(6)
                for cls in s1[1]:
                    for a in cls[1:]:
                        uf.u(cls[0], a)
                for cls in s2[1]:
                    for a in cls[1:]:
                        uf.u(3 + cls[0], 3 + a)
                cost = c1 + c2
                for i, md in enumerate(ach):
                    cost += md[1]
                    if md[2]:
                        uf.u(i, 3 + i)
                if len({uf.f(v) for v in range(6)}) == 1 and cost < best:
                    best = cost
    return best, g1["L"] + g2["L"] + 3 * mu


def rotate(g, r):
    """relabel terminals i -> (i + r) % 3"""
    perm = {i: (i + r) % 3 for i in range(3)}
    cost = {s: INF for s in STATES}
    for (O, P), c in g["cost"].items():
        O2 = frozenset(perm[i] for i in O)
        P2 = PIDX[canon_part([[perm[i] for i in cls] for cls in P])]
        cost[(O2, P2)] = min(cost[(O2, P2)], c)
    return {"cost": cost, "L": g["L"]}


def tri_compose(g, lam, rigid=True, rots=(0, 0, 0)):
    """triangle of three copies of g: child k terminal 1 -- child k+1 terminal 0 (arm lam); outs = terminal 2 of each."""
    ch = [rotate(g, r) for r in rots]
    arms = [((k, 1), ((k + 1) % 3, 0), lam) for k in range(3)]
    outs = [(k, 2) for k in range(3)]
    return compose(ch, arms, outs, rigid)
