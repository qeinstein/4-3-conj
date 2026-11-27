"""RIGID-LIMIT law test for 2-terminal gadgets (SEP vertex minus an x=1 edge s-t; all other x=1 edges become
infinitely subdivided rigid arms).  P = Hamiltonian s-t pass, T = connected closed cover (s,t even),
T2 = closed cover whose components each contain s or t.  rho2 = max_l min(2P+T2)/L, rho2p = max_l min(2P+T)/L.
rho > 4 => counterexample (prism / cubic hub graph of copies with zero-length 1/2-triangle hubs; ideation_2 0.2).
usage: gadget_law.py n start step out"""
import sys
import os
import time
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds, linprog
from scipy.sparse import lil_matrix
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from common import rigid  # noqa: E402
from run_bonndata import parse_boyd, iter_vertices  # noqa: E402

_components = rigid._components


class Gadget:
    def __init__(self, n, E, x, rig, s, t):
        self.n, self.E, self.x, self.rig, self.s, self.t = n, list(E), np.asarray(x, float), set(rig), s, t
        self.cuts = {m: [] for m in ('P', 'T', 'T2')}

    def oracle(self, ln, mode):
        """min-cost structure; returns (cost, row over E)"""
        n, E, rig, s, t = self.n, self.E, self.rig, self.s, self.t
        m = len(E)
        R = [i for i in range(m) if i in rig]
        N = [i for i in range(m) if i not in rig]
        z = n  # extra vertex
        Ez = [(s, z), (t, z)] if mode != 'T' else []
        nR, nN, nZ = len(R), len(N), len(Ez)
        nv = nR + 2 * nN + 2 * nZ + (n + 1)
        io = {e: i for i, e in enumerate(R)}
        iy = {e: nR + i for i, e in enumerate(N)}
        iu = {e: nR + nN + i for i, e in enumerate(N)}
        izy = [nR + 2 * nN + j for j in range(nZ)]
        izb = [nR + 2 * nN + nZ + j for j in range(nZ)]   # binary helper (T2: y = 2b ; P: unused)
        ik = lambda v: nR + 2 * nN + 2 * nZ + v  # noqa: E731
        c = np.zeros(nv)
        for e in R:
            c[io[e]] = -ln[e]
        for f in N:
            c[iy[f]] = ln[f]
            c[iu[f]] = 1e-9
        lb = np.zeros(nv); ub = np.zeros(nv)
        ub[:nR] = 1; ub[nR:nR + nN] = 2; ub[nR + nN:nR + 2 * nN] = 1
        for j in range(nZ):
            if mode == 'P':
                lb[izy[j]] = ub[izy[j]] = 1
            else:
                ub[izy[j]] = 2; ub[izb[j]] = 1
        ub[nR + 2 * nN + 2 * nZ:] = 4
        cuts = self.cuts[mode]
        while True:
            A = lil_matrix((n + 1 + nN + nZ + len(cuts), nv)); lo = []; hi = []; r = 0
            for v in range(n + 1):
                for ei, (a, b) in enumerate(E):
                    if a == v or b == v:
                        A[r, io[ei] if ei in io else iy[ei]] += 1
                for j, (a, b) in enumerate(Ez):
                    if a == v or b == v:
                        A[r, izy[j]] += 1
                A[r, ik(v)] = -2; lo.append(0); hi.append(0); r += 1
            for f in N:
                A[r, iu[f]] = 1; A[r, iy[f]] = -1; lo.append(-np.inf); hi.append(0); r += 1
            for j in range(nZ):
                if mode == 'T2':
                    A[r, izy[j]] = 1; A[r, izb[j]] = -2; lo.append(0); hi.append(0)
                else:
                    lo.append(-np.inf); hi.append(np.inf)
                r += 1
            for cut in cuts:  # cut = (set of N-edge idx, set of z-edge idx) at least one used
                for f in cut[0]:
                    A[r, iu[f]] = 1
                for j in cut[1]:
                    A[r, izb[j] if mode == 'T2' else izy[j]] = 1
                lo.append(1); hi.append(np.inf); r += 1
            res = milp(c, constraints=LinearConstraint(A.tocsr(), lo, hi), integrality=np.ones(nv),
                       bounds=Bounds(lb, ub))
            if res.status != 0:
                raise RuntimeError('milp ' + str(res.message))
            sol = np.rint(res.x).astype(int)
            pairs = [E[e] for e in R] + [E[f] for f in N if sol[iy[f]] >= 1] + \
                    [Ez[j] for j in range(nZ) if sol[izy[j]] >= 1]
            nodes = n + 1 if nZ else n
            comps = _components(nodes, pairs)
            if len(comps) == 1:
                row = np.zeros(m)
                for e in R:
                    row[e] = 2 - sol[io[e]]
                for f in N:
                    row[f] = sol[iy[f]]
                return float(row @ ln), row
            for comp in comps:
                S = set(comp)
                cf = frozenset(f for f in N if (E[f][0] in S) != (E[f][1] in S))
                cz = frozenset(j for j in range(nZ) if (Ez[j][0] in S) != (Ez[j][1] in S))
                if not cf and not cz:
                    raise RuntimeError('disconnected support')
                if (cf, cz) not in cuts:
                    cuts.append((cf, cz))

    def law(self, which='2', max_iter=300, tol=1e-7):
        m = len(self.E)
        ln = np.ones(m) / self.x.sum()
        rows = []; best = 0.0; ub = np.inf; bl = None
        mode2 = 'T2' if which == '2' else 'T'
        lq = ln
        for it in range(max_iter):
            cp, rp = self.oracle(lq, 'P')
            c2, r2 = self.oracle(lq, mode2)
            val = 2 * cp + c2
            if val > best:
                best, bl = val, lq.copy()
            rows.append(2 * rp + r2)
            Rm = np.array(rows)
            res = linprog(np.r_[np.zeros(m), -1.0], A_ub=np.hstack([-Rm, np.ones((len(rows), 1))]),
                          b_ub=np.zeros(len(rows)), A_eq=np.r_[self.x, 0.0][None, :], b_eq=[1.0],
                          bounds=[(0, None)] * m + [(None, None)], method='highs')
            ub = -res.fun; ln = res.x[:m]
            if ub - best < tol:
                break
            lq = 0.5 * ln + 0.5 * bl if (bl is not None and it % 5 != 4) else ln
        return best, ub, bl


if __name__ == '__main__':
    nn, start, step, out = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'data', 'bonndata', 'vertices',
                        f'vertices{nn}.txt')
    done = set()
    if os.path.exists(out):
        done = {l.split('\t')[0] for l in open(out)}
    best = [0, 0]
    t0 = time.time()
    with open(out, 'a') as fo:
        for idx, line in iter_vertices(path):
            if idx % step != start or str(idx) in done:
                continue
            n, E, x = parse_boyd(line)
            x = [float(v) for v in x]
            if all(v == 1 for v in x):
                continue
            if os.environ.get('EVEN_DENOM'):
                from fractions import Fraction
                if max(Fraction(v).limit_denominator(100).denominator for v in x) % 2:
                    continue
            rec = []
            for k, (e, xv) in enumerate(zip(E, x)):
                if xv != 1:
                    continue
                E2 = E[:k] + E[k + 1:]; x2 = x[:k] + x[k + 1:]
                rig = {i for i, v in enumerate(x2) if v == 1}
                g = Gadget(n, E2, x2, rig, e[0], e[1])
                vals = []
                for w in ('2', '2p'):
                    try:
                        a, b, _ = g.law(w)
                    except Exception as ex:  # noqa: BLE001
                        a, b = -1, -1
                    vals += [a, b]
                rec.append(f"{e[0]}-{e[1]}:{vals[0]:.7f}:{vals[1]:.7f}:{vals[2]:.7f}:{vals[3]:.7f}")
                for i, v in enumerate((vals[0], vals[2])):
                    if v > best[i] + 1e-9:
                        best[i] = v
                        print(f"idx {idx} edge {e} law{'2' if i == 0 else '2p'} {v:.6f} (ub {vals[2*i+1]:.6f}) "
                              f"{time.time()-t0:.0f}s", flush=True)
                    if v > 4 + 1e-6:
                        print(f"!!! LAW VIOLATION idx {idx} edge {e}: {v}", flush=True)
            fo.write(f"{idx}\t{' '.join(rec)}\n"); fo.flush()
    print('best', best, f'{time.time()-t0:.0f}s')
