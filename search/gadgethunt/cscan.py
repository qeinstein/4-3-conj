"""CORNER scan of template gadgets (cubic half-integral, M rigid, one M-edge = s-t), primitive templates only,
WL-dedup of s-t edges.  For each gadget: law2p = max (2P+T)/L, Pmax = max P/L; if Pmax >= 1.5: cT = max T/L s.t.
P >= 1.5 L and cT2 = max T2/L s.t. P >= 1.5 L (penalty mu=20; value < 1 means infeasible-with-penalty).
Violation iff law2p > 4 (cT > 1 or cT2 > 1 at P >= 1.5 would imply it).
usage: cscan.py template_file start step out"""
import os
import sys
import time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import glaw  # noqa: E402
from util import is_primitive, read_templates  # noqa: E402
from scan import save_candidate  # noqa: E402
from tscan import whash  # noqa: E402

if __name__ == '__main__':
    path, start, step, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    done = set()
    if os.path.exists(out):
        done = {l.split('\t')[0] for l in open(out)}
    best = {}
    t0 = time.time()
    ncorner = 0
    with open(out, 'a') as fo:
        for idx, (n, E, x) in enumerate(read_templates(path)):
            if idx % step != start or str(idx) in done:
                continue
            if not is_primitive(n, E, x):
                fo.write(f"{idx}\tNP\n"); continue
            rec = []
            hs = set()
            for k, xv in enumerate(x):
                if xv != 1:
                    continue
                h = whash(n, E, x, k)
                if h in hs:
                    continue
                hs.add(h)
                g = glaw.gadget_from_sep(n, E, x, k)
                r = {}
                r['law2p'] = g.maximize(a=(2, 1, 0))
                r['Pmax'] = g.maximize(a=(1, 0, 0))
                if r['Pmax'][0] >= 1.5 - 1e-9:
                    ncorner += 1
                    r['cT'] = g.maximize(a=(0, 1, 0), b=(1, 0, 0), beta=1.5, mu=20.0)
                    r['cT2'] = g.maximize(a=(0, 0, 1), b=(1, 0, 0), beta=1.5, mu=20.0)
                rec.append(':'.join([f"{E[k][0]}-{E[k][1]}"] + [f"{q}={r[q][0]:.7f}/{r[q][1]:.7f}" for q in r]))
                for q in r:
                    if r[q][0] > best.get(q, -99) + 1e-9:
                        best[q] = r[q][0]
                        print(f"idx {idx} edge {E[k]} {q} {r[q][0]:.6f} (ub {r[q][1]:.6f}) {time.time()-t0:.0f}s",
                              flush=True)
                if r['law2p'][0] > 4 + 1e-6:
                    print(f"!!! LAW VIOLATION idx {idx} edge {E[k]}: {r['law2p'][:2]}", flush=True)
                    save_candidate(f"{os.path.basename(path)}_{idx}_{E[k][0]}_{E[k][1]}", g, r['law2p'][2],
                                   r['law2p'][0])
                for q in ('cT', 'cT2'):
                    if q in r and r[q][0] > 1 + 1e-6:
                        print(f"!!! CORNER {q} > 1 idx {idx} edge {E[k]}: {r[q][:2]} vals {r[q][3]}", flush=True)
            fo.write(f"{idx}\t{' '.join(rec)}\n"); fo.flush()
    print('best', best, 'corner gadgets', ncorner, f'{time.time()-t0:.0f}s', flush=True)
