"""Maximise OPT/SEP over a parametrised family by (1+1)-ES with restarts. usage: optfam.py family iters [seed]"""
import sys, json, time, numpy as np
sys.path.insert(0, ".")
import ev, core
from families import FAMILIES
from ev import evaluate, save_candidate

def ratio(C, rng):
    n = len(C)
    if n > 19:
        P = rng.random((n, n)) * 1e-6 * C.max(); P = (P + P.T) / 2; np.fill_diagonal(P, 0)
        C = C + P
    s, X = core.sep(C)
    o, _ = core.tsp(C)
    return o / s, X

def main():
    fam, iters = sys.argv[1], int(sys.argv[2])
    seed = int(sys.argv[3]) if len(sys.argv) > 3 else 0
    rng = np.random.default_rng(seed)
    dim, gen = FAMILIES[fam]()
    best_all, th_all = 0, None
    t0 = time.time()
    it = 0
    while it < iters:
        th = rng.normal(0, 1, dim)
        f, _ = ratio(gen(th), rng); it += 1
        sig = 0.7
        stall = 0
        while it < iters and stall < 40:
            th2 = th + rng.normal(0, sig, dim)
            try:
                f2, X = ratio(gen(th2), rng)
            except Exception as e:
                f2 = 0
            it += 1
            if f2 >= f:
                if f2 > f + 1e-9: stall = 0
                else: stall += 1
                th, f = th2, f2; sig *= 1.3
            else:
                stall += 1; sig *= 0.85
            sig = min(max(sig, 0.02), 2)
            if f > best_all + 1e-7:
                best_all, th_all = f, th.copy()
                print(f'{fam} it {it} best {best_all:.6f} t {time.time()-t0:.0f}s', flush=True)
                if best_all > 4/3 + 1e-6:
                    save_candidate(gen(th_all), fam)
                    print('!!! CANDIDATE', flush=True)
    C = gen(th_all)
    json.dump({'fam': fam, 'best': best_all, 'theta': list(th_all)}, open(f'out_{fam}_{seed}.json', 'w'))
    evaluate(C, f'{fam}_best_s{seed}', polish=len(C) <= 19)

main()
