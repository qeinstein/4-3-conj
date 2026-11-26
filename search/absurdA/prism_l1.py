"""l1-restricted gap vs general gap for the Benoit-Boyd prism points (a,b,c). usage: prism_l1.py a b c"""
import sys, numpy as np
import ev, core
from products import prism
from l1gap import l1gap

a, b, c = (int(v) for v in sys.argv[1:4])
n, Z = prism(a, b, c)
E = list(Z); x = [Z[e] for e in E]
lb, ub, w = l1gap(n, E, x)
g, l, rows = core.gap_of_point(n, E, x, max_iter=500, tol=1e-7)
print(f'prism {a},{b},{c} n={n}: l1-gap {lb:.6f} (ub {ub:.6f})  general gap {g:.6f}  formula {1+1/(3+2*(1/a+1/b+1/c)):.6f}', flush=True)
with open('results.log', 'a') as f:
    f.write(f'prism_l1 {a},{b},{c} n={n}: l1 {lb:.6f} ub {ub:.6f} general {g:.6f}\n')
