"""Diamond / Laakso / generic edge-substitution fractal graph metrics."""
import sys, numpy as np
from ev import graph_metric, evaluate

def substitute(template, tedges, depth, weights=None):
    """template: (k vertices, s=0, t=1, edges list with relative weights). Recursively replace each edge."""
    k = template
    edges = [(0, 1, 1.0)]
    n = 2
    for _ in range(depth):
        new = []
        for (s, t, w) in edges:
            m = {0: s, 1: t}
            for v in range(2, k):
                m[v] = n; n += 1
            for (a, b, ww) in tedges:
                new.append((m[a], m[b], w * ww))
        edges = new
    return n, edges

DIAMOND = (4, [(0, 2, .5), (2, 1, .5), (0, 3, .5), (3, 1, .5)])
LAAKSO = (6, [(0, 2, .25), (2, 4, .25), (2, 5, .25), (4, 3, .25), (5, 3, .25), (3, 1, .25)])

def build(T, depth, add_st=False):
    n, edges = substitute(T[0], T[1], depth)
    return n, edges

if __name__ == '__main__':
    which, depth = sys.argv[1], int(sys.argv[2])
    T = {'diamond': DIAMOND, 'laakso': LAAKSO}[which]
    n, edges = build(T, depth)
    C = graph_metric(n, [(a, b) for a, b, w in edges], [w for a, b, w in edges])
    C = C / C[C > 0].min()
    evaluate(C, f'{which}{depth}', polish=n <= 19)
