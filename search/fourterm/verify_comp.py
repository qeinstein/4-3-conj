#!/usr/bin/env python3
"""Exact composite gaps (engine A, exact HK / Concorde TSP) for selected children.
usage: verify_comp.py <kind> <child idx,...> [perm-limit]
Writes out/comp_<kind>.jsonl; saves best_instances/candidate_fourterm_<id>.json if gap > 4/3 + 1e-6."""
import itertools
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from composite import composite_gap, build, orbits_of, gap_sym, check_sep  # noqa: E402
import networkx as nx


def comp_key(c, kind, perm):
    n, E, X, _ = build(c, kind, perm)
    G = nx.Graph()
    G.add_nodes_from(range(n))
    for (u, v), w in zip(E, X):
        G.add_edge(u, v, w=str(w))
    return G


def is_new(G, reps):
    em = nx.algorithms.isomorphism.categorical_edge_match('w', None)
    for R in reps:
        if nx.is_isomorphic(G, R, edge_match=em):
            return False
    reps.append(G)
    return True

kids = json.load(open(os.path.join(HERE, "out", "children.json")))
seeds = {}
for fn in os.listdir(os.path.join(HERE, "out")):
    if fn.startswith("seed_") and fn.endswith(".jsonl") and "sub" not in fn:
        for line in open(os.path.join(HERE, "out", fn)):
            r = json.loads(line)
            seeds[r["i"]] = r
kind = sys.argv[1]
idxs = [int(t) for t in sys.argv[2].split(",")]
lim = int(sys.argv[3]) if len(sys.argv) > 3 else 24
outp = os.path.join(HERE, "out", f"comp_{kind}{'_sym' if os.environ.get('SYM') else ''}.jsonl")
done = set()
if os.path.exists(outp):
    for line in open(outp):
        r = json.loads(line)
        done.add((r["i"], tuple(r["perm"])))
with open(outp, "a") as fo:
    for i in idxs:
        c = kids[i]
        s = seeds.get(i)
        best = 0
        reps = []
        for perm in list(itertools.permutations(range(4)))[:lim]:
            if not is_new(comp_key(c, kind, perm), reps):
                continue
            if (i, perm) in done:
                continue
            t0 = time.time()
            if os.environ.get("SYM"):
                n_, E_, X_, orb = orbits_of(c, kind, perm)
                ok_, why_ = check_sep(n_, E_, X_)
                if not ok_:
                    res = dict(ok=False, why=why_)
                else:
                    init = list(s["l"]) + [max(s["b"], 1e-6)] * (max(orb) + 1 - len(s["l"])) if s else None
                    g_, ub_, l_ = gap_sym(n_, E_, X_, orb, init=init, max_iter=int(os.environ.get("MAXIT", "400")))
                    res = dict(ok=True, n=n_, gap=g_, ub=ub_, seed_val=None, l=[float(t) for t in l_], E=E_,
                               x=[str(w) for w in X_])
            else:
                res = composite_gap(c, kind, perm, seed_l=s["l"] if s else None, seed_b=s["b"] if s else None,
                                    max_iter=int(os.environ.get("MAXIT", "2000")))
            if not res["ok"]:
                fo.write(json.dumps(dict(i=i, perm=perm, ok=False, why=res["why"])) + "\n")
                continue
            rec = dict(i=i, perm=perm, ok=True, n=res["n"], gap=res["gap"], ub=res["ub"], seed_val=res["seed_val"],
                       secs=round(time.time() - t0, 1))
            fo.write(json.dumps(rec) + "\n")
            fo.flush()
            best = max(best, res["gap"])
            print(f"child {i} {kind} {perm}: n={res['n']} gap {res['gap']:.6f} ub {res['ub']:.6f} "
                  f"at-seed {res['seed_val']} ({rec['secs']}s)", flush=True)
            if res["gap"] > 4 / 3 + 1e-6:
                p = os.path.join(HERE, "..", "..", "best_instances", f"candidate_fourterm_{i}_{kind}_{''.join(map(str, perm))}.json")
                json.dump(dict(n=res["n"], E=res["E"], x=res["x"], lengths=res["l"], gap=res["gap"]), open(p, "w"))
                print("!!!!!!!! CANDIDATE > 4/3 SAVED", p, flush=True)
        print(f"child {i} {kind}: best {best:.6f}", flush=True)
