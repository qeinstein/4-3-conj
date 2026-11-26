# State (resume from here)

## Infrastructure
- `gate/verify.py` — exact verification gate (stdlib only). `gate/test_gate.py` harness: PASSES (classical 3-path family k=2..6 gives (4k-2)/(3k); broken inputs rejected).
- `engine/core.py` — float search engine. `gap_of_point(n,E,x)`: engine A in the *support-graph* form:
  gap(x) = max_{l>=0, l.x=1} min{ l(H) : H connected spanning Eulerian multigraph of supp(x) } (worst metric
  for x is a shortest-path metric of supp(x)). Row generation with exact TSP (C Held-Karp `engine/hk.c`, n<=~20).
- `engine/concorde.py` — Concorde (built from source with QSopt, binary engine/concorde_bin) for exact TSP n>20.
- `search/run_bonndata.py` — engine A over bonndata vertex lists (resumable). Results in `results/`.

## Validated
- Engine A reproduces Benoit–Boyd max gaps: n=6 10/9, 7 9/8, 8 8/7, 9 7/6, 10 20/17 (results/gap_v*.tsv).

## Running / queued
- (stopped) n=11 engine-A re-run: redundant, CHP already did n<=16.

## Done experiments
- Chain composition limit (engine/chain.py chain_gap): n<=10 gadgets, best 16/13. dead end.
- Prism-gadget rho (engine/chain.py prism_rho, search/rho_scan.py): m<=10, plain path optimal. dead end.

## Next
- Cubic 3-edge-connected NON-Hamiltonian supports with x=2/3 (map item 8), n>=18, weighted lengths (engine A).
- Think: structures with support > n+7 that are not prism-like.

## Data
- data/bonndata (gitignored): vertices6..12, half_integral_vertices6..14 (Cook–Hougardy–Petrich).
  README says all vertices enumerated through n=16 and half-integral through n=18 by them.
