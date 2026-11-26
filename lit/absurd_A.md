# absurd_A: exotic METRICS (cost side) — notes

Agent A, started 2026-11-27. Code: search/absurdA/ (ev.py evaluator, fractal.py, families.py parametrised exotic
families, optfam.py (1+1)-ES maximising OPT/SEP over a family). All numbers float (core.sep / core.tsp), NOT gated.

## 0. Framing observations (before computing)
- For a fixed SEP point x, the worst metric is the shortest-path metric of supp(x) (engine A). So any exotic metric c
  is dominated by gap(x*(c)); exotic metrics are only useful as GENERATORS of unusual SEP-optimal x*. Since CHP enumerated
  every SEP vertex for n <= 16, only n >= 17 families matter. Superposition c1 + c2 (two metrics sharing an optimal x but
  with conflicting optimal tours) is subsumed by engine A for that x.
- "Corridor graph" metric (hub clusters of zero diameter joined by long corridors along a 2-edge-connected graph K):
  tour = sum L + min T-join(odd-degree hubs); the all-1/3 vector lies in the T-join dominant of any 2-edge-connected K
  (T-odd cuts of K are odd, hence >= 3), so ratio <= 4/3 for EVERY hub graph and any corridor lengths (generalises
  the cubic 1/3-PM lemma to arbitrary degrees, e.g. degree-5 hubs give <= 6/5).
- l1 metrics c = sum_S w_S delta_S: SEP >= 2 sum w_S, OPT = min over cyclic orders of sum w_S cross(S). Gap needs set
  families with no "circular-ones" order. With S ranging over tight sets of a fixed x, SEP = 2 sum w exactly and
  gap_l1tight(x) = 1/2 min_{distribution on tours} max_S E[cross(S)]  (LP duality). Edge-family special case
  (S = edges of a graph H) is a {1,2}-like metric (<= 5/4 regime): Petersen gives 21/20.

## 1. Diamond / Laakso graphs: ratio EXACTLY 1 by theorem (dead before computing)
- Computed: diamond D2 (n=12), D3 (n=44), Laakso L1, L2 (n=30) unit-weight graph metrics: OPT/SEP = 1.000. (1+1)-ES over
  per-level/per-edge weights of Laakso-of-diamonds (n=18): stuck at 1.000.
- Reason: diamond and Laakso graphs are SERIES-PARALLEL (K4-minor-free). Cornuejols–Fonlupt–Naddef (1985): for
  series-parallel G the graphical-TSP polyhedron equals the cut polyhedron {x >= 0 : x(delta(S)) >= 2}, so for ANY
  nonnegative weights the shortest-path metric has OPT = SEP. Their embedding pathology (L2/L1 distortion) is irrelevant
  to TSP. Any counterexample metric is NOT the shortest-path metric of a weighted K4-minor-free graph (the prism graph
  has a K4 minor, as it must). Fractal recursions are only worth testing with non-SP templates (e.g. diamond + rung).
- l1 view: if the metric is a nonneg. combination of cut metrics of x-tight sets only, gap = 1 (min 2-cuts of x form a
  cactus, which admits a cyclic order with every min cut an interval). Gap needs weight on NON-tight cuts.
- Cartesian products of SEP points z = (x_G (x) I + I (x) x_H)/2: prism6 x K2 (n=12): 10/9 (= the factor's gap, it is
  a "thickening"); prism6 x K3 (n=18): gap(z) = 1.000 (z lies in the tour polytope). Products smooth gaps away.
- Superposition c = c1 + lam * c2(sigma) of two (5,5,5)-prism metrics with a permutation sigma (local search over sigma,
  lam, n=18): best 1.198, lam -> 0 (search returns to a single prism, 1.2). Conflicting superposition does not help.

## 2. Corridor/hub analysis in metric language (why "global" exotic geometry cannot help)
- Moat view: a tour as a closed curve crosses every ball/moat boundary an even number >= 2 times; gap = forced PASSES
  through already-visited moats. Only 1-dimensional "corridor" geometry forces passes; in 2-D/high-dim/expander/hyperbolic
  geometry a tour walks around moats. Matches computations: random exotic metrics at n=18 (Euclidean d=1..3, l_p,
  ultrametric+line (sum and max), sum of two random tree metrics, hyperbolic disk, squashed sphere geodesics, snowflakes
  d^a, clustered, random sums of 4-12 cut metrics, wide-scale random sparse graphs) give INTEGRAL SEP optima almost
  always; the rare fractional ones are 1/2-triangle points (excess 3) => Boyd–Carr <= 4/3.
- Zero-diameter hubs of ANY degree: tour = sum L + min T-join(odd hubs) <= 4/3 (1/3 vector in T-join dominant).
- Positive-diameter hubs, 1/2-triangle hub with sides a,b,c (any shape): the pair-pattern cost through the third port is
  s - (side of the pair), average over the 3 pairs = 2s/3 = 4/3 * LP_hub EXACTLY, for every triangle shape.
- Degree-5 hub = 5 ports with fractional matching LP (5/2 edges): pattern (4 odd + 1 even port) costs 3 edges (6/5),
  (2 odd + 3 even) 4 edges (8/5) but forces 3 even corridors. With rigid corridors each even corridor can be traversed
  fully from one end, giving its far port as PRE-VISITED (hub then covers 4 points with 2 paths: 2 edges): with a
  perfect-matching T-join the hubs average 2.5 = LP and corridors 6/5. "Pre-visit discount" is the generic killer of
  positive-length hubs (same trade-off as dead_ends 'Why prism-like designs can't be tight').

## 3. l1 (cut-cone) metrics are NOT weaker (search/absurdA/l1gap.py: engine A with columns = all 2^(n-1)-1 cuts)
- max OPT/SEP over l1 metrics equals the general max for n = 6,7,8,9 (all bonndata vertices: 10/9, 9/8, 8/7, 7/6) and
  for the top three n=10 vertices (#293 20/17, #276 7/6, #341 22/19: identical l1 and general gaps); prism (3,3,3) n=12:
  l1 gap 1.2 = general. So the extremal metrics are sums of cut metrics; "non-l1-ness" (e.g. the K_{2,3}/theta
  configuration that appears only in the zero-hub limit) is not what drives the gap. Searching adversarial cut sums is
  equivalent to engine A, nothing new.

## 4. Optimal-face walk (search/absurdA/facewalk.py)
- Worst metrics have large tied SEP-optimal faces; every vertex x' of that face has gap(x') >= the metric's ratio.
  From the (4,5,5) prism metric (n=17, ratio 1.232558): 11 distinct other face vertices (support excess 4-5, values 1/2,1)
  all have gap EXACTLY 1.232558 (engine A). The prism worst metric is a strict local plateau; stopped (slow: ~3 min/vertex).
