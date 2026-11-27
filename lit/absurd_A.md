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

## 5. More exotic families (optfam (1+1)-ES on OPT/SEP, n=18, HK)  [2026-11-27, resumed after network error]
- laakso_of_k4t (Laakso level 1, each edge -> diamond with middle rung, 30 free weights): 1.000 always. Consistency check:
  K4 minus an edge is still series-parallel, so this is SP and = 1 by Cornuejols–Fonlupt–Naddef. More generally graphs
  are "TSP-perfect" (graphical-TSP polyhedron = cut polyhedron, so ratio 1 for EVERY weighting) iff they exclude a short
  list of minors (Fonlupt–Naddef, Math. Prog. 53 (1992) 147–172; short proof via Conforti–Fiorini–Pashkovich,
  arXiv:1502.07714). Fractal graph metrics must contain one of those minors (the prism is one) to have any gap at all.
- hyp18 (18 points in the hyperbolic plane, radius/clustering params): best ratio 1.0092; its SEP point (excess 4,
  half-integral) polishes to 1.1739 (engine A). Gromov-hyperbolic = tree-like => near 1, as predicted.
- truncated prism metrics min(d, M) ((5,5,5) and (4,5,6) prisms, n=18,19): ratio monotone increasing in M; truncation only
  lowers the gap (jumps between corridors become cheap).
- 'anti-metric' SEP vertices (x = argmax of the longest-tour LP for exotic metrics, or argmin of a random non-metric
  cost; then engine A worst metric on supp x), n=18: excess 6-9 half-integral supports, gaps 1.05-1.09. Long-tour LP
  vertices are dense-ish 'star polygon' supports with many tours: low gaps.
- weighted metric products on 3x3x2 = 18 points (each factor an arbitrary metric on its 3 or 2 points): l1 (sum) best
  1.0819 (x excess 5, polishes to 1.1351); l_inf (max) 1.000; l2 ~1.04. Products of small metrics are 'thick' (grids
  with zigzag tours) -> near 1.

## 6. Hypohamiltonian hubs (Petersen minus a vertex)   [search/absurdA/petersen_hub.py, ph2.py]
- Idea: hub H = Petersen - v, ports = the 3 former neighbours of v. NO Hamiltonian port-to-port path exists (it would
  close a Hamiltonian cycle of Petersen), so every 'pair' pattern pays a surcharge — a principled 'forbidden pattern' hub.
  Hub x = vertices of {deg(port)=1, deg(other)=2, 0<=x<=1} (random objectives; e.g. inner 5-cycle at 1/2 + chord path
  of 1-edges + stubs).
- Two hubs + 3 single-edge corridors (n=18, Blanusa-like support, but x != 2/3): gap 1.2000 exactly for all 6 hub-x
  vertices sampled (engine A, HK).
- Rigid-corridor limit (rigid.Template, all 1-edges rigid), hub graphs theta (n0=18) and K4 (n0=36): EXACTLY 4/3,
  attained with zero length on the hubs (Lemma A equality). Shaped (fractional share s): s=0.3 -> 1.283333, s=0.5 -> 1.25,
  i.e. 4/3 - s/6: IDENTICAL to the discovered 7-cycle hub (hub7, efficiency 7/6). The hypohamiltonian surcharge is
  exactly what the chorded-cycle hub already pays; the hub x vertex is in fact a chorded odd cycle. Dead.
- Coxeter graph (28 v, cubic, non-Hamiltonian, girth 7) minus a vertex as hub, theta hub graph, rigid limit (n0=54):
  EXACTLY 4/3 at share 0 (zero hub length), 1.283333 at share 0.3: again hub efficiency 7/6, the same as Petersen-v and
  hub7. Larger non-Hamiltonian hubs do not raise efficiency; the LP x on them collapses to a 1/2-odd-cycle + 1-chords.
- Further product families (n=18): l2 product 1.0416 (polish 1.111), 6x3 l_inf 1.0072 (polish 1.178), 9x2 l_inf 1.0154
  (polish 1.215).

## Summary (agent A, exotic metrics)  — nothing above 4/3, no candidate, gate not needed
Best per idea (OPT/SEP of the metric; 'polish' = engine-A gap of its SEP point):
diamond/Laakso (any weights): 1 by theorem (series-parallel => TSP-perfect, CFN85/FN92) | Laakso-of-diamonds-with-rungs
(still SP): 1 | hyperbolic 1.009 (1.174) | Hamming/Johnson weighted schemes <= 1.05 / 1.0 | metric products: l1 1.082 (1.135),
l_inf <= 1.015 (1.215), l2 1.042 | Cartesian products of SEP points: prism x K2 = factor gap, prism x K3 = 1 | Euclidean
points optimised (R^2, n=18) 1.078, l_inf R^3 1.018 | snowflake/truncated prisms: only decrease (best 1.167 / original) |
superposition of two prisms with permutation: 1.198 (returns to one prism) | random exotic seeds & anti-metric LP
vertices: <= 1.09 | optimal-face walk from (4,5,5) prism: plateau 1.232558 | l1 metrics: as strong as general at n<=10
and prism n=12 | hypohamiltonian hubs (Petersen-v, Coxeter-v): rigid limit exactly 4/3, efficiency 7/6 (= hub7).
