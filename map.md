# Map: constraints any counterexample must satisfy

Sources in lit/*.md (CHP = Cook–Hougardy–Petrich arXiv:2603.12995 v5; VVBM = Villa–Vercesi–Barta–Mastrolilli arXiv:2507.07003).
Let x* be a SEP-optimal vertex for the counterexample cost c (equivalently: any SEP point x with gap(x) > 4/3).

## Hard constraints (proven)
1. n >= 17 (all vertices enumerated, max gap < 4/3 for n <= 16, CHP). If x* half-integral: n >= 19 (CHP).
2. |supp(x*)| >= n+7 (VVBM Thm 6.1; caveat: n+6 case used incomplete n=11,12 lists).
3. Not a "triangle point" (1/2-edges forming disjoint triangles) (Boyd–Carr).
4. Half-integral x*: gap <= 1.4983 (Gupta et al.), contains a degree cut (Jin–Klein–Williamson); square points <= 10/7.
5. If c is a graph metric (unit lengths): not cubic, not subcubic, not claw-free-max-deg-3 blocks (Boyd et al., Mömke–Svensson); gap <= 7/5.
6. Costs not in {1,2} only (1,2-TSP gap <= 5/4).
7. OPT > 6/5 * (optimal integer 2-matching), since 2-matching <= 10/9 SEP (Schalekamp–Williamson–van Zuylen).
8. Everywhere-2/3 on cubic 3-edge-connected support: support non-Hamiltonian (Hamiltonian => <= 9/7); gap <= 27/19.
9. gap < 3/2 - 1e-36 (KKO).

## WLOG reductions
- Worst metric for a fixed x is a shortest-path metric of supp(x) with lengths l >= 0 (our engine A form).
- Carr–Vempala: WLOG x = 2/k uniform on a k-regular k-edge-connected multigraph.
- Cubic support, 1-edges a perfect matching, fractional edges a 2-factor with values theta/1-theta (Carr–Ravi/Boyd–Carr).
- Subdividing an x=1 edge never lowers gap (VVBM Lemma 3); contracting a tight set never raises it (folklore/derived).

## Best known structures
- Benoit–Boyd 3-path prism: two 1/2-triangles joined by 3 paths with a,b,c edges, gap 1 + 1/(3 + 2(1/a+1/b+1/c)).
  Unique maximizer for every n <= 16 (CHP), conjectured max for all n. -> 4/3 - 2/(n+3).

## Our derived constraints
- Prism-gadget reduction: 3 gadgets in the prism give gap -> rho/3. For all gadgets with m <= 10 vertices, rho <= 4 - 2/(m-1)
  (plain path optimal). So a counterexample is NOT a prism whose three arms are small (<=10-vertex) path-LP gadgets.
- Chain compositions of n<=10 gadgets: limit < 4/3.

## Rigid-arm template model (engine/rigid.py) — key insight 2026-11-26
- Template = cubic G, perfect matching M of x=1 edges subdivided into very long paths ("rigid arms"),
  F = G - M a 2-factor with x = 1/2 (or theta/1-theta alternating). Arm cost: len if odd, 2 len if even.
- Uncovered by literature for n0 >= 14 (VVBM covers excess n0/2 <= 6; CHP covers only short arms).
- PROOF SKETCH that the model is capped at 4/3 unless connectivity fails: for 3-edge-connected cubic G the all-1/3
  vector is in the perfect matching polytope; sample PM N, use Odd = Q = E - N (a 2-factor): arms odd w.p. 2/3
  (expected 4/3 len), F-edges used w.p. 2/3 = 4/3 * 1/2.  Tight whenever Q u M is connected.
- => Any counterexample in this model needs a CONNECTIVITY DEFECT: tight cuts consisting only of F-edges (>= 4 half
  edges) that matchings in the 1/3-decomposition swallow entirely, with no cheaper fix.
- Scans: n0 <= 12 all templates: max exactly 4/3. n0 = 14 running.

## Lemma (own, 2026-11-26): parity hubs cannot beat 4/3
If an instance consists of x=1 arms (any lengths, rigid or not) joined at 3-terminal hubs of negligible length, the
tour can choose the odd arms as a 2-factor Q of the (bridgeless cubic) hub graph drawn from the 1/3-PM decomposition:
cost <= 4/3 of the arm LP. => a counterexample needs hubs whose own pattern costs exceed 4/3 of their LP on average
(avg over the three "pair" patterns), AND whose all-even pattern also exceeds 4/3 L.
Corollary of Boyd–Carr: hubs made of 1/2-triangles never do. Target: square (4-cycle) hubs, theta != 1/2, nested designs.

## Square points with rigid arms (2026-11-26)
- k <= 5 squares exhaustive: all certified <= 4/3 except square donuts, gap (4k-6)/(3k-4) < 4/3.
- Certificate (clean-1/3) proves <= 4/3 for ~all random k=6 templates. A counterexample here must defeat the certificate
  AND be tight — never observed together.

## Sharpened target (2026-11-26)
Every 4/3-tight instance found in any class has ZERO length on all fractional edges (Lemma A equality case: generalized prisms).
A counterexample must be tight (>= 4/3) with POSITIVE fractional-edge lengths — never observed. Where fractional edges carry
length, tours gain on hubs (e.g. 1/2-triangle: tour t vs LP 1.5t), and every design balanced so far loses that gain back.

## Why prism-like designs can't be tight with positive hub lengths (own analysis, 2026-11-26)
Prism with arm units (P = odd traversal, T = connected even cover, T2 = split even cover, L = LP) and 1/2-triangle hubs (len t):
tour = min(2P + T2 + 4t  [even arm split -> hubs must connect internally],  2P + T + 2t), LP = 3L + 3t.
Hub saturation (4t vs 3t) requires the first option to bind, i.e. T - T2 >= 2t, while arm saturation needs T2 = 2L, P = L.
But T <= 2P (path out and back) and T2 <= T, so T - T2 > 0 forces T2 < 2P: the arm loses exactly what the hub gains.
Finite paths realise the trade-off exactly (T - T2 = 2L/p) -> classical 1 + 1/(3+2S) family. Dead for all 2-terminal arms.

## Escaping Lemma A: ladder arms (2026-11-26)
A ladder (rungs x=1, rails x=1/2) has zigzag (odd) cost = L and even cover = 2L when length sits on the RAILS only, i.e. it
is a "fractional rigid arm". Three ladders between two hubs = 4/3-tight with POSITIVE FRACTIONAL lengths (Lemma A's
equality case is not the only tight mechanism). Twist idea: hubs = 1/2-matchings of rail-ends; zigzag exit rail depends on
rung parity, so hub matchings can make the 4L tour patterns fail to close into one tour. Caveat: zero-length hub edges /
rungs make repairs free (contracting them gives a plain prism), so hub/rung lengths must be positive, which dilutes.
Small ladders (2,2,3): max 6/5. Long ladders (4..6 rungs) running: search/thick_prism.py.

## Reduction: path-TSP gap > 3/2 (with cheap closed cover) => TSP gap > 4/3   (own, 2026-11-26)
Chain of copies of an s-t path-LP gadget (links of length lam): limit gap = max (2P - T2)/(L + P - T2) (lam = P - T2).
With P = r L and T2 = L (closed cover as cheap as the LP, e.g. cycle with antipodal s,t): gap = (2r - 1)/r.
Standard path-TSP example r = 3/2 gives exactly 4/3 (another tight family). The path-TSP integrality gap is OPEN in
[1.5, 1.5273] (Zhong 2020 upper bound); r = 1.5273 would give 1.345 > 4/3. So disproving path-TSP's 3/2 conjecture with
a gadget whose closed cover is ~L disproves the 4/3 conjecture. Exact small path gaps (path-LP vertices from CHP lists):
n=6: 7/6, 7: 6/5, 8: 5/4, 9: 14/11 (slowly -> 3/2, like the cycle family).
Absurd ideas checked and dead (analysis): zero-distance clusters (= contraction), uniform x on K_n (random tour = LP),
mod-3/Grinberg obstructions (2/3-points dominated by half-integral templates), hierarchical degree cuts with path-hard
children (closed-detour option gives exactly (2r-1)/r, same bound).

## Lifting principle (Santos/Hirsch style) and the 4-terminal law (2026-11-26)
Counterexamples to "impossible" conjectures typically come from a SEED violating a weaker local property + a LIFTING.
Our liftings and their seed conditions:
- prism / cubic hub graph of 2-terminal gadgets: 2P+T2 > 4L or 2P+T > 4L (laws 2, 2'); none found (m<=10 exhaustive, nested grammar).
- chain: (2P-T2)/(L+P-T2) > 4/3  <=>  2P+T2 > 4L; with T2=L reduces to path-TSP gap r > 3/2 (open, in [1.5,1.5273]).
- ATSP -> STSP rigid in/out encoding: seed = half-integral ATSP gap > 4/3 (exists at n=9); but certificate kills encodings.
- 4-terminal children (tight cut of four 1/2-edges) in any 4-regular parent (JKW degree-cut regime):
  per-child options pair-pass r L + b, detour/double m L + 2b  ->  ratio (2r-m)/(1+r-m) > 4/3  <=>  2r + m > 4,
  r = cheapest of the 6 terminal-pair Hamiltonian passes, m = min(closed detour, double pass, multi-terminal covers).
  CHECKED (lit/four_terminal.md): 380 children from n<=11 all satisfy 2r + m <= 3.25 < 4; composites <= 13/11.
- Skew-port 4-terminal gluing (non-half-integral, lit/skew4.md): 259,425 skew pieces extracted from n=8..12;
  exact gluing across priority even-denom types <= 4/3 (4/3 hits collapse to Lemma A hidden prisms).
- Interior fractional length (lit/interior_and_facets.md): the empirical 3.5-interior slope is FALSE; a k-rung
  zero-length-rung parallel ladder (seeded by t14 #69 (0,6)) achieves exact interior slope 4 - 2/k -> 4.0 while
  satisfying 2P + T <= 4L. Half-integral path-LP gadgets have only integer cuts; non-half-integral narrow-cut chains
  (cuts 4/3, 3/2, 5/3) and sampled v12/hi13/hi14 gadgets still obey 2P + T <= 4L and P <= 1.5L.
- Wave 2 constraints (lit/wave2_results.md): 3-terminal Connected Hub Law sum c_conn <= 4L_H holds across 1,129 unique
  hubs (v8..v12, t12, t14); exact directional derivatives at 39 4/3-tight instances all <= 4/3 (6-prism = 1.0);
  path-LP jumping narrow-cut chains & CEM (up to 10 narrow cuts, 6 jumps) stay <= 4L on 2P+T / 2P+T2 and <= 1.25L
  non-rigid P; non-prism skew 4-port gluing at frac_share >= 0.35 caps at 14/11.
- Wave 3 constraints (lit/wave3_results.md): non-rigid s-t PathSEP(14..16) walks & spliced jumping chains cap at 1.375
  (1.25 NHI); path-stretching rank-2 ladders/bipartitions/crowns dilutes strength (<= 8/7); 103/107 prism-free n0=18
  cubic templates certify <= 4/3 (4 uncert all 6/5); k=6 squares <= 15/13; prism-free SEP(17,18) walks <= 15/13.
