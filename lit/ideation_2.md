# Ideation 2: constructions outside the arms+hubs / 2-terminal paradigm (positive fractional lengths)

2026-11-26. Read: map.md, dead_ends.md, lit/ideation_1.md, lit/structural_results.md (+ the parallel map.md entry "Escaping
Lemma A: ladder arms"; twisted-ladder prisms are being run by the coordinator, so they are NOT repeated here).
Scratch scripts: /tmp/claude-1000/-home-fluxx-Workspace-4-3-conj/c92d4544-16cb-405e-89c4-9afe3473335d/scratchpad/
(kdesign.py, gram_k.py, scan_k.py, scan_pt.py, snark23.py, k4hub.py, rgap.py, ...; may be wiped -- key code inline).
All numbers are float search (engine/core.py, engine/rigid.py, engine/chain.py oracles, galg), NOT gate-verified.

STATUS: complete (2026-11-26); summary table at the end.

---------------------------------------------------------------------------------------------------------------------
## 0. Two general observations made on the way (useful beyond this note)

### 0.1 Quasi-convexity kills the 2/3-uniform route as a separate class
Gap+ is quasi-convex: if x = sum_i lam_i v_i (v_i in SEP) then for every c, tour(c) <= max_i Gap+(v_i) * min_i c.v_i
<= max_i Gap+(v_i) * c.x.  For a 3-edge-connected cubic G, (1/3)1 = sum lam_M 1_M over perfect matchings (Edmonds), so
   x = 2/3 everywhere = sum_M lam_M ( 1 on M, 1/2 on G - M ).
=> Gap(2/3 on G) <= max_M Gap(half-integral cubic template (G, M) with FINITE arms).  The whole 2/3-uniform class
(Tutte/Meredith/snark attempts) is dominated by half-integral cubic templates; for n <= 18 these are CHP-covered.
Numbers: Petersen 2/3: 1.1000 (11/10).  Both Blanusa snarks (n=18, the only cyclically-4-edge-connected
non-Hamiltonian cubic graphs on 18 vertices in results/nonham18.g6): 1.055556 (19/18) each, worst lengths uniform.

### 0.2 Composition theory reduces to per-piece "laws" (and the 1/3-PM argument extends to ANY hub graph)
Pieces: 2-terminal gadgets g with P (Ham s-t path), T (connected even cover), T2 (even cover, components at s or t), L.
Glue copies on the edges of ANY bridgeless cubic hub graph K with zero-length 1/2-triangle hubs.  A tour = (J, C):
J = odd gadgets (an even subgraph of K), C = even gadgets used CONNECTED (T) so that J u C spans K connectedly.
For a perfect matching N of K, Q = E - N (2-factor), C subset N: cost = |Q| P + |C| T + (|N|-|C|) T2
   = sum_{e in C} (2P + T) + sum_{e in N-C} (2P + T2)     (|Q| = 2|N|)
so EVERY such composition is <= 4/3 as soon as each gadget satisfies BOTH
   (law 2)   2P + T2 <= 4L      and      (law 2')  2P + T <= 4L.
Non-Hamiltonicity of K is irrelevant then (it only forces some gadgets into C).  Series composition preserves both laws.
Law 2' is NEW (prisms never test it: in a prism 2P+T is dominated by 2P+T2).  Evidence below (C1).

---------------------------------------------------------------------------------------------------------------------
## C1. Non-Hamiltonian hub graph of "connectivity-defect" gadgets (Petersen of gadgets)            VERDICT: dead mod law 2'
- Support: K = Petersen (cubic, non-Hamiltonian; every 2-factor = two 5-cycles); each vertex a 1/2-triangle hub (length 0);
  each edge of K a copy of a 2-terminal path-LP gadget g (cut a 1-edge s-t of a SEP vertex) with s,t identified with hub
  vertices.  x = gadget x inside, 1/2 on triangles.  SEP-feasible for any path-LP gadget.
- Lengths: on the gadgets' FRACTIONAL edges (hubs 0).  Intended gadget: on the law-2 line (2P+T2 = 4L) with T > T2
  (a gadget whose connected even cover costs more than its split even cover).
- Heuristic: the 1/3-PM tour uses a 2-factor Q of K as odd gadgets; Q always has >= 2 cycles, so >= 1 even gadget must
  be CONNECTED (T, not T2).  Exact limit (hub length 0): gap = max_l min_J [|J|P + (comp(J)-1)T + rest*T2]/(15L); Petersen
  patterns (|J|,|C|,|rest|) = (10,1,4),(9,1,5),(8,2,5),(6,4,5),(5,5,5),(0,9,6).  With P=L+d, T2=2L-2d, T=T2+D:
  10P+T+4T2 = 20L + D  => gap = 4/3 + D/(15L) for small d.  Escapes law 3 (which assumed even arms connect for free, true
  only for rigid arms with T=T2) and law 2 (prisms have Hamiltonian K, never charge T-T2).
- Why it fails (proved, §0.2): 10P+T+4T2 = 4(2P+T2) + (2P+T), so it needs a gadget violating law 2' (2P+T <= 4L).
- Computed:
  * grammar gadgets (search/grammar.py, all 17 expressions to depth 2, exact galg): Petersen gap = 1.333333 EXACTLY with
    LP upper bound 1.333333 (certified, all path-like at the optimum: P=1,T=T2=2).
  * bonndata gadgets (every vertex n=6..9, every 1-edge cut, non-rigid, exact HK oracles): best Petersen gap 1.226667
    (n9 #51), worst lengths positive on fractional edges, P=1,T=2,T2=1.6.
  * law 2' scan: max_l (2P+T)/L over ALL gadgets from bonndata n=6..10 = 4.000000 exactly (attained by bare-edge-like
    lengths P=L, T=2L).  Law 2' holds for m <= 10.
- Bonus: on a cubic K of large girth the composite gap tends to min(2P+T2, 2T+T2)/(4L) -- a STRONGER amplifier than the
  prism (which needs T+2T2 > 4L).  Any law-2 violator with 2T+T2 > 4L would give a counterexample via a high-girth K.
  (Chain composition already amplifies 2P+T2 alone, and is capped for m <= 10, so this adds nothing new for m <= 10.)

## C2. Irreducible cores: 2/3-uniform points on snarks (cyclically 4-edge-connected, non-Hamiltonian)  VERDICT: weak/dead
- Support: Petersen (n=10), the two Blanusa snarks (n=18; the only cyclically-4-edge-connected graphs in
  results/nonham18.g6).  x = 2/3 on every edge (no 1-edges at all: all LP mass is fractional).
- Heuristic: no tight 2- or 3-cuts => none of the composition laws applies; every 2-factor has >= 2 odd cycles.
- Escapes (1)-(3) trivially (no arms, no small cuts).  BUT §0.1: dominated by half-integral cubic templates (G,M).
- Computed (core.gap_of_point, exact HK): Petersen 1.100000 (iters 62); Blanusa-1 1.055556, Blanusa-2 1.055556
  (iters ~200, 40 s each).  Worst lengths UNIFORM (frac share 1).  Excess = one extra edge.  High connectivity = many tours.

## C3. 4-terminal clique hubs (K4 with x = 1/3) on 4-regular hub graphs (non-half-integral, 4-terminal)  VERDICT: dead (=1)
- Support: each vertex of a 4-regular K replaced by K4 on 4 terminals, x=1/3 on hub edges, rigid arms x=1 along K.
- Heuristic: connected hub patterns are expensive (all-odd star 3l, pair path 3l, Ham cycle 4l vs hub LP 2l).
- Why it fails (analytic): K is Eulerian, so all arms odd; hubs use perfect matchings (= transitions, cost = hub LP for
  uniform lengths) along an Euler circuit.  With skewed matchings (0,m,m), cheap transitions give <= 2N/3 trails and
  merges cost m each: tour <= (2/3)N m = hub LP.  Ratio <= 1.
- Computed (rigid.Template, stabilised): K = K5 (n0=20): 1.000000 (ub 1.000000); octahedron (n0=24): 1.000000.

## C4. theta-skewed square points (Boyd-Carr points, theta != 1/2; a FUNDAMENTAL class)               VERDICT: dead
- Support: k disjoint 4-cycles with values alternating theta, 1-theta; rigid arms = perfect matching between squares.
- Heuristic: the 1/3-PM certificate needs P(f in N) >= 1 - 4theta/3 on theta-edges -- harder for theta < 1/2; donut
  mechanism (fractional edges carry length) in a non-half-integral setting.
- Computed (rigid limit): donut (heavy 1-theta edges parallel to the ring; the other orientation violates SEP:
  bridge-unit cut 4 theta < 2):  theta=1/2: k=4 1.25, k=5 1.272727;  theta=1/3: 1.071429, 1.105263;  theta=1/4: 1.0,
  1.037037.  Random SEP-feasible Boyd-Carr points k=4 (n0=16): theta=1/3 best 15/13 = 1.153846 of 37 samples;
  theta=1/4: ALL 33 samples exactly 1.000000.
- Why: the ring must run on the heavy (1-theta) edges, so the LP pays 2(1-theta) per square instead of 1: skew only
  dilutes the donut.  Consistent with ideation_1 (theta = 1/4 always certified).

## C5. Petersen of 3-terminal hubs: testing the CONNECTED pair-pattern law (3')                       VERDICT: see results
- Support: K = Petersen; every vertex = a copy of a 3-terminal hub H (one side of a 3-arm cut of a SEP vertex, n <= 10:
  34 hubs after cheap dedupe, incl. two non-half-integral ones with x in {1/4,1/2,3/4,1}); every K-edge = rigid arm.
- Point: law (3) was tested only in prisms (hub+triangle, hub+hub), where the 2-factor of the hub graph is Hamiltonian
  and every hub may use its SPLIT pair pattern (third terminal hanging off its doubled arm).  On Petersen every 2-factor
  has two 5-cycles, so >= 2 hubs per tour must use CONNECTED pair patterns c_conn(p).  A hub with
  avg_p c_split(p) = 4/3 L_H (tight, allowed by law 3) and c_conn(p) > 4/3 L_H would beat 4/3.  Hub fractional edges
  carry the length (positive by design); arms make the parity.
- Escapes: law 3 as stated (split freedom), law 2 (no 2-terminal pieces), Lemma A (hub lengths > 0 needed).
- Analytic check, 1/2-triangle hub (length t): c_split = t, c_conn = 2t = (4/3)(1.5 t): law 3' holds with equality.
- Engine: exact gadget algebra (galg) composed along the Petersen order [0,1,5,6,2,7,3,8,4,9] + stabilised row generation;
  all 10 hub copies share lengths (=> a valid LOWER bound on the instance's gap).  The first attempt via rigid.Template
  MILP (n0 = 30..70) did not converge (ub stuck at 2.0) and was abandoned.
- Computed (13 hubs: #1-11, #14 (x in {1/4,1/2,3/4,1}), #18 (x in {1/4,3/4,1}); plus triangle hub #0):
  EVERY one gives exactly 1.333333 with LP upper bound 1.333333 (certified within float), except hub #7 (v9#43) which
  stopped at lb 1.272125 / ub 1.333333 (time limit).  At the optimum the hub LP share is 0: Lemma-A equality again.
  => law 3' (connected pair patterns) holds for these hubs; non-Hamiltonicity of the hub graph buys nothing.
- Forcing hub (fractional) LP share >= 0.3 (same engine + one LP row): triangle hub 1.2505..1.2533 (lb..ub),
  hub #4 (v8#12) 1.2610..1.2656.  So "tight with positive fractional length" fails here too: positive hub length
  costs ~0.07-0.08 of gap at share 0.3.

---------------------------------------------------------------------------------------------------------------------
## Summary table (all float; none above 4/3; nothing saved to best_instances/)

| # | construction | escapes | smallest instance run | computed gap | frac/hub LP share at optimum |
|---|---|---|---|---|---|
| C1 | Petersen of 2-terminal gadgets (T > T2) | law 3 (connect-for-free), law 2 (prism) | grammar d<=2 (17), bonndata m<=9 | 4/3 exactly (certified) / 1.2267 | >0 (bonndata) |
| C2 | 2/3 on snarks (irreducible cores) | (1)-(3) all (no arms, no small cuts) | Petersen n=10; Blanusa x2 n=18 | 1.1000; 1.0556, 1.0556 | 1.0 |
| C3 | K4(1/3) 4-terminal hubs on 4-regular K | 3-terminal laws, half-integrality | K5 n0=20, octahedron n0=24 | 1.0000, 1.0000 | 0.5 |
| C4 | Boyd-Carr theta-squares (theta != 1/2) | half-integrality, clean-1/3 cert | donut k=4,5; 70 random k=4 | <= 1.1538 (theta=1/3), 1.0 (1/4) | ~0.5 |
| C5 | Petersen of 3-terminal hubs (law 3') | split freedom of law 3 | 14 hubs from n<=10 vertices | 4/3 exactly (13 certified) | 0 (forced 0.3: <= 1.266) |

## New laws / reductions recorded
- Law 2' (NEW): 2P + T <= 4L for every 2-terminal gadget.  Verified max_l (2P+T)/L = 4 exactly over ALL gadgets from
  bonndata vertices n = 6..10 (and a partial sample of n = 11).  Tight at bare edges (P=L, T=2L, T2=0).
- Lemma (proved, §0.2): laws 2 + 2' => every bridgeless cubic hub graph of gadgets with zero-length hubs is <= 4/3,
  PER perfect matching (no averaging).  Hamiltonicity of the hub graph is irrelevant.
- Quasi-convexity (§0.1): 2/3-uniform cubic points are dominated by half-integral cubic templates.
- Picture that emerges: decomposable instances (2-/3-cuts) reduce to per-piece laws 2, 2', 3, 3' (all hold for pieces
  with <= 10 vertices); irreducible cores tested (snarks, 4-regular clique-hub cores) sit near 1 because high
  connectivity means many tours.  The remaining loopholes are (a) a law violation by a piece with 11-16 vertices
  (law-2/2' scans at m=11 are cheap per gadget but there are ~20k gadgets), and (b) compositions along tight
  4-cuts (twisted ladders / C3 of ideation_1), where pattern distributions are not fixed by marginals.
