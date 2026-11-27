# Dead ends (do not repeat)

Format: date — experiment — result — why it died.

## 2026-11-26 — Chain composition of gadgets (cut an x=1 edge s-t of a SEP vertex, chain k copies)
- Limit gap (k->inf) = max_{l,lam} min(P+lam, T2+2lam)/(L+lam). Scanned all bonndata vertices n=6..10, every x=1 edge.
- Best limits: 8/7, 7/6, 6/5, 17/14, 16/13 (n=6..10). Each ~ the 3-path value at n+3. Below 4/3. Not a new mechanism.

## 2026-11-26 — Prism-gadget reduction (rho test)
- Replace the 3 paths of the Benoit–Boyd prism by copies of a 2-terminal gadget (path-LP point on S, terminals s,t).
  With negligible triangle lengths: OPT/LP -> rho/3 where rho = max_l min(2P+T2, T+2T2)/L
  (P = Ham s-t path, T = closed tour, T2 = cheapest closed cover whose components each contain s or t).
  rho > 4 would give a counterexample with n ~ 3|S|+6.
- Gadget extreme points on m vertices = SEP vertices on m vertices minus an x=1 edge. Scanned ALL for m=6..10.
- Result: max rho = 4 - 2/(m-1) attained only by the plain path. The best genuinely fractional gadget on m vertices
  has rho = path value on m-3 vertices (3.25, 3.333, 3.5, 3.6, 3.667). Fractional structure wastes 3 vertices.
- Why dead: within this composition the plain path is optimal; it only reproduces the 4/3 limit from below.
  (Could revisit for m=11,12 but trend is exact and monotone.)

## 2026-11-26 — Series-unit reduction (sigma test)
- Arms of the prism = long series chains of a 2-terminal unit; gap -> sigma/3, sigma = max_l min(2P+T, 3T)/L.
- All units from bonndata m=6..10: max sigma = 4 EXACTLY (checked in rational arithmetic), attained only by
  degenerate lengths (unit behaves as a single edge: P=1,T=2,L=1). Never > 4.
- Why dead: 2-terminal (2-edge-cut) compositions appear locally capped at 4/3. Counterexample needs non-local structure.

## 2026-11-26 — Port-constrained clusters (analytic)
- Clusters = cycles alternating rigid arms (len alpha) and heavy F-edges (x=1-theta, len 0); light F-edges (x=theta=1/r,
  len 1) join clusters; pairs of lights at a heavy edge form a "port". Tour either keeps ports (light cost ~2/cluster via
  a spanning tree of length-2 port-cycles) or switches ports (extra arm alpha). Per cluster: tour ~ min(r a+2, r a+1+a),
  LP = r a + 1 -> max (r+2)/(r+1) = 4/3 at r=2 (theta=1/2), alpha=1. Same mechanism as the prism/donut. Dead.
- Also analytic: theta->0 "2-factor + light edges" contracts to a uniform 2/k point on the cluster graph: no gain.

## 2026-11-26 — Rigid-arm half-integral cubic templates, exhaustive n0 <= 14
- All non-isomorphic (cubic G, perfect matching M) with x = 1 on M (rigid long arms), 1/2 on G-M:
  n0=6:3, 8:10, 10:47, 12:330, 14:3184 templates.  Max limit gap = 4/3 EXACTLY at every n0 >= 6; never above.
- theta-refinement (x re-optimised over SEP for worst lengths) at n0=12: still 4/3.
- Explained by own lemma (map.md): 1/3-PM decomposition gives 4/3 unless connectivity defects bite; they don't at this size.

## 2026-11-26 — Ideation round 1 (lit/ideation_1.md) + facet strengths (lit/facet_strength.md)
- Lemma A (agent, proved): fractional edges of length 0 => gap <= 4/3. Counterexample needs length on fractional edges.
- Clean-1/3 certificate (agent, proved): LP over PMs certifies <= 4/3 for all lengths/subdivisions. Empirically every
  4/3-tight template is certified; uncertified ones stay <= 9/7. "Tightness and connectivity defect never coexist" (n0<=14).
- Hub substitution across 3-arm cuts: reduction to single hub (37 hubs from n<=10: exactly 4/3). Square donuts (4k-6)/(3k-4).
- Facet strengths: comb 10/9, clique tree 8/7, path ->4/3, crown 11/10, hypohamiltonian 11/10, star <= 4/3 (agent proof),
  domino-parity <= 10/9 (agent proof), ladder ~8/7 (pattern). OPEN: bipartition with >=3 handles, binested, GDP, chain.
- Bond+triple square design (own, search/bondtri.py): s=6 gives 7/6 for 5 random arrangements. Tour dodges via other patterns.
- Bond+triple s=12 (n0=48, seed 1): timed out; LP upper bound 1.305 < 4/3, so this instance cannot beat 4/3. Dead.

## 2026-11-26 — Meredith graph (n=70, x=1/2, Petersen outer)
- Engine A with Concorde: first separation (uniform lengths) exceeded Concorde's 1h limit (massive ties). Not feasible here.
- Analytic: a K_{4,3} block is traversed by ONE a-b-a-b-a-b-a pass using 2 of its 4 outer edges (two passes need 5 a's).
  So tours ~ Hamiltonian cycle of outer Petersen(+doubled spokes) + O(1) extra block edges for non-Hamiltonicity.
  LP ~ 60w + 10mu per instance; extra O(1)*w => gap 1 + O(1/n). Dead.

## 2026-11-26 — Bipartition inequalities (Boyd–Cunningham 1991), any number of handles (lit/bipartition.md)
- Agent proof: SEP >= rhs - h via a dual with no handle weight => strength <= 1 + h/(3h+2t) < 4/3 for every tight bipartition.
  Scans n<=16: max 7/6 (h=2, K_{2,3}), 8/7 (h=3,4). Dead.

## 2026-11-26 — Square points (theta=1/2, Boyd–Sebő class), rigid arms, EXHAUSTIVE k=4 squares (n0=16)
- 20 isomorphism classes (search/square_enum.py, nauty canonical dedup, stable over 20k extra samples).
- 19/20 certified <= 4/3 by clean-1/3 certificate; remaining one: exactly 5/4. k=5 running.
- Square points k=5 (n0=20): 94 classes, 93 certified <= 4/3; the uncertified one = 14/11. The uncertified k=4 (5/4) and k=5 (14/11)
  templates are SQUARE DONUTS: gap (4k-6)/(3k-4) -> 4/3 from below (worst lengths: one matching per square + two arms).
  => In square points (rigid arms), everything is certified or donut-like. Sampling k=6,8 running (expect donuts).

## 2026-11-26 — n0=16 uncertified-but-4/3-tight templates (18+ found)
- theta-refinement: all stay exactly 4/3.
- Inspected #2538: hubs = two odd F-cycles (9,7), worst lengths = 1/3 on three arms, ZERO on all fractional edges.
  This is the equality case of Lemma A (fractional lengths 0 => <= 4/3; defects repaired for free). Not real coexistence.
- Square sampling: k=6 (20000 samples): 1007 certified, 1 uncertified (5/4). k=8 similar so far.
- Square sampling k=8 (n0=32, 5000 samples): 3816 certified, 14 uncertified, best 5/4. Dead.

## 2026-11-26 — Defective units as prism arms ("defect amplification")
- Unit = uncertified template (square donut k=4, 16 vertices) with one arm cut open; 3 copies as the arms of a prism.
- Non-rigid unit test: rho = 3.375 < 4, sigma = 4 (degenerate). Exact rigid composite (n0=54, search/prism_of_units.py):
  gap exactly 4/3 — worst lengths collapse to the outer prism (Lemma A equality). Defects never get charged.

## 2026-11-26 — Rigid-arm half-integral cubic templates, EXHAUSTIVE n0 = 16
- All 41460 non-isomorphic (G, M): 2154 solved directly + rest certificate-first (search/cert_scan.py):
  1855 uncertified solved exactly. Max limit gap over all = 1.333333333 (exactly 4/3). Never above.
- So: every cubic half-integral rigid template with n0 <= 16 has gap <= 4/3 (n0 = 6..16 exhaustive).

## 2026-11-26 — Grammar of nested 2-terminal gadgets (search/grammar.py, exact via galg)
- Path-TSP 3/2 example (cycle, s,t antipodal: P=1.5L, T=T2=L) and the plain path (P=L, T2=2L) BOTH lie exactly on
  2P + T2 = 4L. A gadget above this line (rho > 4) would give a counterexample (prism of 3 copies).
- Grammar: E (rigid edge) | S(A,B) series | H(A,B) triangle-theta | Q(A,B,C) square-theta. All 17 expressions to depth 2:
  rho = sigma = 4 EXACTLY with LP upper bound 4 (certified). (H-only expressions are triangle points anyway: Boyd–Carr.)
- Strong evidence 2P + T2 <= 4L is a law for 2-terminal gadgets (it is the conjecture restricted to prisms of gadgets).

## 2026-11-26 — 3-terminal "cycle hub" (terminals at 120 degrees; 3-terminal analogue of the path-TSP 3/2 example)
- Pattern costs: every pair pattern = 4/3 L, all-even = L. Prism of two such hubs: tight exactly 4/3 at lambda = L/3.
- But the explicit SEP point needs a 1/2-triangle bypass at each terminal and x=1 arcs: a TRIANGLE POINT (Boyd–Carr <= 4/3),
  hub length sits on x=1 arcs (Lemma A regime). Not new.

## 2026-11-26 — Weighted x=2/3 on Tutte graph (n=46), Tutte-fragment amplification idea
- Rationale: 2/3-uniform cubic class has only the 27/19 upper bound (HNR) when lengths are weighted; Tutte fragments force
  Hamiltonian traversals to avoid one terminal pair (verified: fragment terminal pair (6,23) has no Hamiltonian path).
- Engine A + Concorde: lower bound 1.017 (perturbed uniform lengths); cutting planes degenerate (ub frozen at 1.5: LP parks
  length on single non-rigid edges which tours simply avoid). Exact gadget algebra: out of memory (cut-width too large in Python).
- Analytic: forbidden-pattern surcharge in a fragment is a few edge-lengths; with lengths concentrated to make it count, the
  metric degenerates and tours avoid those edges. Prior low. Parked (needs C gadget algebra to evaluate properly).

## 2026-11-26 — Ideation round 2 (lit/ideation_2.md; code in search/ideation2/)
- PROVED: gadgets on edges of ANY bridgeless cubic hub graph (1/2-triangle hubs) <= 4/3 if each gadget satisfies
  law (2) 2P+T2 <= 4L and law (2') 2P+T <= 4L. Law (2') checked: max exactly 4 over bonndata gadgets n=6..10.
- 2/3-uniform points dominated by half-integral templates (quasi-convexity) — not a separate route.
- C1 Petersen-of-gadgets: exactly 4/3 (grammar gadgets), 1.2267 (bonndata m<=9). C2 2/3 on snarks: Petersen 1.10,
  Blanusa 1.0556. C3 K4 (x=1/3) hubs: 1.0. C4 theta!=1/2 squares: worse than theta=1/2. C5 Petersen of 3-terminal hubs:
  13/14 exactly 4/3, optimum puts zero length on hubs.
- Twisted ladder prisms (own): (4,4,5) 1.207, (5,5,5) 1.222, (4,5,6) 1.219 — NOTE rigid MILP may not converge at n0>=30,
  these are lower bounds. Trend toward 4/3 from below.
- Remaining loopholes per agent: (a) a 2-terminal piece with 11-16 vertices violating law (2)/(2'); (b) tight 4-cut gluing.
- Grammar depth 3: 527 nested square/triangle expressions evaluated, all rho = sigma = 4 exactly; stopped (no variation).
- Twisted ladder prisms stopped: (4,4,5) 21 hub-twists max 1.2069; (4,5,6) 9 max 1.2190.

## 2026-11-26 — RIGID LIMIT of every CHP vertex (sup over all path-stretchings; search/rigid_limit_scan.py)
- Stretching 1-paths never lowers the gap (VVBM L3), so each SEP vertex with 1-edges seeds an infinite family; its rigid
  limit is the family's sup. CHP computed gaps only at native n; VVBM bounds families only for excess <= 6.
- n=6..10 complete: excess<=6 max exactly 4/3; excess 7 (uncovered) max 1.25.
- n=11 (partial): excess 7 max 1.25, excess 8 max 1.20. n=12 (partial): excess 7 reaches EXACTLY 4/3 (lb=ub), excess 8 max 1.25.
- The excess-7 4/3 cases (idx 603, 617 at n=12) are hidden prisms: 1/3 on three rigid paths, ZERO on all fractional
  edges (even 1/4, 3/4 ones) — Lemma A equality. Higher excess => lower limits (consistent with VVBM few-edges hypothesis).

## 2026-11-26 — ATSP -> STSP rigid-arm encoding (Santos-style lifting; search/atsp_encode.py)
- Half-integral ATSP LP point (sigma1+sigma2)/2 -> cubic bipartite half-integral template (rigid in/out arms). ATSP
  half-integral gap > 4/3 from n=9 (11/8 [SBG]); encoded n0=18 lies beyond all symmetric verification.
- Random derangement pairs: n=6: 94/94 certified <= 4/3; n=9: 101/102 certified, uncertified one = 6/5.
  Mechanism: doubled arms release direction, and the 1/3-PM certificate exploits exactly that. Large samples n=9,10 running.
- ATSP encoding n=9 DONE: 30000 samples, 9268 SEP-feasible, 9198 certified <= 4/3, 70 uncertified, best 9/7.
- ATSP encoding n=10 DONE: 9546 SEP-feasible, 9493 certified <= 4/3, 53 uncertified, best 9/7. Encoding route dead.
- Rigid-limit scan n=11 COMPLETE (all vertices with 1-edges): excess 3-6 max 4/3; excess 7 (1996 vertices, uncovered by
  VVBM) max exactly 4/3 (hidden prisms); excess 8 (1792) max 1.25. => no stretching family of any 11-vertex SEP vertex beats 4/3.

## 2026-11-26 — Discovery searches (model-free)
- Forward CEM over weighted graphs (search/cem.py) + exact polish (search/polish.py): calibrated (n=10 rediscovers 20/17).
  n=18: best polished 27/22 (n+4 support), 1.204 (n+6). Running.
- Reverse CEM over SEP vertices scored by rigid limit (search/rcem.py): n=14 converges to a 4/3 PLATEAU (hidden prisms).
- Objective shaping: gap subject to fractional edges carrying >= 30% of LP (rigid.Template.gap(min_frac_share)).
  Prism drops to 1.2333 under this constraint. Shaped searches n=14,16 running (target: beat 1.2333; >4/3 = counterexample).
- SHAPED SEARCH RESULT (not a dead end): n=14 vertex, n+5 support, half-integral: 7-cycle of 1/2-edges with two internal
  x=1 chords + a 1/2-triangle + paths. Gap vs fractional share s: 4/3 - s/6 (prism: 4/3 - s/3). Tours pay 7/6 of LP on its
  fractional part (prism hubs: 1.0). Saved best_instances/hub7_frac_efficient_n14.json. A fractional part paid at >4/3
  would be a counterexample. Pushing: shaped searches with s = 0.6, 0.9.
- BUG FIXED (rigid.Template.gap min_frac_share): best value counted the infeasible initial point. The "17/14 at share 0.9"
  was the uniform-length 14-vertex prism (artifact). Re-verified exactly (lb=ub): the 7-cycle hub structure beats the
  prism at every share (s=0.3: 1.2833 vs 1.2333; s=0.5: 1.25 vs 1.1667; s=0.9: 1.05 vs 1.0333). Shaped runs restarted.

## 2026-11-26 — Shaped discovery -> chorded hubs -> nested chords = LADDER (rediscovery), exact series
- Nested-chord hub family at fractional share 0.3: j=0..5: 1.2333, 1.2667, 1.2833, 1.2933, 1.3000, 1.3048; increments
  1/(5(j+2)(j+3)), sum 1/10 => limit EXACTLY 4/3. A nested-chord hub = ladder (rails = cycle arcs x=1/2, rungs = chords
  x=1) ending at the middle terminal: the "fractional rigid arm" derived analytically earlier. Limit = prism with one
  ladder arm: tight at 4/3 with positive fractional length (share <= ~1/3), never above 4/3.
- Both hubs chorded (7-cycles): s=0.3 up to 1.3000, s=0.5 up to 1.2609. Same mechanism.
- Corrected shaped reverse searches: s=0.3 best 1.2933 (n=14), s=0.6 1.200, s=0.9 1.1333; plateaus.

## 2026-11-27 — 4-terminal children in 4-regular parents (lit/four_terminal.md, search/fourterm/)
- 380 distinct children (tight 4-cuts of four 1/2-edges) from n=7..11 vertices. Seed ratio max 9/8; (2r+m)/L max 3.25
  (< 4): double pass always costs <= L. Exact composites (2-copy, doubled triangle, K5 parents, n up to 40): max 13/11.
- Law 2r + m <= 4 holds with wide margin. Remaining loophole: children |S| >= 9 with all six pair passes ~1.5L.

## 2026-11-27 — Long ladder prisms with twisted (matching) hubs, exact (search/ladder_galg.py, gadget algebra)
- s=4: 6/5, s=8: 34/27, s=16: 22/17 for every twist tried  =>  gap = 4/3 - 2/(3(s+1)) -> 4/3 from below; twist-independent.

## 2026-11-27 — Absurd-B: exotic LP points (lit/absurd_B.md, search/absurdB/)
- PROVED: odd denominators can't reach 4/3 (all integer cuts even, no 3-arm cuts; Lemma A T-join empty). Scans agree:
  max denominator 3 -> <= 6/5, denominators 5,7 -> <= 1.25. Only even (1/2-type) denominators reach 4/3.
- Symmetric cubic supports (GP(9,2),(9,4),(10,3),(11,2), flower snarks J5,J7): 1.09-1.20, falling with size.
- Mobius-twisted donuts: same as untwisted (one Z2 bit per junction).
- Law 2P+T(2) <= 4L with RIGID internal arms: bonndata n=7..9 all, n=10 partial, Boyd-Carr squares k=3: max exactly 4.
  TARGET: one gadget with P = 1.5L and T >= 1.05L would give a ring above 4/3.

## 2026-11-27 — Absurd-A: exotic metrics (lit/absurd_A.md, search/absurdA/)
- Diamond/Laakso graphs: exactly 1 — series-parallel => OPT=SEP for all weights (Cornuejols–Fonlupt–Naddef 1985).
  TSP-perfect graphs (OPT=SEP for all weights) are characterised by excluded minors incl. the PRISM (Fonlupt–Naddef 1992;
  Conforti–Fiorini–Pashkovich arXiv:1502.07714) => a counterexample's support must contain a prism-type minor.
- Hyperbolic sets 1.009, weighted Hamming/Johnson <= 1.05, metric products <= 1.08 (polished <= 1.215), optimised Euclidean
  1.078, l_inf 1.018, snowflake/truncation lower the ratio, sum of two permuted prisms 1.198 (drifts to one prism),
  l1 (cut-metric sums) lose nothing vs general, tied SEP face of (4,5,5) prism: all 11 vertices 1.232558 (plateau).
- Hubs without Hamiltonian port paths (Petersen-v, Coxeter-v): corridor limit exactly 4/3 with zero hub length;
  share s gives 4/3 - s/6 (same as 7-cycle hub). Any half-integral triangle-port hub averages exactly 4/3 of hub LP.
- Absurd-B update: Boyd-Carr square gadgets k=4 COMPLETE (all 85 SEP classes, rigid arms): max 2P+T2 = 2P+T = 4 exactly.

## 2026-11-27 — Law tests completed (rigid arms) + gadget hunt (search/gadgethunt/)
- Absurd-B rigid law scans n=10 (all 461 vertex records): max 2P+T2 = 2P+T = 4 exactly.
- Gadget hunt: scan of all n=11 gadgets: law2, law2p max 4.0. Targeted/learned searches m=12 (301 primitive gadgets),
  m=14 (2972 primitive): laws max 4.0; best P/L with T >= L = 1.5 exactly (antipodal-cycle corner; never beyond).

## 2026-11-27 — Primitive-gadget hunt (lit/gadget_hunt.md, search/gadgethunt/; fast exact oracle joracle.c)
- ~104k rigid-arm gadgets exact (lb=ub): all n=11 bonndata (24,135), all primitive cubic templates n0=12,14 (20,342),
  11% of n0=16 (32,533), corner CEM m=14..18 (17,022 vertices): max 2P+T = max 2P+T2 = 4 exactly.
- Corner P >= 1.5L: max T = max T2 = L exactly; requires zero fractional length (Lemma A regime).
- SHARPER EMPIRICAL LAW: 2P+T <= 4 L_rigid + 4 L_narrow + 3.5 L_interior (interior = fractional edges crossing no
  x-value-1 s-t cut); max(2P+T) = 4 - sigma/2 at interior share sigma. Violator needs interior fractional edges paid > 4.

## n0=16 cubic template gadget law scan — COMPLETE (2026-11-27)
All 41,460 templates in results/templates/t16.txt scanned with search/gadgethunt/cscan.py (3 workers,
out/cscan16_r{0,1,2}.tsv/.log). Max law2p = 4.0000000 (tight, never above), max Pmax = 1.5, cT = cT2 = 1.0. No law
violator among n0=16 cubic half-integral template gadgets. Dead end for this class.

## 2026-11-27 — Non-half-integral theta-cyclic & heterogeneous-theta templates (lit/theta_hunt.md, search/theta_hunt/)
- Generalized clean-1/3 certificate validated against engine/clean_cert.py (50 t12 templates) and ideation_1.md §0.2 counts.
- Exhaustive uniform+heterogeneous theta scans: t12 (1183 feas, 41 uncert, max 4/3), sq4 (435 feas, 2 uncert, max 6/5),
  sq5 (6189 feas, 10 uncert, max 5/4); t14 uniform {1/3,1/4} full (3919 feas, 127 uncert, max 7/6), t14 hetero step=4
  (840 feas, 38 uncert, max 4/3); t16 theta=1/4 disconnected 8+8 partial (idx 0..10700, 115 uncert rows, max 8/7).
- Explicit multi-component theta=1/3, 1/4 (p=2..4, n0=16..32) and hybrid triangle/square + 6/8/12-cycle grafts: max 4/3.
- Every 4/3 hit collapses to Lemma A equality (three x=1 arms at 1/3, zero length on all fractional edges). Dead.

## 2026-11-27 — Skew-port 4-cut gluing n=8..12 (lit/skew4.md, search/skew4/)
- Extracted 259,425 distinct non-(1/2)^4 4-terminal pieces from vertices8..12.txt.
- Exact rigid-arm 4-port gluing engine poracle4.c + glue4.py validated vs rigid.Template.gap() (diff <= 1.65e-13).
- Tested top-pressure pairs across priority skew types: 1/4/1/4/3/4/3/4 (320 runs, max 28/23), 1/4/1/2/1/2/3/4 (max 4/3),
  1/4/1/4/1/2/1 (max 4/3), 1/3/1/2/1/2/2/3 (max 14/11), 1/6/1/2/1/2/5/6 (max 5/4), 1/6/{1/3/1/2/1, 1/6/2/3/1, 1/3/2/3/5/6} (max 6/5).
- Both 4/3 hits inspected ([9,36]+[10,118] and [11,4578]+[12,12874]) collapse to Lemma A hidden prisms inside one piece.

## 2026-11-27 — 3.5-interior law disproved + non-half-integral/non-cubic 2-terminal gadgets (lit/interior_and_facets.md)
- Empirical 3.5-interior law BROKEN by t14 #69 (0,6) (int_slope = 3.600) and generalized to k-rung parallel ladder
  with exact int_slope = 4 - 2/k -> 4.0 (verified k=4..7: 3.5, 3.6, 3.6667, 3.7143; still satisfies 2P+T <= 4L).
- Proved: half-integral path-LP points have only integer cuts (narrow cuts 1 < x(delta(S)) < 2 require non-half-integrality).
- Explicit 3/4-, (2/3,2/3,1/3)-, and 2/3-rail narrow-cut chains (k=2..5, n=14..26): all max law2p = 4.0, Pmax <= 1.5.
- Non-half-integral v12 (800 strided of 21,545 primitive even-denom, 4,232 gadgets) & non-cubic hi13/hi14 (400 each,
  4,595 gadgets): max law2p = 4.0, max Pmax = 1.5.

## 2026-11-27 — Binested / multi-handle GDP facet strengths & JKW 4-regular cores (lit/interior_and_facets.md)
- Exact metric closure + TT evaluation (calibrated to 11/10, 7/6, 11/9): binested 3x3x2..3x3x3 all 1.0; K4 bipartition 7/6;
  prism degenerate bipartition 10/9; K4 ladder GDP 17/16; cut-metric ascent from 3-path stayed at 11/9 (n=15) and 26/21 (n=18).
- 25 JKW 4-regular x=1/2 cores (n=15..30, circulants, random 4EC, L(Petersen), L(J5), C5xC4, C5xC5): all lb <= 1.0000.

## 2026-11-27 — Wave 2: 3-Hubs, Directional Derivatives, Jumping Narrow Cuts, Non-Prism Skew4, & n=17..19 (lit/wave2_results.md)
- 3-terminal connected hub law (search/wave2_hubs/hub_conn_law.py): 1,129 unique 3-hubs from vertices8..12 + t12 + t14:
  max H_conn = 4.000000, max H_conn_f50 = 4.000000, max H_mix = 4.000000 (NHI hubs hit 4.0 at fs=1.0, never > 4).
- Exact directional derivatives at 4/3-tight points (dir_deriv.py): 39 instances (g18, t12#104, t14#388, coupled high-H_conn
  / NHI hubs): max dir_deriv = 1.333333 (6-prism itself has dir_deriv = 1.0). Zero perturbation escape from 4/3.
- Non-half-integral path-TSP with jumping narrow cuts (search/wave2_path/): 34 explicit jumping chains + path_cem at n=14,16
  (up to 10 narrow cuts, 6 jumping edges crossing up to 7 cuts): max law2p=4.0, law2=4.0, Pmax=1.5, P_nonrigid=1.25.
- Non-prism skew 4-port complementary gluing (search/skew4/scan_nonprism.py): 595 pairs across 7 skew port types with
  hidden-prism filtering and min_frac_share=0.35: max 14/11 = 1.272727 (f35 and f00, frac_share=0.4545).
- Uncovered general NHI n=17..19 (search/wave2_n17_19/): 63 lifted prism-free v12 points (lcm=3..6, max 8/7 = 1.142857)
  + anti-prism evo at n=17,18 (best_clean 1.0957 / 1.0547).

## 2026-11-27 — Wave 3 & Close-out: Deep Path Walk, Stretched Facets, Cubic18/Squares, & SEP(17,18) Walk (lit/wave3_results.md)
- Deep non-rigid s-t path walk (search/wave3_path_deep/): 27 spliced/2-path prism configs + PathSEP(14,15,16) walks:
  max P_nonrigid = 1.375 (2-path prism n=16); diamond jumping chains = 1.000; best NHI P_nonrigid = 1.2500.
- Path-stretched rank-2 & polar facets (search/wave3_facets/): 69 stretched ladders/3h/C6/crowns/Petersen (max 8/7 = 1.142857,
  stretching dilutes) + 180 polar base/subdivided NHI metrics (n=10..19, max 9/8 = 1.125000).
- Uncovered prism-free cubic18 & k=6,7 squares (search/wave3_cubic18/): 107 prism-free n0=18 templates across {1/2,1/3,1/4}
  (103/107 certified by clean_cert; all 4 uncertified = 1.200000); 32 k=6 squares <= 15/13 = 1.153846; 15 k=7 <= 1.0000.
- SEP(17,18) 1-skeleton walk (search/wave3_bilevel/): prism-free |supp| >= n+6 walk reached 15/13 = 1.153846 (n=17) and
  8/7 = 1.142857 (NHI n=17,18). Experiment closed out with no counterexample found.
