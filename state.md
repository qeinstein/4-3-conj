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

- Rigid-arm templates (engine/rigid.py, search/templates.py, search/rigid_scan.py): n0<=12 all non-iso (G,M)
  half-integral: max exactly 4/3 (66/330 attain it at n0=12). theta-refinement (rigid.refine) n0=12: max 4/3.
- Cubic x=2/3 non-Hamiltonian 3-edge-connected n=14,16: max 1.10 (weak).

## Progress log
- 2026-11-26: gate + engines built; literature done (lit/); every composition tried is capped at exactly 4/3.
  Best ratio found anywhere: 4/3 (limit, rigid templates) — never exceeded.

## Next
- n0=14 rigid scan running (results/rigid_t14_*.tsv); n0=16 templates generating (results/templates/t16.txt).
- Ideation agent -> lit/ideation_1.md.
- Think: structures with support > n+7 that are not prism-like.

## Data
- data/bonndata (gitignored): vertices6..12, half_integral_vertices6..14 (Cook–Hougardy–Petrich).
  README says all vertices enumerated through n=16 and half-integral through n=18 by them.

## 2026-11-26 (later): construction-first pivot (user: brute force unlikely to work)
- PROVED (own lemma, see map.md): arms + negligible-cost parity hubs <= 4/3 (1/3 vector in PM polytope of any bridgeless cubic hub graph).
- Pure 1/2-triangle + arm designs are triangle points: Boyd–Carr proved <= 4/3. Must use squares / longer F-cycles.
- Boyd–Carr points (cubic, 1-edge perfect matching, fractional edges = disjoint 4-cycles, theta free) are a FUNDAMENTAL class:
  a counterexample exists iff one exists there. Square points (theta=1/2) gap in [4/3, 10/7] (Boyd–Sebő).
- NEW TOOL engine/galg.py: exact k-terminal gadget algebra (states = arm parities + connectivity partition), ops
  union/arm/closed_value with linear cost tracking; engine/hubopt.worst_case = worst-case-length LP using it.
  Validated vs Held–Karp (18-vertex triangle designs, 12-vertex square designs): exact match.
  => exact gap of recursive/fractal structured instances of unbounded size.

## RESUME POINT (2026-11-26, usage limit reached)
Running local jobs (check results on resume, do not restart if still alive: `pgrep -fa python3`):
- search/meredith.py petersen -> results/log_meredith.txt, results/meredith_petersen.json (n=70 Meredith graph, x=1/2, engine A + Concorde).
- search/rigid_scan.py on results/templates/t16.txt (41460 templates, 3 workers) -> results/rigid_t16_*.tsv. Look for col2 > 1.3333334.
- search/square_search.py k=4 -> results/square_k4.jsonl (hill climb; best 1.25 so far).
- search/bondtri.py 12 1 may have finished (output lost if so; rerun only if needed).
Next steps, in priority order:
1. Read Meredith result. If gap is interesting, try other non-Hamiltonian cubic outer graphs (snarks) and K_{k+1,k} blocks.
2. Bipartition inequalities with >=3 handles (strength open): agent was stopped before finishing; lit/bipartition.md and
   search/bipartition.py may be partial. Get the Naddef–Rinaldi definition, compute strengths for h=3,4.
3. Use the clean-1/3 certificate (lit/ideation_1.md §0.2) to filter n0=16/18 templates (theta in {1/2,1/3,2/5}).
4. Port galg to C for 6-terminal hubs (thick prism, 4-port gluing C3 from ideation_1.md).
Nothing has exceeded 4/3. No candidate has gone through the gate.

## STATUS SUMMARY (2026-11-27) — read this first
No counterexample. No candidate has exceeded 4/3; the exact gate has never been triggered by a real candidate.
What is established (all logged in dead_ends.md / map.md):
- Exhaustive exact: rigid-limit (all path stretchings) of every SEP vertex n<=11; n=12 excess-7 partial; all cubic
  half-integral rigid templates n0<=16; square points k<=5; max is EXACTLY 4/3, attained only by prism-type structures.
- Composition laws (2P+T2<=4L, 2P+T<=4L, hub law, 4-terminal law 2r+m<=4) hold on ~104k+ gadgets exactly; all
  compositions of law-abiding pieces provably stay <= 4/3; a counterexample needs a PRIMITIVE law violator.
- Sharpest empirical law: 2P+T <= 4 L_rigid + 4 L_narrow + 3.5 L_interior (gadget hunt). Violator needs interior
  fractional edges paid > 4 per unit LP.
- Model-free discovery (forward CEM over metrics, reverse CEM over LP vertices, shaped by fractional share) rediscovered
  the n=10 optimum, the prism plateau, and LADDER arms (tight at 4/3 with fractional length) — never above 4/3.
- Proved/collected: odd denominators can't reach 4/3; TSP-perfect graphs (excluded prism minor) have gap 1;
  path-TSP gap > 3/2 with cheap closure would imply a TSP counterexample (open in [1.5,1.5273]).
n0=16 template gadget law scan COMPLETE (search/gadgethunt/cscan.py, all 41,460 templates, out/cscan16_r*.tsv):
  max law2p = 4.0 exactly, max Pmax = 1.5, no violation, no errors.
Wave 1 (2026-11-27) COMPLETE:
- theta_hunt (lit/theta_hunt.md): t12/sq4/sq5/t14_u complete, t14_h (step=4) complete, t16_q4_disc (idx 0..10700),
  multicomp p=2..4 (theta=1/3,1/4) + hybrids: max 4/3 (all 4/3 hits Lemma A equality).
- skew4 (lit/skew4.md): 259,425 skew pieces (n=8..12); poracle4.c+glue4.py validated (diff<=1.65e-13); priority skew
  types tested: max 4/3 (all 4/3 hits Lemma A hidden prisms inside one side).
- interior_attack (lit/interior_and_facets.md): 3.5-interior law DISPROVED by t14 #69 (0,6) (slope 3.6) -> k-rung
  parallel ladder gives 4 - 2/k -> 4.0 (still law2p<=4). Narrow-cut chains + v12 (800 of 21,545) + hi13/14 non-cubic
  (400 each): max law2p = 4.0, Pmax = 1.5.
- facets & jkw_core (lit/interior_and_facets.md): binested/GDP/cut-metric ascent <= 26/21; 25 4-reg cores lb <= 1.00.
Wave 2 (2026-11-27) COMPLETE (lit/wave2_results.md):
- 3-hub law & directional derivatives (search/wave2_hubs/): 1,129 unique 3-hubs max H_conn=H_conn_f50=H_mix=4.0;
  39 4/3-tight instances exact dir_deriv <= 4/3 (6-prism = 1.0).
- Path-TSP jumping narrow cuts (search/wave2_path/): 34 chains + n=14,16 NHI CEM (up to 10 narrow cuts, 6 jumps):
  max law2p=4.0, law2=4.0, Pmax=1.5, P_nonrigid=1.25.
- Non-prism skew4 (search/skew4/scan_nonprism.py): 595 complementary pairs across 7 skew types, min_frac_share=0.35:
  max 14/11 = 1.272727 (f35 and f00, frac_share=0.4545).
- Uncovered NHI n=17..19 (search/wave2_n17_19/): 63 lifted v12 points (max 8/7 = 1.142857) + evo n=17,18 (max 1.0957).
Wave 3 (2026-11-27) COMPLETE (lit/wave3_results.md):
- Deep path walk (search/wave3_path_deep/): 27 spliced/2-path instances + PathSEP(14..16) walks: max P_nonrigid = 1.375 (1.25 NHI).
- Stretched & polar facets (search/wave3_facets/): 69 stretched rank-2/bipartition/crown/Petersen (max 8/7) + 180 polar (max 9/8).
- Cubic18 & squares k=6,7 (search/wave3_cubic18/): 107 prism-free n0=18 (103 certified, 4 uncert = 6/5); 32 k=6 (max 15/13); 15 k=7 (max 1.0).
- SEP(17,18) 1-skeleton walk (search/wave3_bilevel/): prism-free |supp| >= n+6 walks reached 15/13 (n=17) and 8/7 (NHI n=17,18).
CLOSED OUT (2026-11-27): No counterexample to the 4/3 Conjecture was found; repository committed and pushed per user request.
