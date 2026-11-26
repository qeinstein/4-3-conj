# 4-terminal children and the 4-terminal law (2026-11-26/27)

Code: search/fourterm/ (extract.py, patterns.c -> libpatterns.so, seed.py, seed_sub.py, law.py, adv.py,
composite.py, verify_comp.py). Data/logs: search/fourterm/out/. All numbers are float search (HiGHS + exact
Held-Karp/Concorde TSP), not certified in rational arithmetic.

## Setup
- Child = SEP-vertex restriction x|S where delta(S) is four 1/2-edges with four distinct endpoints in S (terminals).
  Composite = copies of a child at the vertices of a 4-regular, 4-edge-connected parent, joined by x=1/2 edges of
  length b. Feasibility: child + contracted outside is a SEP point, so tight-cut gluing gives a SEP point. This was
  checked numerically (exact degrees, Stoer-Wagner min cut >= 2) for every composite built; all were feasible.
- Patterns (O, A): O = odd terminals, A ⊇ O = active terminals. f(O,A)(l) = min multigraph in the child-support metric
  with odd set O and every component meeting A. Computed exactly by subset DPs (Hamiltonian paths between paired odd
  terminals, plus closed tours rooted at terminals in A\O), for all 40 patterns (patterns.c).
- Seed LP (HEURISTIC accounting, seed.py): max z s.t. z <= pair_ab + b (6 pairs), z <= f(O,A) + charge*b
  (charge 2b for a single-terminal detour as in map.md, otherwise |O|/2 + |A\O| times b), x.l + b = 1.
  The heuristic is neither an upper nor a lower bound on composite gaps, so the composites below are the real test.

## Extraction (bonndata n = 7..11)
4402 child occurrences, 380 distinct children after WL-hash dedup (approximate): |S| = 4:1, 5:3, 6:15, 7:79, 8:282.
(n = 6 has none. n = 12 not scanned: it would give |S| = 9 children, 68k vertices, about 1 h of extraction.)

## Seed results (all 380 children, LP converged lb = ub)
- Max seed ratio = 1.125 (= 9/8; child #107, |S| = 8, from n=11 idx 118). Per |S| = 4..8, the maxima are
  1, 1, 12/11, 10/9, 9/8. 244/380 children have exactly 1.
- Direct law test (law.py): max_l (2r + m)/L over all 380 children is 3.25 (child #115). By size: 2.667, 3, 3, 3.143,
  3.25. **The 4-terminal law 2r + m <= 4 holds everywhere, with a wide margin.** At the optimum r <= 1.2 and m <= 1.0.
- Mechanism: the double pass (two disjoint terminal-to-terminal paths covering S) always costs <= L, and some pair pass
  costs <= 1.2 L. Reaching 2r + m > 4 needs every one of the 6 pair Hamiltonian paths to cost >= ~1.5 L while all
  double passes and detours cost >= L. That asks for more than a path-TSP gap of 3/2 (map.md reduction) on all six pairs
  at once.
- Subdividing the x=1 edges (stretching toward the rigid limit, seed_sub.py) raises seeds slowly. s=1: max 1.1667
  (#267). s=2: #58 1.1765, #115 1.1579, #8 1.1429. Like every other family, the trend approaches 4/3 from below at best.
- Adversarial envelope (adv.py, partial, 34 children): if the parent could force one fixed terminal pair at every
  child, ratios reach 1.5. These are children with an internal x=1 cut separating {a,b} from {c,d}, where pair ab costs
  2L, i.e. the rigid-arm/hub regime. The exact composites (child #13 below) show that parents do not realize this
  forcing. Do not read 1.5 as a real value.

## Exact composites (engine A, exact TSP; lb = ub unless noted)
Composites are deduplicated by exact VF2 isomorphism over the 24 terminal bijections or sigma. For tri2/k5, lengths are
restricted to Z_k-orbit-invariant ones. This is exact: OPT(l) is concave, so averaging an optimal l over the cyclic
automorphism group stays optimal. The restriction was checked against the unrestricted engine on child #0 K5
(1.1, 1.0909, 1.0, identical).
- pair2 (two copies glued along 4 terminals, n = 16, partial: 4 children): #107 max 7/6, #267 1.1364, #209 1.125,
  #115 1.125. These sit in the CHP-verified range n <= 16, so they serve only as a sanity check. At the seed lengths, the
  composite TSP equals the heuristic value exactly (e.g. #107: 1.125).
- tri2 (doubled triangle parent): #58 (n=21) max 7/6; #107 (n=24) max 13/11 = 1.1818 (all 6 classes).
- K5 parent: #0 (n=20) 1.1; #13 (n=25, an adversarial-1.5 child) 1.1333; #8 (n=30) 10/9; #58 (n=35, 1 class) 1.125;
  #107 (n=40, all 4 classes) 8/7; #267 (n=40, 1 class) 1.1304; #209 (n=40, 2 of 3 classes) 10/9.
- **No composite exceeds 4/3. Max exact composite gap = 13/11 ≈ 1.182.** No candidate file was written.

## Verdict
For every 4-terminal child from SEP vertices with n <= 11, the 4-terminal lifting is dead. The seed condition
2r + m > 4 fails by a factor of about 3.25/4. Exact composites (up to n = 40) stay at or below about 1.18. Composite
gaps exceed the per-child heuristic only slightly (by parent-level effects: asymmetric b's, 2- and 3-copy shortcuts).
Remaining loophole: larger children (|S| >= 9, from n >= 12 or nested constructions) with all six pair passes near 1.5 L.
This is at least as hard as beating path-TSP 3/2 for every terminal pair simultaneously.
