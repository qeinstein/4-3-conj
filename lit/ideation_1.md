# Ideation 1: candidate constructions for gap > 4/3, and what this round killed

2026-11-26. Context read: map.md, dead_ends.md, lit/structural_results.md, lit/origins_and_lower_bounds.md, engine/{rigid,chain,core}.py.
Also folded in the coordinator's update: theta-refine at n0=12 caps at 4/3; n0=14 half-integral scan is clean so far; port-clusters and theta->0 are dead.

All numbers below are float search results from engine/rigid.py (row generation). They are not gate-verified. Scratch scripts are in
`/tmp/claude-1000/-home-fluxx-Workspace-4-3-conj/c92d4544-16cb-405e-89c4-9afe3473335d/scratchpad/` (clean.py, theta.py, glue*.py, ring.py,
skew.py, meredith.py, hubs.py, comp.py, sq*.py, ladder.py, chunk.py). That directory may be wiped, so the essential code is repeated inline here.

**Bottom line (honest).** No construction tried this round beats 4/3. Section 0 lists new proven caps and one new cheap certificate. The
certificate turns most of the cubic rigid-template model into a polynomial check. Its main empirical lesson is this: **templates with a
connectivity defect have never been 4/3-tight** (largest gap seen among them is 9/7). The defect we said a counterexample needs and the
parity tightness that produces 4/3 have so far always sat in different templates. Sections 1-2 give the constructions that remain plausible
and the ranked experiments.

---------------------------------------------------------------------------------------------------

## 0. New facts from this round (proofs, certificates, quick experiments)

### 0.1 Lemma A (proved): if every fractional edge has length 0, the gap is <= 4/3
Setting: any x in SEP and lengths l with l_e = 0 whenever x_e < 1. The 1-edges may be arbitrary long arms.
- Let the *clusters* be the components of the support restricted to the fractional edges, and let H be the multigraph with clusters as
  vertices and 1-edges (arms) as edges.
- Inside a cluster, doubling zero-length edges is free. So a tour costs l(arms) + (minimum T-join in (H, l)), where T is the set of
  clusters of odd H-degree. Every cut of H is a cut of x made only of 1-edges, so it has >= 2 edges, and every T-odd cut has >= 3 edges.
- Hence y = (1/3)·1 lies in the T-join dominant, the minimum T-join is <= l(arms)/3, and the gap is <= 4/3.
- **Consequence.** In every counterexample the fractional edges carry real length, in the same optimal l as the arms. This explains why
  the prism, the truncated templates and the port-clusters all stop at exactly 4/3: they are the equality case of this lemma.

### 0.2 Clean-1/3 certificate (proved valid; a new cheap filter)
Setting: a cubic template (G, M), with M the rigid arms (x = 1) and fractional x_f on F = G - M. Suppose some distribution over perfect
matchings N of G satisfies:
- P(e in N) <= 1/3 for every arm e;
- P(f in N) >= 1 - (4/3)x_f for every F-edge f;
- Q ∪ M is connected for every N in the support, where Q = E - N.

Then **gap <= 4/3 for every length vector and every subdivision of the arms.**

Proof. For each N, build the tour as follows:
- arms not in N are used once; arms in N are doubled;
- F-edges are used once if f is in Q and not at all if f is in N.

Every degree is then 2 or 4, so all degrees are even, and Q ∪ M is connected by assumption. The expected cost is at most
(4/3) l(M) + Σ_f (4/3) x_f l_f.

Checking for a certificate is one LP over all perfect matchings: maximise the clean mass. Templates with n0 <= 24 have only tens to
hundreds of PMs. The core code (scratchpad clean.py and theta.py):
```python
# P = all perfect matchings (lists of edge ids); clean[j] = (Q u M connected for P[j])
A[e, j] = 1 if e in P[j]
#   arms:   sum_j A[e,j] lam_j <= 1/3
#   F-edge: sum_j A[f,j] lam_j >= 1 - 4/3 x_f
#   sum lam = 1, lam >= 0
max sum_j clean[j] lam_j            # == 1  =>  certified <= 4/3
```

Results:

| template set | uncertified | rigid gap of the uncertified ones |
|---|---|---|
| θ = 1/2, n0 = 6 | 0/3 | n/a |
| θ = 1/2, n0 = 8 | 1/10 | 6/5–5/4 |
| θ = 1/2, n0 = 10 | 3/47 | 6/5–5/4 |
| θ = 1/2, n0 = 12 | 23/330 | <= 14/11 |
| θ = 1/2, n0 = 14 (first 450) | 35/450 (20 of them already rigid-scanned) | all <= 9/7 |
| θ = 1/3 alternating, n0 = 12 | 14/483 SEP-feasible θ-assignments | 4 rigid-solved: 1.105, 1.125, 1.105, 1.143 |
| θ = 1/4 alternating, n0 = 12 | 0/454 | n/a |
| θ = 2/5 alternating, n0 = 12 | 12/483 | not computed |

**Every template that reached 4/3 was certified.**

This is the empirical form of "defect and tightness do not coexist". Practical use: scanning n0 = 16 and 18 becomes cheap. Run the
certificate first (milliseconds per template) and send only the roughly 10% uncertified templates to the rigid MILP.

### 0.3 Hub substitution across a 3-arm cut is a reduction, not a mechanism (discarded)
Construction: two 3-terminal hubs joined by 3 rigid arms (a generalised Benoit–Boyd prism).
- Sources: 37 non-isomorphic hubs, taken from every SEP vertex with n <= 10 that has a cut of three 1-edges.
- Hub + zero-length triangle: all 37 give exactly 4/3.
- Hub + itself (first 6 hubs, all 6 terminal bijections): all exactly 4/3.

Why it is a reduction. A zero-length 1/2-triangle accepts every arm-parity pattern at cost 0, so the gap of a hub pair is at most the larger
of the two "hub + triangle" gaps. If those were ever above 4/3, the hub + triangle point would itself already be a counterexample.

Gluing across 3-cuts has a further problem: the pattern distribution is fixed by the edge marginals. So 3-cut compositions add nothing,
just as the 2-cut chains, prisms and series units did not.

### 0.4 Mixed half-integral templates (degree-4 vertices with four 1/2-edges) reduce to cubic templates (sketch)
- Detach a degree-4 vertex w into w1 and w2, joined by a zero-length arm, with each getting 2 of w's half-edges.
- Some pairing keeps the doubled graph 4-edge-connected (Lovász splitting at an even-degree vertex). The proof sketch is not fully checked.
- A tour of the split template contracts to a tour of the original point at no extra cost.
- So half-integral points are cubic templates with some zero-length arms. The JKW "degree-cut core" (4-regular, all x = 1/2) is the cubic
  template with *all* arms of length 0 on 2N vertices.
- **Half-integrality alone is therefore not "outside the cubic model"; only size is.**

### 0.5 All-1/2 on a Hamilton-decomposable 4-regular graph has gap exactly 1
Take each of the two Hamilton cycles with probability 1/2. So a degree-cut core needs the all-1/2 vector to lie *outside* the Hamilton-cycle
polytope, i.e. it must be strongly non-Hamiltonian, as in Meredith-type graphs (C5).

### 0.6 Quick structured experiments (rigid limit, all lengths optimised)

| instance | n0 | clean certificate | rigid gap |
|---|---|---|---|
| square donut, k = 3 | 12 | – | 6/5 |
| square donut, k = 4 | 16 | – | 5/4 |
| square donut, k = 5 | 20 | – | 14/11 |
| square templates on K4 + doubled PM (11 port orders) | 16 | – | 1.000 (all 11) |
| ladder pieces on the octahedron L(K4), triangle transitions | 24 | yes | in [1.095, 1.172] (unconverged) |
| ring of 3 prisms (two triangle edges opened per prism, 4-cut gluing) | 18 | mass 1/3 | 10/9 |
| ring of 4 prisms, one twist | 24 | mass 0.4 | 1.0758 |
| random 4-cut gluings (t6/t8 piece ⊕ t10 piece) | 16/18 | 3749 feasible, 498 uncertified | 6 solved: 8/7, 8/7, 4/3, 6/5, 6/5, 6/5 |
| skew-port composite v9_13@5 ⊕ v10_0@7, (1/3,1/3,2/3,2/3) port, 4 bijections | 17 (27 edges) | – | 6/5 (all 4) |

Notes on the table:
- **Donut.** The three values fit (4k-6)/(3k-4) → 4/3 from below. This matches Boyd–Sebő's Θ(1/k) deficit; there is no overshoot.
- **Random 4-cut gluings.** The single 4/3 case, "g18", reaches 4/3 only through a prism sub-structure (arms (0,5), (2,7), (3,6) at 1/3
  each), and that sub-structure is disjoint from its connectivity defect. Edge list:
  ```
  n0 = 18
  E  = [(0,3),(0,5),(0,7),(1,4),(1,5),(2,4),(2,6),(2,7),(3,6),(3,7),(8,15),(8,16),(9,13),(9,14),(9,15),(10,13),(10,14),
        (10,15),(11,14),(11,16),(11,17),(12,16),(12,17),(1,12),(6,13),(4,17),(5,8)]
  M  = [1,3,7,8,10,12,16,19,22]
  ```
  Clean mass 1/3; rigid gap 4/3.

Mechanism note on opening the prism. Opening triangle edges into ports destroys the odd 3-cut that produces 4/3, because the ports absorb
the parity. This is why "rings of tight pieces" fall below 4/3.

---------------------------------------------------------------------------------------------------

## 1. Constructions

Format for each: support / x / rigid set / intended length pattern / heuristic / why the known proofs miss it / smallest instance / verdict.

### C1. Coexistence graft: a parity-tight core whose only repairs run through a connectivity defect
- **Support.** A cubic template that contains a Benoit–Boyd prism core: triangles T1 = {u0,u1,u2} and T2 = {w0,w1,w2}, arms u_i–w_i. The
  F-edges of the triangles are also boundary edges of a tight F-only 4-cut region R, i.e. R's ports attach to triangle vertices, not to
  opened triangle edges.
- **x.** 1 on the arms, 1/2 on F (θ = 1/3 variant in C2).
- **Lengths.** Prism arms 1 and triangle edges t > 0. In the prism every edge is tight at the unique optimal distribution (three PMs at 1/3
  each). Ports of R have length ε.
- **Heuristic.** With t > 0 the prism is still exactly 4/3 in the rigid limit: tour 4 + 4t, LP 3 + 3t, with the "double u0u1" repair. It
  has **zero slack on every edge**. If R's defect can only be repaired with extra use of triangle edges, which are already at 2/3, then
  l = l_prism + ε·l_R gives a gap above 4/3.
  - Exact criterion: let OPT(l1) be the set of tours optimal for the prism lengths l1. The construction succeeds iff
    min over distributions D on OPT(l1) with marginals <= (4/3)x is infeasible. By LP duality this equals
    max_{l2} min_{T in OPT(l1)} l2(T)/(x·l2) > 4/3, which is the directional derivative of the gap at l1.
- **Why proofs miss it.** The 1/3-PM argument needs Q ∪ M connected and fails here by design. The template is beyond VVBM (k = n0/2 >= 8)
  and beyond CHP when n0 >= 16 with long arms. It is not a square or triangle point. A degree cut is present because R hangs off three
  different triangle vertices.
- **Evidence so far: negative.**
  - g18 has both ingredients, but they do not touch.
  - All 4/3-tight templates up to n0 = 14 (first 450) are certified.
- **Smallest instance.** Prism core (vertices 0-5) plus a 4-port region R chosen from the uncertified n0 = 8 or 10 templates (t8 #4,
  t10 #5/#7/#26), with R's 4 port edges attached to u1, u2, w1, w2. This is not done by deleting u1u2/w1w2, which would open the parity.
  Since the vertices then become degree 4, it is realised by first splitting each attachment vertex with a zero-length arm (§0.4). n0 ≈ 6 + 4 + 10 = 20.
- **Verdict.** Plausible in principle, with the weakest empirical prior of the cubic options. Worth one targeted run, filtered with the clean
  certificate.

### C2. θ-cyclic cubic templates with θ ∈ {1/3, 2/5} at n0 = 14–18 (non-uniform x, cubic)
- **Support.** Cubic G with M = arms. F = G − M is a union of even cycles alternating θ and 1−θ (a Carr–Vempala point when F is a
  Hamiltonian cycle).
- **Lengths.** Free; the rigid engine optimises them.
- **Heuristic.** The plain 1/3-PM argument **fails outright for θ < 1/2**: a θ-edge would be used with probability 2/3 > (4/3)θ. The
  generalised certificate needs P(f in N) >= 1 − 4θ/3 on θ-edges, a strong constraint (5/9 at θ = 1/3).
  - At n0 = 12: θ = 1/4 is always certified (curious and worth understanding), while θ = 1/3 and θ = 2/5 leave 14 and 12 uncertified.
- **Why proofs miss it.** Not half-integral, so JKW, Boyd–Sebő, Boyd–Carr and Gupta et al. do not apply. The 2/3-uniform results do not
  apply because 1-edges are present. VVBM does not apply for n0 >= 14. theta-refine only covered n0 = 12.
- **Smallest uncertified seed** (θ = 1/3, n0 = 12, rigid gap 1.105):
  ```
  n0 = 12
  E  = [(0,5),(0,7),(0,8),(1,6),(1,8),(1,9),(2,6),(2,10),(2,11),(3,7),(3,9),(3,10),(4,8),(4,10),(4,11),(5,9),(5,11),(6,7)]
  M  = [1,5,6,11,12,16]
  x  = [1/3,1,2/3,2/3,1/3,1,1,1/3,2/3,2/3,1/3,1,1,2/3,1/3,2/3,1,1/3]      # t12 line 151, F-cycle signs (0,0)
  ```
- **Verdict.** Low prior, given that every uncertified case has had a low gap. But this is the cheapest way to cover the n0 = 16–18
  θ-regime, which nothing in the literature or our scans covers yet.

### C3. Skew-port 4-cut gluing: pieces with a port vertex of non-half values (not cubic, not 2-terminal)
- **Support.** Two SEP vertices A and B, each with a degree-4 "port vertex" z of matching value multiset. Delete z_A and z_B and join their
  neighbours by a value-preserving bijection π.
- **Port types found among bonndata vertices with n <= 10:**
  - (1/2,1/2,1/2,1/2): 413 occurrences
  - **(1,1/3,1/3,1/3): 405**
  - (1/3,1/3,2/3,2/3): 200
  - (1,1/2,1/4,1/4): 114
  - (1/2,1/2,1/4,3/4): 27
  - (1/4,1/4,3/4,3/4): 6
  - 5-port (1/3,1/3,1/3,1/3,2/3): 26
- **Rigid set.** All 1-edges, i.e. bb-moves to infinite length. Composite size is n = n_A + n_B − 2.
- **Heuristic.**
  - A tight cut of 4 or more edges is the first place where the distribution of tour patterns across the cut is **not determined by the
    edge marginals**. The patterns are 6 pairs plus 4-crossings labelled by partition, with partitions {1234}, {12|34}, {13|24} and
    {14|23}. With 2- and 3-cuts the marginals fix it, which is why every 2- and 3-terminal composition we tried capped.
  - Each side has a convex set D of pattern distributions achievable at cost <= (4/3)x. Pattern sets are length-free, and two sides can be
    glued iff D_A and D_B contain compatible distributions.
  - **If D_A ∩ D_B = ∅ under every π, the composite has gap > 4/3.** JKW needed an "invariant region" for exactly this problem, and only
    for half-integral cycle cuts.
  - Skew ports make the port usage budget asymmetric: (4/9, 4/9, 8/9, 8/9) on the (1/3, 1/3, 2/3, 2/3) edges.
    - Summing gives 4·P4 + 2·(1 − P4) <= 8/3, so P(4-crossing) <= 1/3.
    - The two 1/3-edges together allow at most 8/9 total usage, so at least 1/9 of the mass must be the pair pattern on the two 2/3-edges.
    - If a side makes that pair pattern expensive, the squeeze is sharper than with (1/2)^4 ports.
- **Why proofs miss it.** The composite is non-half-integral and non-cubic (it has degree-4 vertices with (1/3,1/3,2/3,2/3)), so the
  1/3-PM and Carr–Vempala-class arguments are not directly available. It is outside VVBM: k = k_A + k_B − 2, e.g. 27 − 17 = 10 for the
  instance below.
- **Smallest instance** (built and solved; rigid gap 6/5 for all 4 value-preserving bijections; v9_13 port 5 ⊕ v10_0 port 7, π = id):
  ```
  n = 17
  E = [(0,1),(0,2),(0,4),(1,7),(2,6),(3,4),(3,5),(3,6),(4,7),(5,6),(5,7),(8,9),(8,10),(8,13),(9,12),(9,14),(10,11),
       (11,16),(12,15),(13,15),(13,16),(14,15),(14,16),(1,11),(2,12),(6,15),(7,16)]
  x = [1,1/3,2/3,1/3,1,1,2/3,1/3,1/3,1/3,1,1/3,1,2/3,1,2/3,1,1/3,1/3,1/3,1,1,1/3,2/3,2/3,1/3,1/3]
  rigid = [0,4,5,10,12,14,16,20,21]
  ```
  Usage: `rigid.Template(17, E, x, rigid).gap()`. Without arms, use `core.gap_of_point(17, E, x)`; n = 17 is fine for Held–Karp.
- **What to build** ("4-port pattern engine", the analogue of chain.py):
  - For a piece (P, z), price patterns with a TSP on P in which z's degree and incidences are forced. 4-crossings come with a component
    partition, computed with the subset DP as in chain.subset_tours.
  - Compute the gap of A ⊕_π B by row generation over pairs of compatible patterns. This never needs a TSP larger than max(n_A, n_B), so
    pieces up to n = 14 can be composed into n = 26.
  - Scan all pairs from bonndata vertices n <= 10 (and half-integral up to 12) with the same port type.
  - Also handle **(1,1/3,1/3,1/3)**, the most common type. That cut has one arm and three 1/3-edges; after the glue the arm is one 1-path.
- **Verdict. Best non-cubic candidate.** It is the only mechanism class here whose obstruction (pattern distributions not determined by
  marginals) is not removed by an argument we know. One random instance gave 6/5, so the prior is modest.

### C4. Degree-cut core with 4-port substitution (generalised Meredith), half-integral or skew
- **Support.** An outer 4-regular core K with all nontrivial cuts >= 6 edges, so there are no tight sets: for example K5, the octahedron
  L(K4), L(K_{3,3}) (9 vertices) or L(Petersen) (15 vertices). Every core vertex is replaced by a 4-port piece P, with a transition (pairing
  of the 4 core edges) built into P.
- **Length pattern.**
  - The piece is cheap only in the "strand" 4-crossing {12|34}, where each strand follows the transition.
  - The other partitions, and the pair patterns, cost about δ extra.
  - Core edges are short.
- **Heuristic.**
  - Strands form closed trails of K. With K = L(cubic G) and triangle transitions there are r = 2N/3 trails, so the tour needs about 2N/3
    "merging" pieces at δ each.
  - Gap ≈ (A + (2/3)δ)/L_P per piece, where A is the strand-pattern cost. If a piece has A ≈ (4/3)L_P with δ > 0, the gap exceeds 4/3.
  - The obstacle: the piece with a universal filler must itself be <= 4/3. The piece's strand pattern must therefore already be 4/3-tight,
    and §0.6 showed that ports tend to absorb parity, giving A ≈ L_P.
- **Tested.** Ladder pieces on the octahedron are clean-certified and the gap is <= 1.172.
- **Why proofs miss it.** These are degree cuts (JKW open case) and not square points. They are not cubic if the pieces are non-cubic.
  CHP does not reach n >= 24.
- **Smallest untested instance.** K = octahedron with pieces = BB prism where vertices u1 and w1 are split to carry the ports, so the
  triangles stay closed: n0 = 6·8 = 48. Run the clean filter first. n0 = 48 makes row generation slow, so use chunk.py-style resumable runs.
- **Verdict.** Medium-low. The mechanism needs a "4/3-tight 4-port piece whose tightness survives the ports", and we have not exhibited one.
  **Sub-experiment that decides C4 cheaply:** compute, for each 4-port piece from t8/t10, min over patterns of (pattern cost)/(4/3·LP) with
  a universal filler. Any piece whose best pattern is exactly 4/3-tight *and* is a strand pattern makes C4 worth running.

### C5. Meredith graph with x = 1/2 everywhere (half-integral, 4-regular, 4-connected, non-Hamiltonian)
- **Support.** Petersen graph with its spoke perfect matching doubled (4-regular outer multigraph). Each outer vertex becomes a K_{4,3}
  block; the 4-side vertices take the 4 outer edges. n = 70, |E| = 140, x = 1/2.
- **Checked.** Degrees 2, min cut 2, vertex connectivity 4 (scratchpad meredith.py). The blocks are tight 4-cuts whose contracted children
  are not cycles, so this is a **degree-cut** instance (outside JKW).
- **Heuristic.** By §0.5 the gap is > 1 only if 1/2 ∉ conv(Hamilton cycles), and Meredith is non-Hamiltonian. A K_{4,3} block can be
  traversed only as a single a…a pass. Two passes need 5 a-vertices, which is impossible. So any tour using a block twice pays a
  degree-4 vertex or a doubled edge inside it, and Petersen's non-Hamiltonicity forces such events in every tour. Lengths should go on the
  block-internal edges.
- **Why proofs miss it.** Not cubic, not a square or triangle point, a degree cut, so Mömke–Svensson's half-integral bound is for unit
  lengths only. Only KKO and Gupta et al. (about 1.498) apply.
- **Instance generator:**
  ```python
  def meredith(outer_edges, nv):            # each outer vertex -> K_{4,3}; a = 7v..7v+3, b = 7v+4..7v+6
      E = [(7*v+i, 7*v+4+j) for v in range(nv) for i in range(4) for j in range(3)]
      slot = [0]*nv
      for (u, v) in outer_edges:
          E.append((7*u+slot[u], 7*v+slot[v])); slot[u] += 1; slot[v] += 1
      return 7*nv, E, [0.5]*len(E)
  pet = [(i,(i+1)%5) for i in range(5)] + [(5+i,5+(i+2)%5) for i in range(5)] + [(i,i+5) for i in range(5)]*2
  n, E, x = meredith(pet, 10)               # n = 70
  ```
  - Control instance: K5 outer (n = 35), which *is* Hamiltonian.
  - Compute with the 4-port pattern engine of C3: the block is a 4-port piece on 8 vertices, so only the outer Petersen structure needs a
    global search. Alternatively, swap core.tsp for engine/concorde.py inside gap_of_point.
- **Verdict.** Medium-low prior; unit-length intuition says it is near-Hamiltonian, about 1 + O(1/n). It is still the canonical
  JKW-uncovered half-integral object and cheap once the C3 engine exists.

### C6. Cubic templates n0 = 16/18 with θ = 1/2, restricted to "uncertified ∧ contains a tight odd 3-arm cut"
- This is the scan counterpart of C1. Generate with `search/templates.py 16` (and 18), filter with the clean certificate (§0.2), keep
  templates that are uncertified *and* contain an odd F-free cut of three arms (a prism core), then run the rigid MILP on those.
- Covers C1 exhaustively at these sizes.
- **Verdict.** Cheap and mechanical. Listed because it is the only remaining exhaustive region of the cubic model (n0 = 14 is nearly done).

### Discarded this round (with reason)
- **D1. Hub substitution across 3-arm cuts.** Reduces to a single hub plus a zero-length triangle (§0.3), and all 37 hubs give exactly 4/3.
- **D2. Zero-length-F "cluster" structures of any shape.** Lemma A (§0.1).
- **D3. Mixed half-integral templates.** Reduce to cubic templates with zero arms (§0.4); not a new class.
- **D4. Square templates on 4-regular multigraphs H.** The donut gives (4k−6)/(3k−4) < 4/3, and K4 + PM gives 1. Square points also have
  F-only tight 4-cuts only where H has doubled edges, i.e. they are donut-like cycle cuts, which JKW covers.
- **D5. Rings of opened prisms.** Opening triangle edges releases the parity: 10/9 and 1.076.
- **D6. Uniform 2/k points on Hamilton-decomposable graphs.** Gap 1 (§0.5).

---------------------------------------------------------------------------------------------------

## 2. Ranked experiments

1. **C3 (+ C5): 4-port pattern engine and skew-port gluing scan.**
   - Build the engine described in C3.
   - Scan pairs of bonndata pieces (n <= 10) with port types (1,1/3,1/3,1/3), (1/3,1/3,2/3,2/3), (1/4,1/4,3/4,3/4) and (1/2)^4, with all
     1-edges rigid.
   - Start with the n = 17 composite given in C3 (gap 6/5) to validate against `rigid.Template`.
   - Then run Meredith (C5) through the same engine.
   - Reason for rank 1: the only class where gluing is not forced by marginals, and it is neither cubic-uniform-1/2 nor 2-terminal.
2. **C2/C6: clean-certificate-filtered cubic template scans at n0 = 16, 18 for θ ∈ {1/2, 1/3, 2/5}.**
   - Each template costs milliseconds to filter; the rigid MILP runs only on the ~5–15% uncertified.
   - Prioritise uncertified templates with a prism core (the C1 coexistence condition).
   - Seed and test case: the θ = 1/3 template in C2.
3. **C1 directional test on 4/3-tight templates.**
   - For each tight template from rigid_t12/t14 (gap = 4/3), take l1 = its optimal lengths.
   - Solve the LP over tours that are optimal for l1 with the MILP plus the constraint l1(T) <= OPT + 1e-9, asking for marginals
     <= ρ·x and minimising ρ.
   - ρ > 4/3 would mean a perturbation beats 4/3. For templates already scanned to convergence this must return ρ <= 4/3 (sanity check).
   - The real use is at n0 >= 16, where full row generation is slow but l1 can be planted, e.g. a prism core with its known lengths.

Pruning rule from this round: before any expensive rigid run on a cubic template, run the clean certificate. Certified means proved <= 4/3
for all lengths and subdivisions.
