# Structural special cases: where the SEP gap is proven ≤ 4/3 (or < 3/2)

Cluster notes for the 4/3-counterexample search. Last updated 2026-11-26.

Conventions:
- S^n / P_SEP^n is the subtour polytope. T^n is the dominant of the convex hull of "tours". In the metric completion a tour is a connected spanning Eulerian multigraph; it shortcuts to a Hamiltonian cycle of no greater cost.
- G_x is the support graph of x. A **1-edge** has x_e = 1. A **1-path** is a maximal path of 1-edges.
- **Gap(x)** = sup TSP(c)/SEP(c) over metric c for which x is SEP-optimal. **Gap+(x)** is the same without the optimality requirement (Villa et al. notation).
- "VERIFIED" means I read the statement in the paper itself: the arXiv abstract, HTML or PDF text. "SECONDARY" means it comes from another paper's accurate citation of the result. **UNVERIFIED** means memory or a summary only.

---

## 0. Global reductions: what a counterexample may be assumed WLOG to look like

### 0.1 Goemans / Carr–Vempala equivalence (VERIFIED, quoted in Boyd–Sebő arXiv:1705.02385, Thm 1, and in Haddadan–Newman–Ravi arXiv:1707.05387, Conj. 1)
> Theorem 1 (Goemans [Goe95]; also [CV04]): the following are equivalent: (i) "For any metric cost function c, OPT(c) ≤ ρ LP(c)." (ii) "For any x ∈ S^n, ρx ∈ T^n." (iii) the same for all vertices of S^n.

HNR state it in the support graph: 4/3 conjecture ⇔ "if x is in Subtour(G), then the vector 4/3 x dominates a convex combination of tours in G_x". Here a tour is a connected multigraph of G_x on all vertices with all degrees even, and doubled edges are allowed.

- **Consequence for search.** A counterexample is equivalent to a pair (x ∈ SEP, c ≥ 0) with (4/3) c·x < min over tours T of c(T), where tours live in G_x. Replacing c by its metric closure keeps tour costs and can only decrease c·x.
- So x need **not** be an SEP-optimal point. It suffices that Gap+(x) > 4/3. Also max_x Gap+(x) = max_x Gap(x): for the violating c, the optimal vertex x' satisfies c·x' ≤ c·x. This last step is my own derivation and is standard.
- WLOG x is a vertex of SEP, by (iii).

### 0.2 Carr–Vempala uniform-cover reduction (VERIFIED as stated in HNR 1707.05387, Prop. 1, attributed to Carr & Vempala, Math. Prog. 100 (2004))
> 4/3 conjecture ⇔ "For any positive integer k and an arbitrary k-edge-connected k-regular graph G, the everywhere 8/(3k) vector" dominates a convex combination of tours in G.

- Proof idea: let k be the common denominator of x. Replace each edge by k·x_e parallel copies. This gives a 2k-regular, 2k-edge-connected **multigraph**, and x becomes the everywhere-1/k (= 2/(2k)) vector.
- **WLOG** the counterexample is a **2/k-uniform point**: the everywhere-2/k vector on a k-regular k-edge-connected multigraph. Haddadan–Newman (arXiv:1907.02120) restate it: "2/k-uniform points form a fundamental class for TSP" (x_e is a multiple of 2/k or 0).
- k = 3 case (Sebő's observation, VERIFIED in HNR): the conjecture implies that the everywhere-**8/9** vector on every 3EC cubic graph is in T. Only the "⇒" direction holds for fixed k = 3.

### 0.3 Fundamental classes (Carr–Ravi 1998 concept; VERIFIED definitions in Boyd–Sebő 1705.02385 and Haddadan–Newman 1907.02120)
Definition (HN): a set 𝒳 ⊆ SEP is a fundamental class if proving αx ∈ TSP(K_n) for all x ∈ 𝒳 implies that the integrality gap is ≤ α.

The following classes are fundamental. A counterexample can WLOG be taken in **any one** of them, though not in all simultaneously.

1. **θ-cyclic points** [CV04] (VERIFIED in HN, Def. 1). The conditions are: x ∈ SEP ∩ {0, θ, 1−θ, 1}^E for some 0 < θ ≤ 1/2; G_x is subcubic; every vertex has an incident 1-edge.
   - Contracting 1-paths gives a cubic G_x. Its 1-edges form a perfect matching and its fractional edges form a 2-factor whose edges alternate θ, 1−θ.
   - θ = 1/2 gives the half-integral case. **θ varies, so this does NOT make half-integrality WLOG.** That claim is the open SWvZ conjecture.
   - The exact gadget construction is UNVERIFIED: I did not read CV04 itself.
2. **Carr–Vempala points** (VERIFIED definition in Boyd–Sebő). The support is cubic, each node has exactly one 1-edge, and the fractional edges form a **Hamiltonian cycle**.
3. **Boyd–Carr points** (VERIFIED definition in Boyd–Sebő; fundamental per [BC11]). The support is cubic, each node has exactly one 1-edge, and the fractional edges form **disjoint 4-cycles**. Values are not restricted to 1/2.
4. **3-edge-connected instances** of classes 2 and 3 are also fundamental (VERIFIED in Boyd–Sebő). For Boyd–Carr points "this can be checked from the construction itself [4]". For Carr–Vempala points it is "obvious, since the Hamiltonian cycle of edges {e: x(e)<1} has at least two edges in every cut".

**Search implication.** It is legitimate to search only over cubic supports with a perfect matching of 1-edges plus a fractional 2-factor: a Hamiltonian cycle, or disjoint squares. The support can also be required to be 3EC. A Gap+ > 4/3 there settles the question.

### 0.4 Vertices, 1-paths and the bb-move (VERIFIED, Villa et al. arXiv:2507.07003 v2)
- Thm 2.1 (Boyd–Pulleyblank / Benoit–Boyd): "Let x∈P_SEP^n be a vertex. Then |E_x| ≤ 2n−3."
- Lemma 1: "Let x be a fractional vertex of P_SEP^n. Then |E_x| ≥ n+3."
- Thm 2.2 (Benoit–Boyd): a fractional vertex "has at least three distinct 1-paths."
- **bb-move** (Benoit–Boyd): subdivide a 1-edge ab with a new node w, setting x_aw = x_wb = 1. This adds one node and one edge, so k = |E_x| − n is preserved.
  - Thm 2.3: "bb(x,ab) is a vertex of P_SEP^{n+1} if and only if x is a vertex of P_SEP^n."
  - Lemma 3: "the bb-move is Gap+-increasing." Lengthening 1-paths never decreases Gap+.
- **Ancestor**: a vertex with no degree-2 node. Every vertex in ℱ_k = {fractional vertices with |E_x| = n+k} is an ancestor with its 1-edges replaced by 1-paths.
  - Lemma 2: an ancestor of order k has k+3 ≤ n ≤ 2k.
  - So for each k there are finitely many ancestors, and the infinite family is controlled by 1-path lengths.
- Haddadan–Newman: "we can contract a path of 1-edges to a single 1-edge; the tour of the new cubic graph yields a tour for the original subcubic graph". This applies to the convex-combination direction.

### 0.5 Benoit–Boyd worst-case cost LP for fixed x (VERIFIED via Villa et al. and Cook–Hougardy–Petrich descriptions; the original MOR 33(4) 2008 paper was not read directly)
- Gap+(x) = 1/OPT+(x), where OPT+(x) = min Σ x_ij c_ij subject to the triangle inequalities, Σ_{ij∈t} c_ij ≥ 1 for every tour t, and c ≥ 0.
- Tour rows are added by row generation. Villa's version adds c optimal for x via dual/complementary-slackness constraints.
- Villa's dual "DOPT^II" packs walks on G_x: maximise Σ μ_w subject to Σ_w w_ij μ_w ≤ x_ij for ij ∈ E_x.
- The worst-case c is an extreme point of this polyhedron. Its support/structure theorems from Benoit–Boyd are UNVERIFIED: I could not access the text.

---

## 1. Villa, Vercesi, Barta, Mastrolilli, arXiv:2507.07003 (2025): gap ≤ 4/3 if |supp(x)| ≤ n+6

- **Title (VERIFIED):** "The Integrality Gap of the Traveling Salesman Problem is 4/3 if the LP Solution Has at Most n+6 Non-zero Components".
- **Statement (VERIFIED):**
  - Abstract: "if the optimal SEP solution has at most n+6 non-zero components, then the conjecture is true."
  - Formal statement, Thm 6.1: "Gap(x) ≤ 4/3 for all the vertices x ∈ ℱ_k with k=3,4,5,6."
  - ℱ_k := {x fractional vertex | x ∈ P_SEP^n for some n, |E_x| = n+k}. ℱ_1 = ℱ_2 = ∅.
  - It is a statement about **SEP vertices**, for all n, since the bb-move handles 1-path subdivisions.
- **Technique:**
  1. Reduce every x ∈ ℱ_k to one of finitely many ancestors 𝒜_k with min degree 3 and k+3 ≤ n ≤ 2k.
  2. Ancestors are read off the published extreme-point lists for n ≤ 12: Benoit–Boyd for n ≤ 10, Boyd–Elliott-Magwood for n ≤ 12.
  3. Run the **Gap-Bounding (GB) algorithm**. It solves the walk-packing dual DOPT^II on the ancestor and builds a feasible dual for every successor by duplicating walks along the 1-paths. The result is Gap+(x′) ≤ C*(x)·Gap+(x) for all successors x′ (Thm 5.1).
  4. Where GB(x) > 4/3, apply GB to selected successors (Lemma 5, heuristic: bb-move on the 1-edge with largest C(x,e)).
  5. Computation uses Python and Gurobi.
- **Counts (Appendix B.2, VERIFIED):** |𝒜_3| = 1, |𝒜_4| = 5, |𝒜_5| = 44, |𝒜_6| = 715. The extra successor iterations needed were 0, 2, 5 and 10 for k = 3..6.
- **Structure:**
  - ℱ_3 = "two 1/2-triangles connected by three 1-paths". This is the classical 4/3 family; footnote 3 says the instances in [1,15,24] belong to ℱ_3.
  - Footnote 3 also says the instances in [14] belong to ℱ_6. The paper elsewhere says donut instances have a "non-constant surplus of edges over nodes". UNRESOLVED which reference is [14].
  - **Few Edges Hypothesis** (conjecture, not proven): "the maximum integrality gap is realized on a vertex with the minimum possible number of edges in the support graph", i.e. n+3.
  - Empirical data for n ≤ 12: the gap is higher for sparser supports.
- **Caveats:**
  - The proof is computer-aided and uses floating-point Gurobi. I saw no exact-arithmetic certification claim in the parts I read.
  - **Completeness risk.** The k = 6 case needs ancestors with n up to 12, taken from the Boyd–Elliott-Magwood lists. Cook–Hougardy–Petrich (2026) found **1 vertex missing for n=11 and 22 missing for n=12**.
    - An order-6 ancestor at n=12 has 18 edges and min degree 3, so it is **cubic**. At n=11 it has 17 edges: ten degree-3 nodes and one degree-4 node.
    - Whether any missing vertex is in 𝒜_6 is UNKNOWN; neither paper discusses it. Cook et al. cite Villa only in the introduction.
    - k ≤ 5 relies only on n ≤ 10, which Cook et al. reconfirmed. **Robust conclusion: k ≤ 5 is solid; k = 6 is conditional on list completeness.**
- **Extension:**
  - The authors name "constructing 𝒜_7 by exhaustive enumeration" as the natural continuation.
  - Since Lemma 2 gives n ≤ 2k, 𝒜_7 needs n ≤ 14 and 𝒜_8 needs n ≤ 16. Both are covered by the Cook–Hougardy–Petrich bonndata lists (general n ≤ 16).
  - **This is a concrete, feasible project task:** extract 𝒜_7 and 𝒜_8 (min degree 3, |E| = n+7 or n+8) and run GB with exact arithmetic. It would push the excluded region to n+8.
- **A counterexample must violate this:**
  - Every SEP-optimal vertex of the counterexample cost has |supp| ≥ n+7 (or ≥ n+6 if the k=6 lists are doubted).
  - Equivalently, every vertex x with Gap+(x) > 4/3 has k ≥ 7.
  - After contracting 1-paths, its ancestor has ≥ 10 nodes (k+3 ≤ n).

## 2. Exact small-n computations (cross-reference; full notes in exact_gap_computations.md)

- **Cook, Hougardy, Petrich, arXiv:2603.12995 (v5, Sept 2026), VERIFIED abstract and HTML:**
  - "We verify the conjecture for the general case up to n=16", and for half-integral extreme points up to n=18.
  - The maximum gaps for n = 6..16 are 10/9, 9/8, 8/7, 7/6, 20/17, 19/16, 6/5, 35/29, 17/14, 11/9, 27/22. The half-integral column adds n=17: 53/43 and n=18: 26/21.
  - "The integrality gap up to n=16 is still uniquely attained at the extreme points conjectured by Benoit and Boyd."
  - My own observation, not from the paper: for n ≡ 0 mod 3 the values fit (4n+6)/(3n+9).
- **Benoit–Boyd 2008** (MOR 33(4)): exact gap for n ≤ 10. The abstract mentions "a new stronger form of the conjecture which is dependent on n". The formula is UNVERIFIED.
- **Constraint:** a counterexample has **n ≥ 17**, or **n ≥ 19** if its optimal vertex is half-integral. Since every max-gap point is a vertex, this applies to the optimal vertex.

## 3. Half-integral results

The half-integral class is x ∈ {0, 1/2, 1}^E. Equivalently, take the 4-regular 4EC multigraph with each 1-edge doubled.

| Result | Class | Bound | Status |
|---|---|---|---|
| Schalekamp–Williamson–van Zuylen conjecture [SWvZ14] | gap attained on half-integral points | (conjecture) | VERIFIED as stated in JKW/KKO; **open** |
| Boyd–Carr [BC11] (Discrete Opt. 8 (2011) 525–539) | half-integral **triangle points**: 1/2-edges form disjoint triangles | 4/3 (tight) | SECONDARY (JKW: "4/3-approximation algorithm (and an integrality gap of 4/3) for … triangle points (in which the half-integer edges form disjoint triangles)"). Exact hypotheses UNVERIFIED |
| Carr (cited by Villa et al.) | SEP solution with disjoint 1/2-triangles | 4/3 | SECONDARY; probably the same as or a precursor of BC11. UNVERIFIED |
| Mömke–Svensson [MS16] | half-integral **graph**-TSP | 4/3 | SECONDARY (JKW) |
| Jin–Klein–Williamson, arXiv:2211.04639 | half-integral **cycle-cut instances** | 4/3, tight | VERIFIED (PDF) |
| Boyd–Sebő, arXiv:1705.02385 (MP 186 (2021)) | **square points**: 1/2-edges form disjoint 4-cycles, 1-paths arbitrary | between 4/3 and **10/7** | VERIFIED: "Theorem 8: Let x be a square point. Then 10/7 x ∈ T^n." Corollary 4: the gap for square points lies in [4/3, 10/7] |
| KKO, arXiv:1908.00227 | any half-integral optimal x | 1.49993 | VERIFIED abstract |
| Gupta–Lee–Li–Mucha–Newman–Sarkar, arXiv:2111.09290 (IPCO'22, MP 206 (2024)) | any half-integral | 1.4983 | VERIFIED via search snippet and citations |
| Haddadan–Newman, arXiv:1907.02120 | θ-cyclic | 3/2 − θ/10 on 1-edges, (3/2)x on fractional edges; 1/2-cyclic: 3/2 − 1/20 on 1-edges | VERIFIED (Thm 1.3, Cor 1.4) |

### Jin–Klein–Williamson detail (VERIFIED, text extracted)
- **Theorem 1:** "There is a randomized 4/3-approximation algorithm for half-integral cycle cut instances of the TSP that produces an Eulerian tour with expected cost at most 4/3 Σ c_e x_e."
- **Definition 2:** G is a cycle cut instance "if every non-singleton tight set S can be written as the union of two tight sets A, B ≠ S".
- **Equivalent hierarchy form:**
  - Fix a root r. Critical cuts are tight sets not containing r that are crossed by no other tight set.
  - Def. 6: S is a **cycle cut** if contracting V∖S and S's children gives "a cycle of length at least three with two parallel edges between each adjacent node". Otherwise S is a **degree cut**.
- **Covered:** both the Fig. 1 graph-TSP 4/3 family and the Boyd–Sebő **k-donuts** are cycle-cut instances. Triangle points need not be, so JKW and BC11 are incomparable classes.
- **Technique:** top-down induction over the critical-cut hierarchy. Distributions of "patterns" (multisets of edges entering a cut) are kept inside an invariant region R. Each edge is used with probability ≤ 2/3 in the 4-regular multigraph, i.e. ≤ (4/3)x_e.
- **Open, by the authors' own statement:**
  - The general half-integral case.
  - Non-half-integral cycle cuts.
  - The **"half-integral degree cut case, in which every vertex has degree four, all edges have LP value 1/2, and every non-trivial cut has at least six edges"**. This is the residual hard core.
- **A half-integral counterexample must** contain at least one **degree cut** in its critical tight-set hierarchy. It must also not be a triangle point.

### Boyd–Sebő detail (VERIFIED)
- Theorem 4: "If G=(V,E) is a cubic, 3-edge-connected Hamiltonian graph, then the everywhere 6/7 vector for G is in T^n."
  - So for a 2/3-uniform point on a Hamiltonian 3EC cubic graph, **gap ≤ 9/7 < 4/3**.
- Corollary 1: node-weighted costs on square points give OPT ≤ 9/7 LP. The exact hypotheses are only partly read.
- Technique: Kotzig's theorem on Eulerian trails avoiding forbidden bitransitions in 4-regular graphs, plus rainbow / 2-factor decompositions.

## 4. 2/3-uniform (cubic 3EC) results: the k=3 instance of Carr–Vempala

| Result | Statement | Status |
|---|---|---|
| Boyd–Sebő | Hamiltonian cubic 3EC: everywhere 6/7 ∈ T (ratio 9/7) | VERIFIED |
| Haddadan–Newman–Ravi, arXiv:1707.05387 (MP 2020) | cubic 3EC: everywhere **18/19** dominates a convex combination of tours (ratio 27/19 ≈ 1.421). 3EC cubic bipartite: everywhere 12/13 (ratio 18/13 ≈ 1.385) | VERIFIED (Thm 1, Thm 7) |
| Haddadan–Newman 1907.02120 | 2/3-uniform: (17/12)x ∈ TSP; if G_x is Hamiltonian, (87/68)x | VERIFIED (Thm 1.5) |
| Carr–Ravi (via HNR Thm 8) | half-integral x: (4/3)x dominates a convex combination of **2EC multigraphs** (2EC relaxation, not TSP) | VERIFIED as stated in HNR |
| "square-free 2-factor" results (from the task list) | not found in HNR. Possibly in van Zuylen / Boyd–Iwata–Takazawa cubic-graph work | **UNVERIFIED** |

**Constraint:** a 2/3-uniform counterexample, which is cubic 3EC, must have a **non-Hamiltonian** support (a 3EC cubic non-Hamiltonian graph, i.e. snark-like or Tutte-type). Its ratio is also ≤ 27/19.

## 5. Graph-TSP: costs are the shortest-path metric of an unweighted graph G

| Result | Class | Bound | Status |
|---|---|---|---|
| Sebő–Vygen, arXiv:1201.1870 (Combinatorica 2014) | all graph-TSP | **7/5** relative to the LP lower bound ("The same methods also provide the lower bounds (arising from LP relaxations)") | VERIFIED abstract |
| Mömke–Svensson, arXiv:1104.3090 (JACM 2016) | all graph-TSP | 1.461 relative to Held–Karp (= gap bound) | VERIFIED |
| Mömke–Svensson | graphs whose every block is **claw-free or of max degree 3** | HK gap **= 4/3** (tight). Lemma 5.1: "any 2-vertex-connected graph of degree at most 3 has a spanning Eulerian multigraph with at most 4n/3 − 2/3 edges" | VERIFIED |
| Boyd–Sitters–van der Ster–Stougie (MP 144 (2014)) | cubic graphs | tour ≤ 4n/3 − 2 ⇒ gap ≤ 4/3 | VERIFIED via abstract snippets |
| Correa–Larré–Soto, arXiv:1310.1896 (SIDMA 2015) | 2-connected cubic | tour ≤ (4/3 − 1/61236)n ⇒ gap < 4/3. Also extended to connected cubic | VERIFIED via snippet (the connected case is SECONDARY) |
| van Zuylen, arXiv:1507.07121 | cubic | 4/3 − 1/8754 | SECONDARY |
| Candráková–Lukoťka | 2-connected cubic | 1.3n − 2 | SECONDARY |
| Dvořák–Král'–Mohar, arXiv:1608.07568 | simple 2-connected cubic | 9n/7 − 1 | SECONDARY (abstract snippet) |
| Wigal–Yoo–Yu, arXiv:2112.06278 | simple 2-connected subcubic with n₂ degree-2 nodes | (5n + n₂)/4 − 1; cubic: 5/4, tight | VERIFIED abstract |
| Mucha | graph-TSP 13/9 | | UNVERIFIED; superseded by 7/5 |

For graph-TSP, LP ≥ n, so a bound "tour ≤ αn" gives gap ≤ α.

**Constraint:** a graph-TSP counterexample must have gap ≤ 7/5. Its graph must contain a 2-connected block that is neither claw-free nor subcubic. It cannot be cubic or subcubic, and its optimal LP solution cannot be half-integral.

**Caution:** the 4/3 *lower-bound* family is itself graph-TSP, with a subcubic, claw-free-block support.

## 6. Other restricted cost classes

| Result | Bound | Status |
|---|---|---|
| Qian–Schalekamp–Williamson–van Zuylen, arXiv:1107.1630: **1,2-TSP** | gap ≤ **5/4** unconditionally; 10/9 under structure; verified ≤ 10/9 for n ≤ 12 | VERIFIED abstract |
| SWvZ, arXiv:1107.1628: Boyd–Carr conjecture | min **integer 2-matching ≤ 10/9 · SEP(c)** for metric c | VERIFIED: "There exists a G2M of cost at most 10/9 times the value of the subtour LP" |
| SWvZ Conjecture 2 | gap attained for "fractional 2-matching costs" (an optimal SEP solution is also an optimal fractional 2-matching, so half-integral with 1/2-edges in odd cycles) | VERIFIED as a conjecture (open) |
| Boyd–Carr (via SWvZ) | the 10/9 conjecture holds when the 1/2-cycles all have the same odd size k and the support is (k−1)-edge-connected, with bound (3k+1)/(3k) | VERIFIED as cited in SWvZ |

## 7. General bounds (context)

- Wolsey 1980 and Shmoys–Williamson 1990: (3/2)x ∈ T (VERIFIED as Thm 2 in Boyd–Sebő; also Cunningham).
- Karlin–Klein–Oveis Gharan, arXiv:2105.10043: gap ≤ 3/2 − ε with ε > 10^−36 (VERIFIED via snippet).
- Gurvits–Klein–Leake, arXiv:2311.09072 (ICALP'24): a "minor improvement" of the constant. The exact value is UNVERIFIED.

---

## 8. Consolidated constraint list: what a counterexample (c, x*) MUST satisfy

Let x* be any SEP-optimal vertex for c.

1. **n ≥ 17**: computationally verified to n = 16 [CHP26]. If x* is half-integral, **n ≥ 19** [CHP26].
2. **|supp(x*)| ≥ n+7** [VVBM25]. This is robustly ≥ n+6, since the k=6 case rests on n=11,12 lists now known to be incomplete. The 1-path-contracted ancestor has min degree 3 and between k+3 and 2k nodes.
3. x* is **not a triangle point**: the 1/2-edges do not form disjoint triangles [BC11, SECONDARY].
4. If x* is half-integral:
   - it is **not a cycle-cut instance**, so its critical tight-set hierarchy contains a degree cut [JKW22];
   - its gap is ≤ 1.4983 [GLLMNS22];
   - if it is a square point, its gap is ≤ 10/7 [BS21].
5. If c is a **graph metric**:
   - gap ≤ 7/5 [SV14];
   - G is not cubic [BSvdSS14, CLS15];
   - G is not "every block claw-free or subcubic" [MS16];
   - x* is not half-integral [MS16 via JKW].
6. If c ∈ {1,2}: impossible, since gap ≤ 5/4 [QSWvZ].
7. The integer 2-matching optimum is ≤ (10/9)·SEP(c) [SWvZ]. So **OPT / (min 2-matching) > 6/5**: subtour patching must cost more than 20% of the 2-matching.
8. If x* is 2/3-uniform (cubic 3EC support, everywhere 2/3):
   - G_x* is **non-Hamiltonian** [BS21, Thm 4];
   - gap ≤ 27/19 [HNR];
   - if Hamiltonian, gap ≤ 87/68 [HN19] or 9/7 [BS21];
   - if bipartite, gap ≤ 18/13 [HNR].
9. Overall gap < 3/2 − 10^−36 [KKO21].

## 9. WLOG structure theorems (where the search may restrict itself)

- **Any fixed x with Gap+(x) > 4/3 suffices.** x need not be optimal for c, and the metric closure of the separating c works [Goe95 / CV04 equivalence].
- **Cubic support, 1-edges forming a perfect matching, fractional edges forming a 2-factor** (θ-cyclic points) [CV04]. The fractional 2-factor may further be taken to be a **Hamiltonian cycle** (Carr–Vempala points) or **disjoint 4-cycles** (Boyd–Carr points), with the support **3-edge-connected** in either case [BC11, CV04, BS21]. None of these classes forces half-integrality.
- **Everywhere-2/k on a k-regular k-EC multigraph** [CV04 Prop.].
- **Vertices of SEP; ancestors plus 1-paths.** Lengthening 1-paths never decreases Gap+ [VVBM25, Lemma 3]. GB bounds all 1-path lengths at once.
- **NOT proven WLOG:**
  - half-integrality (SWvZ conjecture);
  - |E| = n+3 (Few Edges Hypothesis);
  - fractional-2-matching costs (SWvZ Conj. 2).
- **Tension with the constraints:** the fundamental classes are all cubic, so |E| = 3n/2. Taken as ancestors with no 1-paths contracted, that is k = n/2 ≥ 7 when n ≥ 14, which is compatible with constraint 2.

## 10. Actionable notes for the engine
- Extract 𝒜_7 (n ≤ 14) and 𝒜_8 (n ≤ 16) from the bonndata lists, then re-run the Villa GB algorithm in exact arithmetic. This either extends constraint 2 or finds a candidate.
- Re-check 𝒜_6 against the 23 newly found n=11,12 vertices; Villa's k=6 claim depends on them.
- Targeted search classes that survive every constraint above:
  - half-integral degree-cut cores: 4-regular, all x_e = 1/2, every non-trivial cut ≥ 6 edges;
  - 2/3-uniform points on non-Hamiltonian 3EC cubic graphs;
  - Carr–Vempala / Boyd–Carr points with θ ≠ 1/2.

## References (as checked)
- [VVBM25] Villa, Vercesi, Barta, Mastrolilli, arXiv:2507.07003 (v2).
- [CHP26] Cook, Hougardy, Petrich, arXiv:2603.12995 (v5, 2026).
- [BB08] Benoit, Boyd, MOR 33(4) 2008, doi:10.1287/moor.1080.0337.
- [BC11] Boyd, Carr, Discrete Optimization 8 (2011) 525–539, doi:10.1016/j.disopt.2011.05.002.
- [CR98] Carr, Ravi, IPCO 1998, 112–125.
- [CV04] Carr, Vempala, Math. Prog. A 100 (2004) 569–587.
- [Goe95] Goemans, Math. Prog. 69 (1995).
- [BS21] Boyd, Sebő, arXiv:1705.02385, Math. Prog. 186 (2021) 289–307.
- [HNR] Haddadan, Newman, Ravi, arXiv:1707.05387.
- [HN19] Haddadan, Newman, arXiv:1907.02120.
- [JKW22] Jin, Klein, Williamson, arXiv:2211.04639.
- [KKO20] Karlin, Klein, Oveis Gharan, arXiv:1908.00227.
- [KKO21] Karlin, Klein, Oveis Gharan, arXiv:2105.10043.
- [GLLMNS22] Gupta, Lee, Li, Mucha, Newman, Sarkar, arXiv:2111.09290.
- [SWvZ] Schalekamp, Williamson, van Zuylen, arXiv:1107.1628.
- [QSWvZ] Qian, Schalekamp, Williamson, van Zuylen, arXiv:1107.1630.
- [MS16] Mömke, Svensson, arXiv:1104.3090.
- [SV14] Sebő, Vygen, arXiv:1201.1870.
- [BSvdSS14] Boyd, Sitters, van der Ster, Stougie, Math. Prog. 144 (2014).
- [CLS15] Correa, Larré, Soto, arXiv:1310.1896.
- [WYY] Wigal, Yoo, Yu, arXiv:2112.06278.
- [DKM] Dvořák, Král', Mohar, arXiv:1608.07568.
- [GKL] Gurvits, Klein, Leake, arXiv:2311.09072.
