# Exact integrality-gap computations for metric TSP (SEP / subtour LP)

Compiled 2026-11-26. Every statement below was checked against the source text unless it is tagged
**UNVERIFIED** or **DERIVED** (DERIVED means I worked it out from verified statements, so check it before relying on it).

Sources read in full text:
- [CHP] W. Cook, S. Hougardy, M. Petrich, "Extending Exact Integrality Gap Computations for the Metric TSP",
  arXiv:2603.12995. Versions: v1 (13 Mar 2026), v2 (25 Mar), v3 (30 Apr), v4 (7 Jul), **v5 (8 Sep 2026, the current one)**.
  I read v1 and v5 in full (PDF text).
- [BEM] S. Boyd, P. Elliott-Magwood, "Structure of the extreme points of the subtour elimination polytope of the STSP",
  RIMS Kokyuroku Bessatsu B23 (2010) 33-47. Full PDF: site.uottawa.ca/~sylvia/publications/boydelliottmagwoodsubtourptsKyoto2010.pdf
- [ABE] A. Alexander, S. Boyd, P. Elliott-Magwood, "On the integrality gap of the 2-edge connected subgraph problem"
  (TR, Univ. Ottawa, about 2006). Full PDF: site.uottawa.ca/~sylvia/publications/AlexanderBoydElliottmagwood2EC.pdf
- [Z] X. Zhong, "Lower bounds on the integrality ratio of the subtour LP for the TSP", arXiv:2102.04765 (DAM 365 (2025)).
- [VVBM] T. Villa, E. Vercesi, J. Barta, M. Mastrolilli, "The integrality gap of the TSP is 4/3 if the LP solution has at
  most n+6 non-zero components", arXiv:2507.07003v3 (Oct 2026; IPCO 2026).
- [QSWZ] Qian, Schalekamp, Williamson, van Zuylen, "On the integrality gap of the subtour LP for the 1,2-TSP", arXiv:1107.1630v3.
- [SBG] Sosso, Bernardelli, Gualandi, "The Cloven Traveling Salesman ... small ATSP instances", arXiv:2511.05045.
- [VGBMG] Vercesi, Gambardella, Barta, Mastrolilli, Gualandi, "On the integrality gap of small asymmetric TSPs", arXiv:2506.10671.
- Boyd's vertex page: site.uottawa.ca/~sylvia/subtourvertices/index.htm
- Local bonndata README: data/bonndata/README/README.txt

Not obtainable (paywalled, no preprint found): [BB] G. Benoit, S. Boyd, "Finding the exact integrality gap for small
traveling salesman problems", Math. Oper. Res. 33(4):921-931 (2008), and its IPCO 2002 precursor (Boyd & Labonte,
LNCS 2337, 83-92). Everything about [BB] below comes from its abstract (via OpenAlex) or from what CHP, BEM, ABE, Z and VVBM
say about it. The section on [BB] marks this.

---

## 0. Headline table: maximum integrality gap alpha_n of SEP over metric costs on n nodes

| n | alpha_n (all vertices) | alpha_n (half-integral vertices) | first established by | attaining vertex (unique up to isomorphism) |
|---|---|---|---|---|
| 3-5 | 1 | 1 | (all vertices are tours) | - |
| 6 | 10/9 | 10/9 | BB | x(1,1,1) |
| 7 | 9/8 | 9/8 | BB | x(1,1,2) |
| 8 | 8/7 | 8/7 | BB | x(1,2,2) |
| 9 | 7/6 | 7/6 | BB | x(2,2,2) |
| 10 | 20/17 | 20/17 | BB | x(2,2,3) |
| 11 | 19/16 | 19/16 | BEM (all; list missed 1 vertex), BB (half-int) | x(2,3,3) |
| 12 | 6/5 | 6/5 | BEM (all; list missed 22 vertices), BB (half-int) | x(3,3,3) |
| 13 | 35/29 | 35/29 | CHP (all), BB (half-int; list missed 5) | x(3,3,4) |
| 14 | 17/14 | 17/14 | CHP (all), BB (half-int; list missed 18) | x(3,4,4) |
| 15 | 11/9 | 11/9 | CHP v4/v5 (all), CHP v1 (half-int) | x(4,4,4) |
| 16 | 27/22 | 27/22 | CHP v5 (all), CHP v1 (half-int) | x(4,4,5) |
| 17 | not computed | 53/43 | CHP v5 | x(4,5,5) |
| 18 | not computed | 26/21 | CHP v5 | x(5,5,5) |

Here x(a,b,c) is the Benoit-Boyd vertex defined in section 1: two 1/2-triangles joined by three paths of 1-edges with
a, b, c edges, where a+b+c = n-3.

The values come from CHP v5 Table 4, whose column is headed "Integrality gap (half-integral)". There is one value per n
for n ≤ 16, and the n=17 and 18 values are in parentheses because only half-integral vertices were enumerated. CHP v5 §3 says:
"The integrality gap up to n = 16 is still uniquely attained at the extreme points conjectured by Benoit and Boyd [3].
The same holds true when restricted to half-integral extreme points up to n = 18." In v1 these limits were n ≤ 14 (general)
and n ≤ 16 (half-integral). v1 also said "For n = 17 our implementation of Step 5'' is too slow to compute the largest integrality gap."

Every value in the table equals 1 + 1/(3 + 2(1/a + 1/b + 1/c)) with (a,b,c) as balanced as possible
(I checked each n = 6..18 by hand; see section 1). **No n ≤ 16, and no half-integral n ≤ 18, comes anywhere near 4/3:
the largest computed value is 26/21 ≈ 1.238 (n=18, half-integral).**

---

## 1. The extremal vertices: the Benoit-Boyd family x(a,b,c)

Definition (from [Z] §5.1, where it is written x_{i,j,k} with a=i+1, b=j+1, c=k+1):
- The nodes are X_0..X_a, Y_0..Y_b, Z_0..Z_c, so n = a+b+c+3 (equivalently i+j+k+6).
- Path edges X_r X_{r+1}, Y_s Y_{s+1}, Z_t Z_{t+1} have x_e = 1. These are three "1-paths" with a, b, c edges.
- Edges X_0Y_0, X_0Z_0, Y_0Z_0 and X_aY_b, X_aZ_c, Y_bZ_c have x_e = 1/2. These form two 1/2-triangles at the two ends.
- All other edges have x_e = 0. The support has n+3 edges, the minimum possible for a fractional vertex ([VVBM] Lemma 1).
  So this is family F_3 of [VVBM], which says F_3 "consists precisely of those vertices formed by two 1/2-triangles connected by three 1-paths".
- This is the familiar "two half-triangles plus three paths" (prism-like) vertex. n=6 is the envelope/prism graph, called
  the "envelope graph" in the bonndata README.

Gap formula:
- [Z] Lemma 6.2 shows any metric instance whose optimal SEP solution is isomorphic to x(a,b,c) has ratio at most
  1 + 1/(3 + 2(1/a + 1/b + 1/c)).
- [Z] Remark 6.3 says "Theorem 4.1 in [BB] shows that the upper bound in Lemma 6.2 is tight".
- [Z] Theorem 6.4 notes the bound is maximised when a, b, c are as equal as possible:
  - n ≡ 0 (mod 3): 1 + 1/(3 + 18/(n-3)).
  - n ≡ 1 (mod 3): 1 + 1/(3 + 2(6/(n-4) + 3/(n-1))).
  - n ≡ 2 (mod 3): 1 + 1/(3 + 2(3/(n-5) + 6/(n-2))).
  - In every case the bound tends to 4/3 as n grows.
- [Z] Remark 6.5 states BB's Conjecture 4.1: "the given bounds in Theorem 6.4 hold for arbitrary Metric TSP instances with
  n vertices and [are] tight". That is BB's "new stronger form of the conjecture which is dependent on n" (BB abstract).
  CHP verified it for n ≤ 16, and for half-integral vertices for n ≤ 18.
- DERIVED check (I did the arithmetic for n=6..18):
  - (1,1,1) gives 10/9; (1,1,2) gives 9/8; (1,2,2) gives 8/7; (2,2,2) gives 7/6.
  - (2,2,3) gives 20/17; (2,3,3) gives 19/16; (3,3,3) gives 6/5.
  - (3,3,4) gives 35/29; (3,4,4) gives 17/14; (4,4,4) gives 11/9.
  - (4,4,5) gives 27/22; (4,5,5) gives 53/43; (5,5,5) gives 26/21.
  - All 13 match CHP Table 4 exactly.

Worst-case cost structure:
- [Z] §7 says the distances "are the same as the corresponding distances of the Metric TSP instances Benoit and Boyd
  described in [BB]":
  - consecutive path nodes on the X-path are 1/a apart (similarly 1/b on Y and 1/c on Z);
  - triangle edges are X_0Y_0 = 1/a + 1/b, Y_0Z_0 = 1/b + 1/c, X_0Z_0 = 1/a + 1/c, and the same at the other end;
  - in BB's metric instance, all remaining distances are the shortest-path (metric) closure of this weighted graph.
- Geometrically, these are three parallel "lines" of length 1, each carrying equally spaced points, with the two end
  triangles joining the line ends.
- DERIVED: SEP value = 3 + 2S and optimal tour = 4 + 2S, where S = 1/a + 1/b + 1/c. The ratio (4+2S)/(3+2S) matches the
  formula. This agrees with [Z] Lemma 7.1 for the rectilinear analogue.
- Cross-check: [ABE] Fig. 3 shows explicit costs. For n=6 they are 1/10 on the 1-edges and 1/5 on the triangle edges
  (scaled so the tour costs 1). For n=9 they are 1/14 and 1/7. Both match (1-edge spacing s, triangle edges 2s).
- Hougardy (ORL 2014, arXiv:1402.5904) and Zhong give Euclidean (resp. rectilinear) realisations of the same
  three-lines structure, with ratios tending to 4/3.

Related structural conjectures:
- [Z] Conjecture 1.2: the gap-maximising instances for each n have an optimal SEP solution with x = 1/2 on two disjoint
  triangles and x in {0,1} elsewhere. [Z] Theorem 1.3: assuming this, BB's instances are the maximisers.
- [VVBM] "Few Edges Hypothesis": for every n, the maximum gap is attained on a vertex with the minimum possible support
  size n+3. [VVBM] §7, Fig. 5: for n ≤ 12 (data from Boyd's lists), the gap of a vertex visibly decreases as the
  support-edge count increases.

---

## 2. CHP 2026 (arXiv:2603.12995 v1-v5): method, pruning, runtimes

Framework: CHP "closely follow the first approach of Benoit and Boyd", with stronger pruning, PPL instead of PORTA, and much
more hardware. Hardware is a 2.55 GHz AMD EPYC 9684X with 96 cores (v5; v1 said 3.6 GHz). CHP say it is ">10^6 times faster
than [BB]" for n=10. They keep Q_n, a set of non-isomorphic vertex representatives.

- **Step 1'' (candidate supports):** nauty `geng` generates all non-isomorphic 2-vertex-connected graphs on n nodes with
  ≤ 2n-3 edges and min degree ≥ 3 (identical to Step 1 of BEM). The call is `callgeng2 -N384 n -Cd3u 0:[2n-3]`. Graph counts
  (CHP Table 1):
  - n = 6, 7, 8, 9, 10: 2; 4; 38; 302; 3,745.
  - n = 11, 12, 13: 54,721; 956,444; 18,957,450.
  - n = 14, 15, 16: 419,857,629; 10,244,082,421; 272,892,743,415.
  - Generation itself takes 2,371 s at n=16.
- **Step 2'' (per-graph vertex enumeration):**
  - Prune graphs with BEM's density criterion and 1-block-toughness (removes about 25% at n=12, "as observed in [BEM]").
  - "New checks are able to remove 96% of the graphs for 11 ≤ n ≤ 16 safely [17]", where [17] is M. Petrich, Master's
    thesis, Bonn 2026 (thesis not seen; **content of these checks UNVERIFIED**).
  - For each surviving G, fix x_e = 0 for e ∉ E(G) and enumerate all vertices of the face with PPL 1.2.
  - Keep only vertices whose support is exactly G (Hamiltonian cycles of G are dropped).
- **Step 3'' (edge splitting):** apply BEM's edge-splitting operations to the vertices in Q_{n-1}. This "produces among
  others all extreme points with adjacent 1-edges". (v1 described it as just subdividing a 1-edge.) Vertices produced
  only by this step (CHP v5 Table 2):
  - n = 6, 7, 8, 9: 1; 3; 8; 40.
  - n = 10, 11, 12: 321; 3,616; 48,002.
  - n = 13, 14: 738,530; 12,188,043.
  - n = 15, 16: 216,746,143; 4,007,938,126.
  - Step 3'' takes 18,216 s at n=16.
- **Step 4'' (isomorphism):** canonical form of the edge-coloured support graph (colour = rank of the weight), computed
  with nauty via a layered-graph transform.
- **Step 5'' (gap per vertex):** for each x in Q_n, CPLEX 20.1.0 solves

      1/gap+(x) := min x^T c  s.t.  c_ij + c_jk >= c_ik  (all i,j,k),  c(t) >= 1  (all tours t),  c >= 0.

  - Tour constraints are added by cutting planes.
  - Floating-point primal and dual solutions are rounded to rationals, and feasibility and optimality are then
    checked exactly.
  - Unlike BB, there are **no complementary-slackness constraints forcing x to be SEP-optimal for c**.
  - DERIVED: max_x gap+(x) still equals alpha_n. First, gap+(x) ≥ gap(x). Second, gap+(x) = sup TSP(c)/cx ≤
    sup TSP(c)/SEP(c) = alpha_n, because cx ≥ SEP(c). Per-vertex values can differ from BB's per-vertex gap.
- **Half-integral case:** Step 1'' generates only graphs with max degree 4; Step 2'' is otherwise "similar to [BB]".
- **Validation:**
  - Two independent extreme-point tests and one independent isomorphism test.
  - Re-running with lrslib 7.3a (reverse search) up to n=14 and Normaliz 3.11.1 (pyramid decomposition) up to n=15.
  - Both gave matching results.
  - The runtime of the lrs/Normaliz reruns is the reason they stopped there (lrs at n=14: 133,148 s; Normaliz at n=15: 116,936 s).
- **No reduction of the form "only vertices with property P need checking" is used for the gap step.** Every non-isomorphic
  vertex gets an exact gap+ LP. All pruning happens in the enumeration (support-graph necessary conditions, plus
  generation of the adjacent-1-edge / tight-3-set vertices from n-1).

Counts of non-isomorphic vertices (tour included; CHP Table 4 = bonndata README):

| n | all | half-integral |
|---|---|---|
| 6 | 2 | 2 |
| 7 | 3 | 3 |
| 8 | 13 | 12 |
| 9 | 56 | 42 |
| 10 | 462 | 208 |
| 11 | 4,973 | 1,023 |
| 12 | 68,342 | 5,638 |
| 13 | 1,050,837 | 31,692 |
| 14 | 17,672,908 | 185,644 |
| 15 | 319,185,400 | 1,109,906 |
| 16 | 6,165,914,700 | 6,780,557 |
| 17 | - | 42,134,667 (v1 had 42,134,663; README: an earlier file "omitted four vertices") |
| 18 | - | 266,146,869 |

Runtimes in seconds (CHP v5 Tables 3 and 4). "Enum" is Steps 1''-4''; "gap+" is Step 5''.

| case | n | enum | gap+ | total |
|---|---|---|---|---|
| general | 14 | 849 | 513 | 1,362 |
| general | 15 | 27,989 | 14,274 | 42,263 |
| general | 16 | 2,107,904 | 432,949 | 2,540,853 (about 29 days wall on 96 cores) |
| half-integral | 16 | 656 | 295 | 951 |
| half-integral | 17 | 9,568 | 2,968 | 12,536 |
| half-integral | 18 | 195,586 | 35,097 | 230,683 |

Corrections to earlier lists (CHP §1, §3):
- Boyd's published lists miss **1 vertex at n=11 and 22 at n=12** (BEM Table 2 has 4,972 and 68,320 including the tour,
  against CHP's 4,973 and 68,342).
- BB's half-integral lists miss **5 vertices at n=13 and 18 at n=14** (23 in total).
- CHP footnote: the counts in BB's Table 2 "seem not to include the integer tour vertex", contrary to BB's text.
- Boyd's page says her files omit the tour for 6 ≤ n ≤ 10 and include it for n = 11, 12.
- CHP do not list the missing vertices explicitly. They can be found by diffing the bonndata lists against Boyd's.
- Data: bonndata, doi:10.60507/FK2/JK95PC.
  - Boyd's text format is used for all-vertices n ≤ 15 and half-integral n ≤ 16.
  - A compact format is used for vertices16 and half_integral 17 and 18 (see the README).
  - Locally present: vertices6-12 and half_integral_vertices6-14.

---

## 3. Benoit & Boyd 2008 (MOR 33:921-931) [paper itself not accessed]

- Abstract (verbatim via OpenAlex): "...obtain the exact integrality gap for all values of n up to 10 and a lower bound
  for this gap for all values of n from 11 to 14. Our results give rise to a new stronger form of the conjecture which is
  dependent on n."
- **Gap values n=6..10:** 10/9, 9/8, 8/7, 7/6, 20/17. Sources: [ABE] Table 1, column alpha_TSP; CHP "Our results match
  those reported in [3,6] up to n=10".
- **Uniqueness:** "Surprisingly, for each value of n, there was a unique extreme point of the SEP polytope that gave the
  maximum ratio" ([ABE] §2). The attaining vertices are x(a,b,c) with balanced paths ([Z] §1, Remarks 6.3 and 6.5;
  CHP "extreme points conjectured by Benoit and Boyd").
- **Per-vertex LP (as described by [ABE] eq. (12)):** min c·x_i s.t. c ≥ 0, c metric, c(T) ≥ 1 for all tours T, and
  "c is optimal for SEP w.r.t. x_i" (complementary-slackness constraints).
  - This computes 1/gap(x_i) in the strict sense, i.e. the [VVBM] Gap(x) with x ∈ argmin SEP(c).
  - VVBM call BB's LP "OPT(x)".
- **Enumeration** (described in CHP §2):
  - Steps 1'-5': graph generation with nauty, vertex enumeration per support graph with PORTA, and 1-path subdivision
    (BB's theorem that x is a vertex iff its "bb-move" image is, [VVBM] Thm 3; BEM Thm 2.10).
  - Took "within four days" on a 400 MHz UltraSPARC-II for n ≤ 10.
  - For n=11, "PORTA was unable to generate all of the vertices ... even after running for weeks" (BB as quoted by CHP).
- **n=11..14 (half-integral):** BB enumerated all half-integral vertices for 11 ≤ n ≤ 14 ([ABE] §3). The half-integral
  maxima are 19/16, 6/5, 35/29, 17/14 ([ABE] Table 2). These are BB's "lower bounds" for n=11..14 (the general values were
  later confirmed by BEM for 11-12 and CHP for 13-14).
- BB Theorem 2 (per [VVBM]): every fractional vertex has at least three distinct 1-paths.
- BB also proved |E_x| ≤ 2n-3 (with Boyd-Pulleyblank).
- **UNVERIFIED:** any further detail of BB's paper text (exact theorem numbering beyond what [Z] and [VVBM] cite,
  intermediate gap distributions, per-n second-best vertices). Drawings of all n=10 vertex supports are at
  site.uottawa.ca/~sylvia/subtourvertices/10nodeverticespics.ps.

---

## 4. Boyd & Elliott-Magwood 2010 (RIMS B23): n = 11, 12

**Structural results used for pruning (§2-3):**
- Thm 2.1 (Boyd-Pulleyblank): |E(G_x)| + q/2 ≤ 2n-3, where q counts degree-3 nodes with no incident 1-edge.
- Thm 2.2: at least three 1-edges.
- Thm 2.3 (Goemans) and Cor 2.4: |E(G_x[U])| ≤ 2|U| - b(U) - 3, where b(U) is the number of bipartite components.
- Prop 2.5: G_x is 2-vertex-connected.
- Thm 2.7: G_x is **1-block-tough**: |T| ≥ b_0(G-T) + b_1(G-T)/2 for all T. The proof shows that a violation gives an
  unbounded SEP dual.
- Thm 2.8 / 2.9: edge-split and unsplit of a 1-edge. The split x↑_z(zw, E1, E2) of a vertex of S^n is a vertex of S^{n+1}.
- Thm 2.10 (BB): x with x_uv = x_vw = 1 is a vertex iff its contraction is.
- Thm 2.12 / 2.13: shrink or expand a tight fractional odd cycle.
- Cor 2.14: every vertex with a tight set of size 3 comes from S^{n-1} or S^{n-2}.
- Prop 3.4: if min degree ≥ 3, there is a laminar cobasis whose Laminar Basis Tree has leaves exactly at the 1-edges.

**Algorithm:**
- Pair each candidate support graph with each candidate Laminar Basis Tree and each 1-edge matching (size 3..⌊n/2⌋).
- Then add the vertices produced by Thm 2.9 / 2.13 from n-1 and n-2, and remove isomorphs with nauty.

**Pruning results (Table 1):**
- n=11: 54,721 candidate graphs. 3,649 are eliminated by Cor 2.4 and 11,136 by block-toughness, leaving 42,087.
- n=12: 956,444 candidate graphs. 29,654 are eliminated by Cor 2.4 and 211,037 by block-toughness, leaving 715,753.
- Only 24 and 92 eligible Laminar Basis Trees remain for n = 11 and 12.

**Vertices produced (Table 2):**
- n=11: 673 by pairing, 15 by Thm 2.13, 4,386 by Thm 2.9; 4,972 total.
- n=12: 9,265, 378 and 60,390; 68,320 total. The totals include the tour, and some vertices are generated twice.
- "over 85% of the extreme points in each case were generated by the edge-splitting operation (this is true for all 7 ≤ n ≤ 12)".

**Gap:** "This value was 19/16 for n = 11 and 6/5 for n = 12, which verifies that the conjecture by Benoit and Boyd ...
holds true for n = 11 and n = 12." The method is the BB per-vertex LP.

**Time (UltraSPARC-II):**
- n=11: just under 20 h.
- n=12: 8 pieces on 8 processors, 16-24 days each.
- n=10: under 7 min, against BB's almost 4 days.

**Caveat:** BEM's lists were later shown incomplete (1 and 22 missing; see section 2). The gap values were nevertheless
right (CHP confirm 19/16 and 6/5).

---

## 5. Other exact or computational gap results

**2-edge-connected subgraph (2EC) [ABE]:**
- Uses the BB-style per-vertex LP over SEP vertices, with tours replaced by the set M_n of Monma-Munson-Pulleyblank
  minimal 2-vertex-connected subgraphs. This works because for metric costs the 2EC LP optimum equals the SEP optimum.
- They only needed to solve the 2EC LP for vertices whose TSP LP value is below the current best: one vertex per n for
  n = 6..9 and two for n = 10.
- alpha_2EC for n = 6..10: 10/9, 9/8, 8/7, 7/6, **7/6**. At n=10 it is 7/6 < 20/17, attained by two vertices.
  For n ≤ 9 the attaining vertex is the same as for TSP.
- Half-integral, n = 11..14: 7/6 for every n.
- The family in their Fig. 1 gives (6k+1)/(5k+1), which is 13/11 > 7/6 at n=16.
- They conjecture alpha_2EC = 6/5.

**1,2-TSP [QSWZ] (exhaustive over biconnected graphs for n ≤ 10; vertex-list check for n = 11, 12):**
- Gaps: n=6: 8/7.5; n=7: 8/7.5; n=8: 9/8.5; n=9: 10/9; n=10: 11/10; n=11: 12/11; n=12: 13/12. All are ≤ 10/9.
- For n=11 and 12 they solved, for each vertex x in Boyd's lists, an IP in c ∈ {1,2}^E.
- Caveat (mine): those lists were later shown to miss 1 vertex (n=11) and 22 (n=12).

**Rectilinear TSP [Z] §4:**
- Exact via a per-vertex LP over coordinates, run on Boyd's lists for n = 6..10.
- Ratios as given in the figure caption: n=6: 18/17, n=7: 13/12, n=8: 34/31, n=9: 31/28, n=10: 28/25.
- Maximisers are again two 1/2-triangles plus three 1-paths, but the paths are unbalanced (more nodes on the middle line).
- Took about 1 month on an i5 for n=10. A single n=11 LP did not finish in a month.
- Multidimensional rectilinear (R^3) achieves the metric values ([Z] §7).

**[VVBM] computer-aided proof:**
- Gap(x) ≤ 4/3 for all vertices (any n) with |supp| ≤ n+6, i.e. the families F_3..F_6.
- Method: enumerate "ancestors" (no degree-2 nodes; k+3 ≤ n ≤ 2k) from vertex lists, then apply a dual-based
  Gap-Bounding algorithm that bounds the gap of every 1-path subdivision.
- Caveat (mine): A_6 needs complete lists up to n=12, and [VVBM] v3 (Oct 2026) still cites Boyd's lists (accessed
  04.06.2025), which miss 23 vertices at n = 11, 12. Whether any missing vertex is an ancestor in A_6 (n+6 edges, no
  degree-2 node) is **UNVERIFIED**. F_3..F_5 only need n ≤ 10 and are unaffected.

**ATSP (asymmetric SEP):**
- Elliott-Magwood (thesis) computed exact gaps for n ≤ 7 over all vertices, and for half-integral vertices at n = 8, 9 (per [SBG]).
- [SBG] gives exact half-integral ATSP gaps by enumerating pairs of cycle covers:
  - n=5: 5/4; n=6, 7, 8: 4/3.
  - n=9: 11/8; n=10: 7/5; n=11: 10/7; n=12: 56/39. n=12 took 12h51m.
  - So ATSP exceeds 4/3 already at n=9.
- [VGBMG] gives heuristic lower bounds for 16 ≤ n ≤ 22 (e.g. 3/2 for n ≥ 18).
- Only tangentially relevant here.

**Graph-TSP:** I found no exhaustive small-n exact gap computation specific to graph-TSP (**search negative, not proof of absence**).

---

## 6. Implications for the counterexample search

1. No metric counterexample has n ≤ 16. No counterexample whose optimal SEP vertex is half-integral has n ≤ 18. The worst
   cases found are far below 4/3: 27/22 ≈ 1.227 at n=16 and 26/21 ≈ 1.238 at n=18.
2. Up to these n, the maximum is *uniquely* attained by x(a,b,c) (n+3 support edges). In every computed range, gap
   decreases with support size ([VVBM] Fig. 5, n ≤ 12). The supremum of this family is exactly 4/3, approached from below.
   A counterexample must therefore be a structurally different vertex:
   - support size above n+6 (modulo the A_6 caveat in section 5);
   - non-half-integral if n ≤ 18;
   - n ≥ 17.
3. Method note for our exact gate: gap+(x) (CHP's LP: metric c, c(tour) ≥ 1, minimise cx; no complementary slackness) gives
   the correct alpha_n when maximised over all vertices. A single vertex's gap+ can exceed its strict Gap(x), so any
   claimed violation must be certified with c for which x is actually SEP-optimal. Equivalently, compute SEP(c) exactly
   and use TSP(c)/SEP(c).
4. CHP publish no per-vertex gap values or second-best vertices. Those would have to be recomputed from bonndata if needed.
