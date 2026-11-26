# 4/3 conjecture (metric TSP, subtour LP / SEP): origin, status, upper bounds, lower-bound families, composition operations

Compiled 2026-11-26. Every item is tagged:
- **[V]** checked against the paper's own text (PDF text extraction or arXiv abstract/HTML);
- **[V-calc]** checked by our own exact computation (Held-Karp DP with rational arithmetic; script in the session scratchpad, not in the repo);
- **[D]** derived here, with a proof sketch, and not found stated in a paper;
- **UNVERIFIED**: taken from memory or a secondary source.

Notation:
- SEP polytope S^n = {x : x(δ(v)) = 2, x(δ(S)) ≥ 2, 0 ≤ x ≤ 1}.
- T^n is the dominant of the convex hull of tours. Here a tour is a connected Eulerian spanning multigraph, i.e. a Hamiltonian walk.
- Gap(x) = sup{TSP(c)/SEP(c) : c metric, x optimal for c}.
- Gap+(x) = sup{TSP(c)/(c·x) : c metric}. This is the quantity that matters (see 1.4).

---------------------------------------------------------------------------------------------------

## 1. Origin and status

### 1.1 Origin
- **[V] Goemans, "Worst-case comparison of valid inequalities for the TSP", Math. Prog. 69 (1995) 335–349.**
  - Wolsey [1980] and Shmoys–Williamson [1990] showed that Min{cx : x ∈ GTSP} / Min{cx : x ∈ SP} ≤ 3/2 for any nonnegative c. Here SP is the subtour polyhedron without degree constraints and GTSP is the graphical TSP polyhedron.
  - Conjecture 1 states that this ratio is ≤ 4/3. Goemans writes that "Instances are known which achieve a bound of 4/3."
  - By his Theorem 3, Conjecture 1 is equivalent to: *every facet-defining inequality of GTSP has strength ≤ 4/3 w.r.t. SP*. The strength of a·x ≥ b is b / min{a·x : x ∈ SP}.
  - Table 1 (strengths):

    | Class | Strength |
    |---|---|
    | comb with t teeth | (3t+1)/(3t); 10/9 in general |
    | clique tree with h handles, t teeth | (3t+2h−1)/(3t+h−1); 8/7 in general |
    | path configuration with k paths | (k+1)/k; **4/3** in general |
    | crown | 11/10 |
    | hypohamiltonian | ≤ 11/10 |

  - **Theorem 6** gives the strength of a k-path inequality as (1+Σ r_i)/Σ r_i, with r_i = (n_i+1)/(n_i−1). It is ≤ (k+1)/k ≤ 4/3. With k = 3 and n_i → ∞ the strength tends to 4/3.
  - Using "the cost function = LHS of a p-regular 3-path inequality with p large" (Fig. 2: shortest-path costs in a weighted 3-path graph, rhs 4p+2) is exactly the 4/3 lower-bound family. This is the same structure as x_{i,j,k} in §2.
  - Section 6: Goemans believes the worst-case ratios are unchanged when the degree constraints are added and costs are restricted to metric ones. For SP vs the subtour polytope this is Cunningham's observation: for metric (shortest-path) costs, the optimum over SP equals the optimum over the subtour polytope.
- **[V] Hougardy (ORL 2014)**: the conjecture "seems to be mentioned for the first [time] in 1990 [Williamson's thesis, p. 35] but according to [Goemans] it was already well known several years before."
- **[V] Wolsey 1980**, "Heuristic analysis, linear programming and branch and bound", Math. Prog. Study 13 / Combinatorial Optimization II, 121–134: the 3/2 bound. **Shmoys–Williamson**, "Analyzing the Held-Karp TSP bound: a monotonicity property with application", IPL 35 (1990). Both are cited for 3/2 in Goemans and in Villa et al. The bound is the polyhedral Christofides argument: x ∈ SEP is a convex combination of spanning trees (1-trees), and x/2 dominates the T-join polyhedron for any even T.

### 1.2 Equivalent reformulations
- **[V] Goemans / Carr–Vempala (stated as Theorem 1 in Boyd–Sebő 2021).** For ρ ≥ 1 the following are equivalent:
  1. OPT(c) ≤ ρ·LP(c) for every metric c;
  2. ρx ∈ T^n for every x ∈ S^n;
  3. ρx ∈ T^n for every *vertex* x of S^n.

  So the 4/3 conjecture is equivalent to (4/3)·S^n ⊆ T^n.
- **[V] Villa et al. LP for Gap+ (inherited from Benoit–Boyd's OPT(x)).**
  - 1/Gap+(x) = min{c·x : c metric (c_ik + c_jk ≥ c_ij), c(t) ≥ 1 for every tour t, c ≥ 0}.
  - Its dual (their Lemma 4) is max Σ_w μ_w over Hamiltonian walks w *on the support G_x*, each with multiplicities ≤ 2, subject to Σ_w w_e μ_w ≤ x_e for e ∈ E_x. Hence Gap+(x) = min{ρ : ρx ≥ a convex combination of Hamiltonian walks in G_x}.
  - Cook–Hougardy–Petrich use the same LP, with cutting planes over tours.
- **[V] Fundamental classes.** A class F is fundamental if proving ρx ∈ T^n for every x ∈ F implies the general bound ρ. The concept is due to Carr–Ravi (1998) for 2EC. Known fundamental classes:
  - **Boyd–Carr points** [Boyd–Carr 2011]: cubic support, exactly one 1-edge at each node, and the fractional edges form disjoint 4-cycles.
  - **Carr–Vempala points** [Carr–Vempala 2004]: cubic support, one 1-edge per node, and the fractional edges form a Hamiltonian cycle.
  - The 3-edge-connected members of each class are also fundamental.
  - **θ-cyclic points** (Haddadan–Newman): subcubic support, a 1-edge at every node, values in {0, θ, 1−θ, 1}.
  - **2/k-uniform points**, for all k ≥ 3.

  Caveat [V]: the map from general vertices to Boyd–Carr points does not preserve denominators. Half-integer vertices become points with values in {0, 1/4, 1/2, 3/4, 1}.

### 1.3 Current best upper bound on the gap
- **[V] Karlin–Klein–Oveis Gharan**, "A (Slightly) Improved Bound on the Integrality Gap of the Subtour LP for TSP", arXiv 2105.10043 (v3 Apr 2022; FOCS 2022). The abstract reads: "for some ε > 10^{-36} and any metric TSP instance, the max entropy algorithm returns a solution of expected cost at most 3/2 − ε times the cost of the optimal solution to the subtour elimination LP. This implies that the integrality gap of the subtour LP is at most 3/2 − ε." The same holds for 2ECM (2-edge-connected multigraph).
  - Their STOC'21 approximation paper alone did *not* bound the gap below 3/2.
- **[V] Gurvits–Klein–Leake** (ICALP 2024, arXiv 2311.09072): the max-entropy approximation factor is 3/2 − 2.18·10^{-34} (Cor. 4.6), improved from 3/2 − 4.11·10^{-36}. These are stated as **approximation** factors. Whether this also improves the LP-gap ε is UNVERIFIED; the abstract says nothing about the subtour LP.
- **Half-integral case** (gap / approximation relative to the LP):
  - [V] KKO STOC 2020: 1.49993.
  - [V, via citations] Gupta–Lee–Li–Mucha–Newman–Sarkar, Math. Prog. 206 (2024), matroid-based rounding. The value 1.4983 is UNVERIFIED.
  - [V] Klein–Taziki, "Dual charging for half-integral TSP", APPROX 2025, arXiv 2507.17999: the max entropy algorithm is a **1.49776** approximation for half-integral TSP. They also give 1.4671 for half-integral points with no proper min cuts and even n.

### 1.4 Special classes where 4/3 (or better) is proven
- **[V] Boyd–Carr (Disc. Opt. 2011)**: triangle points, i.e. half-integer points whose ½-edges form disjoint triangles, satisfy (4/3)x ∈ T. This class contains the extremal F3 family below.
- **[V] Villa–Vercesi–Barta–Mastrolilli**, arXiv 2507.07003 (v1 Jul 2025, v3 Oct 2026; IPCO 2026, LNCS pp. 128–143). Gap(x) ≤ 4/3 for every vertex with **|E_x| ≤ n+6**, i.e. the families F3, F4, F5, F6 (Theorem 5). The proof is computer-aided; details in §3.2.
- **[V] Jin–Klein–Williamson** (Math. Prog. 2025): 4/3 for half-integral *cycle cut* instances, where every non-singleton tight set is a union of two tight sets. arXiv 2607.01536 (2026) shows max-entropy itself is 10/7 on that class; this is not a gap result.
- **[V] Boyd–Sebő** (Math. Prog. 186 (2021) 289–307): (10/7)x ∈ T for *square points*, i.e. half-integer points whose ½-edges form disjoint 4-cycles. This includes half-integer Boyd–Carr points. Their 3-edge-connected Hamiltonian cubic case gives 9/7.
- **Graph-TSP.**
  - [V] cubic graphs: 4/3 (Boyd–Sitters–van der Ster–Stougie 2011).
  - [V] Mömke–Svensson: 4/3 for graph-TSP with half-integral solutions or subcubic/claw-free graphs.
  - [V] Sebő–Vygen: 7/5 = 1.4 for graph-TSP in general.

### 1.5 2025–2026 news (no proof and no counterexample found)
- **[V] Cook–Hougardy–Petrich**, "Extending Exact Integrality Gap Computations for the Metric TSP", arXiv 2603.12995 (v1 13 Mar 2026 … v5 8 Sep 2026). Data: bonndata doi 10.60507/FK2/JK95PC.
  - Exact enumeration of all SEP vertices for **n ≤ 16**, and of half-integral vertices for **n ≤ 18**. Earlier abstract versions say 14 and 17.
  - The published Boyd–Elliott-Magwood vertex lists are **incomplete**: 1 vertex is missing for n = 11 and 22 for n = 12.
  - "The integrality gap up to n=16 is still uniquely attained at the extreme points conjectured by Benoit and Boyd". The same holds for half-integral vertices up to n = 18.
  - Table 4 (max gap per n): see §2.3.
- **[V] Villa et al.** (above) state a **Few Edges Hypothesis**: for every n, the maximum gap over the vertices of S^n is attained at a vertex with the minimum number of support edges, n+3. Together with their theorem, this would imply 4/3.
  - Evidence: for n ≤ 12, the gap is anti-correlated with |E_x| (their Fig. 5, n = 10 and 11 shown).
  - Every donut instance (§2.4) is dominated by an F3 instance with the same n.
- [V] Klein–Taziki 2025 (1.49776 for half-integral), Vygen 2026 (ATSP, §4).
- [V] Sosso–Bernardelli–Gualandi, "The Cloven Traveling Salesman", arXiv 2511.05045 (v2 Jun 2026): exact ATSP gap of half-integer vertices for n = 10, 11, 12. The numbers are not checked here.
- **Consequence for the search** (combining the above):
  - A counterexample needs **n ≥ 17**, or n ≥ 19 if it is half-integral.
  - Its support needs **|E_x| ≥ n+7**.
  - It must lie outside every special class in 1.4.

---------------------------------------------------------------------------------------------------

## 2. Explicit lower-bound families

### 2.1 The F3 / "two ½-triangles + three 1-paths" vertex x_{i,j,k} (Benoit–Boyd)
- **[V]** Definition, from Zhong (arXiv 2102.04765, DAM 365 (2025) 109–129), Sec. 5.1:
  - Nodes X_0..X_{i+1}, Y_0..Y_{j+1}, Z_0..Z_{k+1}, so **n = i+j+k+6**. Here i, j, k are the numbers of internal nodes on the three 1-paths.
  - x = 1 on the path edges X_rX_{r+1}, Y_sY_{s+1}, Z_tZ_{t+1}.
  - x = ½ on the two triangles {X_0, Y_0, Z_0} and {X_{i+1}, Y_{j+1}, Z_{k+1}}. All other edges are 0.
  - Support size is n+3, the minimum possible for a fractional vertex (Villa Lemma 1).
  - [V] Villa et al.: F3 consists *exactly* of these vertices. Its sole ancestor is the n = 6 prism.
- **Benoit–Boyd metric** [V, Zhong Sec. 7; distances "the same as … the Metric TSP instances Benoit and Boyd described"]. Write p_X = i+1, p_Y = j+1, p_Z = k+1 (edges per path). The cost is the shortest-path closure of:
  - path edge on path P: 1/p_P, so each path has total length 1;
  - triangle edge between the ends of paths P and Q: 1/p_P + 1/p_Q.
- **Gap formula** [V Zhong Lemma 6.2 + Remark 6.3 citing Benoit–Boyd Thm 4.1; V-calc for (0,0,0), (1,0,0), (1,1,0), (1,1,1), (2,2,1)]. With S = 1/p_X + 1/p_Y + 1/p_Z:
  - LP = c·x = 3 + 2S
  - OPT = 4 + 2S
  - **Gap = (4+2S)/(3+2S) = 1 + 1/(3 + 2S).**

  Our computations: (0,0,0) → 10/9 (LP 9, OPT 10); (1,0,0) → 9/8; (1,1,0) → 8/7; (1,1,1) → 7/6; (2,2,1) → 19/16 (LP 16/3, OPT 19/3).
  - Zhong also proves that this is the **maximum Gap over all metrics for x_{i,j,k}** (Lemma 6.2: an explicit convex combination of pseudo-tours shows (1 + 1/(3+2S))·x ∈ T).
- **Best split for a given n** [V Zhong Thm 6.4, by Jensen/Karamata]: balance the paths.
  - n ≡ 0 (mod 3): Gap = 1 + 1/(3 + 18/(n−3)) = **(4n+6)/(3n+9) = 4/3 − 2/(n+3)**.
  - n ≡ 1 (mod 3): Gap = 1 + 1/(3 + 2(6/(n−4) + 3/(n−1))).
  - n ≡ 2 (mod 3): Gap = 1 + 1/(3 + 2(3/(n−5) + 6/(n−2))).
- **[V] Benoit–Boyd Conjecture 4.1** (MOR 33 (2008) 921–931): the max gap over all metric instances on n nodes equals this formula. Status:
  - proved for n ≤ 10 by Benoit–Boyd;
  - n = 11, 12 by Boyd–Elliott-Magwood (RIMS B23, 2010);
  - **n ≤ 16 (uniquely attained) by Cook–Hougardy–Petrich 2026**, and for half-integral vertices up to n ≤ 18.
  - Zhong Thm 1.3: the conjecture would follow if the max-gap vertices are always "two ½-triangles + 0/1 elsewhere" (his Conjecture 1.2).
- **This is the family with the highest known gap at every n.** Convergence is Θ(1/n): the deficit is 2/(n+3) at n ≡ 0 (mod 3).

### 2.2 Graphic version of the same x (Williamson 1990; standard graph-TSP 4/3 example)
- Take n = 3m, three paths of m nodes each, and triangles on the two ends. The metric is the graph distance in the support (all support edges have cost 1). Then LP = n.
- [V-calc] OPT is 10 at n = 9 and 14 at n = 12. These fit OPT = 4m − 2, giving **Gap = (4n−6)/(3n) = 4/3 − 2/n**. The general OPT = 4m − 2 is the standard claim (UNVERIFIED in the original text).
- This family is strictly worse than the Benoit–Boyd metric. Its gap at n equals the Benoit–Boyd gap at n−3. For example, at n = 6 the graphic prism has gap 1 (it is Hamiltonian), whereas Benoit–Boyd gives 10/9.

### 2.3 Max gap by n (Cook–Hougardy–Petrich Table 4) [V]; all agree with the 2.1 formula [V-calc spot checks]

| n | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 | 16 | 17 (½-int) | 18 (½-int) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| gap | 10/9 | 9/8 | 8/7 | 7/6 | 20/17 | 19/16 | 6/5 | 35/29 | 17/14 | 11/9 | 27/22 | 53/43 | 26/21 |

### 2.4 Other families converging to 4/3 (all slower, or no faster)
- **[V] Boyd–Sebő k-donut** (square points, *not* in any F_k with constant k).
  - k ½-squares in cyclic order, joined by 1-paths of length k, so n = k² + 3k.
  - Costs: 1 on support edges, except the opposite pair of ½-edges in each square (one inside, one outside the donut), which costs k. Other pairs take the metric closure.
  - OPT = 4k² − 2k + 2 and LP ≤ 3k² + k, so the ratio is ≥ (4k²−2k+2)/(3k²+k). The deficit is ≈ 10/(9k) ≈ 10/(9√n), so convergence is Θ(1/√n).
- **[V] Hougardy 2014 (Euclidean)**: G(n,d), 3n points (i, j·d) on 3 parallel lines.
  - For d = ω(1) and d = o(n) the ratio → 4/3.
  - Exactly, for even n ≥ 17: ratio(G(n, √(n−1))) = (4n − 4 + 2√(n−1)) / (3n − 4 + 3√(n−1) + √n). Convergence is Θ(1/√n).
  - Villa: this family lies in F3.
- **[V] Hougardy–Zhong 2021 "tetrahedron" Euclidean instances** (Math. Prog. Comp. 13): the gap → 4/3, they are in F6 (Villa), and they are very hard for Concorde. Their exact rate is UNVERIFIED.
- **[V] Zhong (DAM 2025):**
  - generic Euclidean construction: subdivide the edges of an embedded 2-edge-connected graph G, giving ratio → (c(E(G)) + c(J))/c(E(G)), with J a min T-join on the odd nodes;
  - rectilinear maximizers for n ≤ 10 (ratios 18/17, 13/12, 34/31, 31/28, 28/25);
  - an R³ ℓ1 instance I³_{i,j,k} that reaches the metric bound 1 + 1/(3+2S).
- **[V] Vercesi–Gualandi–Mastrolilli–Gambardella** (Math. Prog. Comp. 15 (2023) 389–416): IH-OPT branch-and-cut for the worst metric c given x; Hard-TSPLIB (41 instances). No gap > 4/3 found. TSPLIB maximum: ts225, 1.095.
- [V] Goemans' p-regular 3-path inequality cost, described in 1.1.

---------------------------------------------------------------------------------------------------

## 3. Operations on SEP vertices and how the gap behaves

### 3.1 Vertex-generating operations (Boyd & Elliott-Magwood, RIMS Kôkyûroku Bessatsu B23 (2010) 33–47) [V]
- **Contraction of a tight set**: x↓S puts the edge weight x(E(u:S)) on the edge uv, where v is the new node.
- **Thm 2.8 (unsplit)**: if x_uv = 1 and some w has x_uw, x_vw > 0, then x↓{u,v} is a vertex of S^{n−1}.
- **Thm 2.9 (edge-splitting)**: let zw ∈ E_x. Partition δ(z) \ zw into E1, E2 with x(E1), x(E2) ≤ 1. Replace z by two adjacent nodes u, v with:
  - x_uv = 1;
  - x_uw = 1 − x(E1) and x_vw = 1 − x(E2);
  - u takes the E1 edges and v takes the E2 edges.

  A vertex maps to a vertex of S^{n+1}. This generalizes a result of Cunningham. Over 85% of the vertices for 7 ≤ n ≤ 12 arise this way.
- **Thm 2.10 (Benoit–Boyd; the "bb-move")**: subdividing a 1-edge preserves vertexhood, in both directions.
- **Thms 2.12/2.13**: a tight odd cycle with all its δ-edges < 1 can be shrunk to a vertex. Conversely, a vertex can be expanded into an odd k-cycle under an inequality on a partition of δ(v).
- **Cor 2.14**: every vertex with a tight 3-set comes from S^{n−1} or S^{n−2}.
- Structural facts:
  - |E_x| ≤ 2n − 3 (Boyd–Pulleyblank / Goemans; refined to |E(G_x[U])| ≤ 2|U| − 3 − b(U));
  - there are at least three 1-edges, and in fact at least three 1-paths;
  - G_x is 2-vertex-connected and 1-block-tough.
- Cook–Hougardy–Petrich reuse the edge-splitting step in their enumeration.

### 3.2 Gap monotonicity under these operations
- **[V] Villa et al. Lemma 3**: the bb-move is Gap+-nondecreasing, Gap+(bb(x)) ≥ Gap+(x). Proof: put the new node at distance 0 from an endpoint.
- **[V] Villa et al. Thm 4 / Lemma 5 (Gap-Bounding algorithm).** From an optimal dual (packing of walks) μ0 for an ancestor x0, take the max over 1-edges e of
  C(x0, e) = 2·Σ_{w ∌ e} μ_w + Σ_{w uses e once} μ_w + 2·Σ_{w uses e twice} μ_w.

  This gives Gap(x') ≤ C*(x0)·Gap+(x0) for *every* successor x' of x0, i.e. for 1-paths of any lengths. Applied to the finite ancestor sets A_k (k+3 ≤ n ≤ 2k, no degree-2 nodes) for k ≤ 6, it gives 4/3. Extending this to k = 7 needs A7, i.e. all vertices up to n = 14 with n+7 edges. These now exist via Cook–Hougardy–Petrich.
- **[D] General contraction monotonicity.** Let S be a tight set of x ∈ S^n, so x(δ(S)) = 2. Then **Gap+(x) ≥ max(Gap+(x↓S), Gap+(x↓S̄))**.
  - Proof sketch: take a metric c' that is near-optimal for x↓S, and place all nodes of S at the location of the contracted node (distance 0 within S; add ε to all distances if a strict metric is wanted).
  - Then c·x = c'·(x↓S), since the edges inside S cost 0 and the edges from u to S merge into one edge of weight x(E(u:S)).
  - TSP(c) = TSP(c'): visit the co-located S in one block for ≤, and shortcut for ≥.
  - Edge-splitting (3.1), the bb-move and odd-cycle expansion are all inverses of contracting a tight set ({u,v} or the cycle). So **all the generating operations in 3.1 are Gap+-nondecreasing**. In particular, gluing two instances along a tight cut never gives a smaller Gap+ than either part.
- **[D] Quasi-convexity**: Gap+(Σλ_i x_i) ≤ max_i Gap+(x_i), because T^n is convex. So the sup is attained at vertices, consistent with Theorem 1 (iii).
- **[V] The open direction (Haddadan–Newman, arXiv 1907.02120, §1.3).** Is the gap of a glued instance ≤ the max of its parts?
  - Gluing over proper tight 3-edge cuts was introduced by **Cornuéjols–Naddef–Pulleyblank (1985)** for Hamilton cycles. Fully reducible graph classes give polynomial TSP, e.g. Halin graphs.
  - With 3 cut edges and simple cycles there are only 3 patterns ({a,b}, {a,c}, {b,c}) at the pseudovertex. Equal pattern frequencies on both sides let the two convex combinations be glued. This works for Hamilton cycles and for **2EC subgraphs** (Carr–Ravi 1998, Boyd–Legault 2017, Legault 2017).
  - But "**it appears such a reduction is not known for TSP tours**". Edges may be doubled, which gives 13 even-degree patterns at a 3-cut node. Glued tours may also be disconnected.
  - Haddadan–Newman glue only special convex combinations over "critical" tight 3-cuts, for θ-cyclic points. This gives 3/2 − θ/10 on the 1-edges; for 2/3-uniform points 17/12 in general and 87/68 if G_x is Hamiltonian.
  - **No theorem found stating that composition or gluing cannot increase the metric-TSP gap.** Only the lower-bound direction ([D] above) holds in general.
- **[V] Carr–Ravi / Boyd–Carr / Carr–Vempala gadgets.** These are vertex-replacement reductions to cubic "fundamental" points: they split high-degree nodes into gadgets with 1-edges, so that ρ for the fundamental class implies ρ in general. The exact gadgets were not checked (UNVERIFIED). Carr–Ravi proved (4/3)x ≥ a convex combination of 2EC multigraphs for degree-tight half-integer x (V via Boyd–Legault).
- **[V] Cunningham / Goemans–Bertsimas (parsimonious property)**: for metric c, dropping the degree constraints (the 2EC LP) leaves the SEP optimum unchanged.
- **[V] Schalekamp–Williamson–van Zuylen**, proof of the Boyd–Carr conjecture: uses a cubic gadget replacement of cut paths.

---------------------------------------------------------------------------------------------------

## 4. Related relaxations: tight / best-known families

| Problem / relaxation | Lower bound (family) | Best upper bound | Tag |
|---|---|---|---|
| metric TSP vs SEP | 4/3 (F3 family, §2) | 3/2 − 10^{-36} (KKO 2022) | V |
| graph-TSP vs SEP | 4/3 (graphic F3, (4n−6)/(3n)) | 7/5 (Sebő–Vygen) | V (formula V-calc n = 9, 12) |
| 2ECM (multi-subgraph) LP (= SEP for metric c) | **6/5** (Alexander–Boyd–Elliott-Magwood 2006, half-triangle gadget repeated k times); conjectured 6/5 | 3/2 − ε (KKO) | V |
| 2ECM, half-triangle points | 6/5 tight (Boyd–Legault, SIDMA 2017) | — | V |
| 2ECM, half-integer points | — | 4/3 (Carr–Ravi 1998) | V |
| 2ECM, unweighted | 8/7 | 4/3 | V (Boyd–Legault intro) |
| 2ECM, square points | — | 9/7 (Haddadan–Newman) | V |
| 1-2 TSP vs SEP | 10/9 | 5/4 | V (Hougardy intro) |
| Euclidean TSP vs SEP | 4/3 (Hougardy 2014) | 3/2 − ε | V |
| integer 2-matching vs SEP (Boyd–Carr conj.) | 10/9 (tight example, Fig. 1 of SWvZ) | **10/9** (Schalekamp–Williamson–van Zuylen, MOR 2014) | V |
| s-t path TSP vs path LP | 3/2 (standard example) | 1.5273 (Zhong 2020, arXiv 2004.07217), improving Traub–Vygen 1.5284 and Sebő–van Zuylen 1.5294 | V via abstracts. Graph s-t path: exactly 3/2 (Sebő–Vygen). |
| ATSP vs Held-Karp LP | **2** (Charikar–Goemans–Karloff, MOR 2006; refutes a 4/3 conjecture for ATSP) | < 15: (9+α), α > 3+2√2, ≈ 14.83; "< 14.7" with the Traub–Vygen 2025 exercises (Vygen, arXiv 2603.14334, 2026). Earlier: 506 → 22 (Traub–Vygen 2020/22) → 17 (Traub–Vygen book 2025). | V |

- [V] Exact small-n 2ECM gaps: computed for all n ≤ 10, and for half-integer points up to n = 14 (Alexander–Boyd–Elliott-Magwood). The maximum is always attained at a half-triangle solution.
- [V] Max-gap conjectures about half-integrality:
  - **Boyd–Sebő Conj. 3** (weak form of SWvZ): the gap is attained on ½-integer vertices.
  - **SWvZ's own Conjecture 2**: the gap is attained for a fractional-2-matching cost.
  - Villa et al. paraphrase SWvZ as "max gap attained on half-integer instances".

---------------------------------------------------------------------------------------------------

## 5. Takeaways for the counterexample search
1. **Where a counterexample cannot be.**
   - The gap is ≤ 4/3 for n ≤ 16 (all vertices) and n ≤ 18 (half-integral). At each such n it is uniquely maximized by the balanced Benoit–Boyd x_{i,j,k}.
   - The gap is also ≤ 4/3 for every vertex with ≤ n+6 support edges, for triangle points, and for cycle-cut half-integral points.
   - So a counterexample needs n ≥ 17, |E_x| ≥ n+7, and a non-triangle, non-cycle-cut structure.
2. **What to beat.** For a given n the target is the formula 1 + 1/(3 + 2S), not 4/3. Any instance above that formula at some n ≥ 17 already refutes Benoit–Boyd's Conjecture 4.1, which is a stronger and n-dependent statement.
3. **Composition.**
   - Contracting tight sets, bb-moves and edge-splits never decrease Gap+ [V for the bb-move; D in general].
   - No theorem bounds the gap of a tight-3-cut gluing by the max of its parts for TSP tours. Haddadan–Newman explicitly say this is open.
   - Gluing is therefore a legitimate, unexplored way the gap could grow beyond either part. The Villa et al. evidence that more support edges lower the gap (n ≤ 12) argues against it.
4. **Usable LP for Gap+(x)**: max-packing of Hamiltonian walks (multiplicity ≤ 2) inside G_x under capacities x (Villa Lemma 4). The C*(x0) bound of the GB algorithm bounds Gap over all 1-path lengths at once.

## Sources (read)
- Goemans 1995 PDF: math.mit.edu/~goemans/PAPERS/Goemans-1995-WorstCaseComparisonOfValidInequalitiesForTheTSP.pdf
- KKO gap: arxiv.org/abs/2105.10043. Gurvits–Klein–Leake: arxiv.org/abs/2311.09072. Klein–Taziki: arxiv.org/abs/2507.17999
- Villa et al.: arxiv.org/abs/2507.07003 (v2 PDF read in full)
- Cook–Hougardy–Petrich: arxiv.org/abs/2603.12995 (HTML)
- Zhong: arxiv.org/abs/2102.04765 (PDF read)
- Hougardy 2014: arxiv.org/abs/1402.5904
- Boyd–Sebő: arxiv.org/abs/1705.02385
- Boyd–Elliott-Magwood: kurims.kyoto-u.ac.jp/~kenkyubu/bessatsu/open/B23/pdf/B23_002.pdf
- Haddadan–Newman: arxiv.org/abs/1907.02120
- Boyd–Legault: arxiv.org/abs/1512.08070
- SWvZ: arxiv.org/abs/1107.1628
- Vercesi et al.: arxiv.org/abs/2109.02454
- Vygen ATSP: arxiv.org/abs/2603.14334
- Sosso et al.: arxiv.org/abs/2511.05045
- Not read directly (cited via the above): Benoit–Boyd 2008 (MOR), Carr–Ravi 1998, Carr–Vempala 2004, Boyd–Carr 2011, Cornuéjols–Naddef–Pulleyblank 1985, Wolsey 1980, Shmoys–Williamson 1990, Charikar–Goemans–Karloff 2006 (abstract only).
