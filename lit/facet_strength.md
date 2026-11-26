# Facet strength (Goemans 1995) and the classes it misses

Compiled 2026-11-26. Each claim is tagged:
- **[VERIFIED]**: read in the primary source (page images of the PDF).
- **[DERIVED]**: our own proof or computation, written out here. Not in the literature as far as we found.
- **[NUMERIC]**: our LP or brute-force computation on small instances.
- **[UNVERIFIED]**: from memory or secondary snippets only.

Scratch scripts (`strength.py`, `ladder_gen.py`, `star_test.py`, `misc_test.py`) were in the session scratchpad and may be gone. The core routine is in Section 7.

---

## 0. Strength: definition and how to compute it [VERIFIED, Goemans 1995]

Source: M.X. Goemans, "Worst-case comparison of valid inequalities for the TSP", *Math. Prog.* 69 (1995) 335–349.
PDF: https://math.mit.edu/~goemans/PAPERS/Goemans-1995-WorstCaseComparisonOfValidInequalitiesForTheTSP.pdf (scanned; read as page images).

- SP = {x ≥ 0 : x(δ(S)) ≥ 2 for all S ⊂ V}. This is the subtour polyhedron, with no degree equations. GTSP is the graphical TSP polyhedron (Eulerian multigraphs), which is full-dimensional.
- **Theorem 3.** Let Q = {x : a_i x ≥ b_i}, with a_i ≥ 0 and b_i ≥ 0, be a polyhedron of blocking type, and P a relaxation of Q. Then t(P,Q) = max_i b_i / d_i, where d_i = min{a_i x : x ∈ P}.
- **Strength** of ax ≥ b with respect to P is b / min{ax : x ∈ P}. So t(SP, GTSP), the integrality gap over all nonnegative costs, equals the maximum strength of a facet of GTSP. Conjecture 1 (4/3) is equivalent to "every GTSP facet has strength ≤ 4/3".
- min{ax : x ∈ SP} = max 2Σ_S y_S subject to Σ_{S: e ∈ δ(S)} y_S ≤ a_e and y ≥ 0. Any feasible dual y gives an upper bound b/(2Σy) on the strength.
- Converting an STSP facet: put it in **tight triangular (TT) form**. Naddef–Rinaldi: every nontrivial TT facet of STSP is a GTSP facet. TT means (1) a ≥ 0 and a_ij + a_jk ≥ a_ik, and (2) for every j there exist i, k ≠ j with a_ij + a_jk = a_ik.
- For a TT inequality, the minimum over SP equals the minimum over the subtour *polytope* (with degree = 2), by Cunningham's parsimonious property (cited by Goemans). In practice, solve the ordinary subtour LP with degree equations.

**Practical notes [DERIVED]**
- Any STSP-valid ax ≥ b with *metric* a ≥ 0 is GTSP-valid, because shortcutting an Eulerian multigraph to a tour does not increase the a-cost.
- To tighten an STSP inequality, add λ_v·(x(δ(v)) = 2) to each vertex v, with λ_v = −½ · min_{i,k ≠ v, i ≠ k} (a_iv + a_vk − a_ik). Then a'_ij = a_ij + λ_i + λ_j and b' = b + 2Σλ_v. This is exact in one pass, because λ_v shifts only the slacks at v.
- Adding a positive multiple of x(δ(v)) ≥ 2 to a GTSP-valid inequality can only *lower* its strength, since (b+2λ)/(d+2λ) ≤ b/d. So the TT form is the right representation to measure.

---

## 1. Goemans' Table 1: the classes he analysed [VERIFIED, p. 337]

| Class | Parameters | Strength | Ref. in paper |
|---|---|---|---|
| Comb | t teeth | (3t+1)/(3t) | Cor. 5 |
| Comb | general (t=3) | **10/9** | Cor. 5 |
| Clique tree | h handles, t teeth | ≤ (3t+2h−1)/(3t+h−1) | Thm 4 |
| Clique tree | h handles | ≤ (8h+2)/(7h+2) | Cor. 5 |
| Clique tree | general | **8/7** | Cor. 5 |
| Path configuration | k paths | (k+1)/k as a bound; exact value (1+Σr_i)/Σr_i | Thm 6 |
| Path configuration | general | **4/3** (supremum, k=3, n_i → ∞) | Thm 6 |
| Crown | parameter k (n=4k) | (6k(k−1)−1)/(6k(k−1)−k) | Thm 7 |
| Crown | general (k=2) | **11/10** | Thm 7 |
| Hypohamiltonian | on k vertices | ≤ (k+1)/k | Thm 8 |
| Hypohamiltonian | general (Petersen) | **11/10** | Thm 8 |

Also verified in the text:
- **Exact clique-tree strength** (Remark, p. 343, using Boyd–Pulleyblank): (3t+2h−1)/(3t+2h−2−npt), where npt is the number of nonpendant teeth (teeth meeting more than one handle).
- **Planted clique trees** (Sec. 4.5, Naddef–Rinaldi [23]): strength ≤ (4t+2h)/(4t+h−1) ≤ (10h+4)/(9h+3). This is ≤ 8/7 for h ≥ 2. For h = 1 the class is the 3-regular 3-path inequality, with strength **7/6**.
- Classes Goemans **mentions but does not analyse** (p. 338): path-tree inequalities [Naddef–Rinaldi 1991], **binested** [Naddef 1992], and **rank** inequalities [Grötschel 1980].
- He never mentions star, bipartition, ladder, chain, hypotraceable or (since they came later) domino-parity inequalities.
- Sec. 5: "to close more than 43% of the duality gap, one must use the path inequalities, or some class of inequalities which is not considered in this paper."
- Sec. 6: he states, without proof, that the worst-case values should be unchanged under degree constraints and metric costs.

### Definitions used by Goemans (GTSP / TT form) [VERIFIED]

**Clique tree** (p. 342). Handles H_1..H_h are pairwise disjoint and teeth T_1..T_t are pairwise disjoint. Each tooth has a vertex outside all handles. Each handle meets an odd number ≥ 3 of teeth. The handle–tooth intersection graph is a tree. Then
Σ_i x(δ(H_i)) + Σ_j x(δ(T_j)) ≥ 2Σ_j t_j + t + 1 = 3t + 2h − 1,
where t_j is the number of handles meeting T_j. A comb is the case h = 1.
Optimal dual: y = ½ on H_i ∩ T_j (when nonempty), on T_j, and on T_j − ∪H_i.

**k-path configuration** (pp. 343–344). Take odd k ≥ 3 and integers n_i ≥ 2. Partition V into A, Z and B^i_j for i = 1..k, j = 1..n_i (A or Z may be empty). Set B^i_0 = A and B^i_{n_i+1} = Z. The inequality is ax ≥ a_0, with a_0 = 1 + Σ_i (n_i+1)/(n_i−1) and

```
a_e = 1                                             e ∈ δ(A,Z)
    = |j−l| / (n_i−1)                               e ∈ δ(B^i_j, B^i_l),  0 < |j−l| ≤ n_i
    = 1/(n_h−1) + 1/(n_i−1) + |(j−1)/(n_h−1) − (l−1)/(n_i−1)|
                                                    e ∈ δ(B^h_j, B^i_l), h ≠ i, 1≤j≤n_h, 1≤l≤n_i
    = 0                                             otherwise
```

Strength = (1+Σr_i)/Σr_i with r_i = (n_i+1)/(n_i−1). The p-regular case n_i = p, scaled by (p−1), has rhs 4p+2 when k = 3 (Fig. 2). The 2-regular case is the comb.
Optimal dual: y = ½·1/(n_i−1) on each B^i_j and on ∪_j B^i_j.

**Crown** (pp. 345–346). Partition V into U_1..U_{4k}, k ≥ 2. Let ⟨i,j⟩ be the cyclic distance on {1..4k}. Then a_0 = 12k(k−1) − 2 and
a_e = 4k − 6 + ⟨i,j⟩ for e ∈ δ(U_i,U_j) with 1 ≤ ⟨i,j⟩ ≤ 2k−1;
a_e = 2k − 2 for diametral pairs e ∈ δ(U_i, U_{i+2k});
a_e = 0 inside each U_i.
Gutekunst–Williamson (arXiv:2012.12363, Thm 6.2) give the same crown strength as (3n²−12n−8)/(3n²−14n), with n = 4k.

**Hypohamiltonian** (p. 346). Partition V into V_1..V_k and let H be an edge-maximal hypohamiltonian graph on {1..k}. Then a_0 = k+1, a_e = 1 if (i,j) ∈ H, a_e = 2 if (i,j) ∉ H (i ≠ j), and 0 inside each V_i.

**Numeric sanity checks of our code against Goemans [NUMERIC]:** crown k=2 (n=8): tour min 22, SEP 20, strength 11/10 ✓. Petersen hypohamiltonian: tour min 11, SEP 10, strength 11/10 ✓ (so the Thm 8 bound is attained). 3-path with n_i = 5 (as a star, see below): 11/9 = 1 + 1/4.5 ✓.

**Circlet inequalities** (Gutekunst & Williamson, arXiv:2012.12363) [VERIFIED from the HTML version]. Take n ≡ 0 mod 4 and d = n/2. The TT form is f_i = d−2+i for odd length i, f_i = d−2+(d−i) for even length i, with rhs n²/2 − n − 2 (i is the cyclic edge length). min over SP = n(n−3)/2. Strength = (n²−2n−4)/(n²−3n) ≤ 11/10, with equality at n = 8.

---

## 2. STAR inequalities (Fleischmann 1988): definition and strength

### Definition [VERIFIED, Cook–Espinoza–Goycoolea, *Math. OR* 35 (2010) 479–493, §2.3, p. 481–482; PDF: https://math.uwaterloo.ca/~bico/papers/kp.pdf]

Handles H^1 ⊂ H^2 ⊂ … ⊂ H^h (proper subsets) and teeth T^1..T^t satisfy:
1. H^1 ⊂ H^2 ⊂ … ⊂ H^h (nested);
2. the teeth are pairwise disjoint;
3. H^1 ∩ T^j ≠ ∅ for every j;
4. T^j \ H^h ≠ ∅ for every j;
5. (H^{i+1} \ H^i) \ ∪_j T^j = ∅ for 1 ≤ i ≤ h−1. Every vertex strictly between two handles lies in a tooth.

**Interval.** For tooth T_j, an interval Î = {l, …, l+r} is a maximal set of consecutive handle indices whose handles all have the same intersection with T_j.

Take α ∈ ℕ^h and γ ∈ ℕ^t. The **interval property** requires γ_j ≥ Σ_{i∈Î} α_i for every interval Î of every tooth T_j. Then
**Σ_i α_i x(δ(H^i)) + Σ_j γ_j x(δ(T^j)) ≥ (t+1)·Σ_i α_i + 2·Σ_j γ_j**
is valid for STSP (Fleischmann).

- **PWB (path/wheelbarrow/bicycle)** is the special case where, for each tooth, all intervals have equal length and γ_j equals that length. PWB is Cornuéjols–Fonlupt–Naddef's class, proved facet-defining by Naddef–Rinaldi.
- The source does not state the parity of t. t must be odd ≥ 3: for h = 1 the inequality is a comb, and with even t it is invalid. **[UNVERIFIED that Fleischmann states it this way]**

**Coefficient of edge uv (for coding).** Give each vertex a *position* p(v) = Σ_{i : v ∉ H^i} α_i ∈ [0, A], where A = Σα_i. Vertices in H^1 have position 0 and vertices outside H^h have position A. Let τ(v) be the tooth containing v, if any. Then
a_uv = |p(u) − p(v)| + γ_{τ(u)}·[τ(u) ≠ τ(v)] + γ_{τ(v)}·[τ(u) ≠ τ(v)],
with γ_∅ := 0. This is a sum of cut semimetrics, so it is metric.
rhs = (t+1)A + 2Γ, where Γ = Σγ_j.

The form is already **TT** [DERIVED + NUMERIC: the tightening shift λ was 0 in every test]. Every vertex lies on a geodesic: its neighbouring levels inside its tooth, core vertices in H^1, or vertices outside H^h serve as witnesses.

### Strength of star inequalities [DERIVED + NUMERIC; no literature value found]

**Claim.** For every star inequality, min{ax : x ∈ SP} ≥ tA + 2Γ. Hence
**strength ≤ ((t+1)A + 2Γ)/(tA + 2Γ) = 1 + A/(tA + 2Γ) < 1 + 1/t ≤ 4/3.**

**Proof (window dual).** Fix tooth T_j. Its nonempty "levels" lie at positions 0 = p_0 < p_1 < … < p_m = A. Consecutive gaps are interval lengths, so each gap is ≤ γ_j.
- For θ ∈ [0, A + 2γ_j), let S_θ = {v ∈ T_j : p(v) ∈ (θ − 2γ_j, θ]}, with dual density ½ dθ. Every such S_θ is nonempty, because gaps ≤ γ_j < 2γ_j.
- An edge inside T_j with position difference d gets load ½·2·min(d, 2γ_j) ≤ d = a_e.
- A vertex of T_j lies in sets of total weight ½·2γ_j = γ_j. So an edge leaving T_j gets load ≤ γ_j (+ γ_k if it enters tooth T_k), which is ≤ a_e.
- Edges with neither end in a tooth get load 0.
- The total is 2Σy = Σ_j (A + 2γ_j) = tA + 2Γ. ∎

Equivalently, the interval property alone forces the same bound as PWB. Since γ_j ≥ A/m_j (m_j = number of intervals of tooth j), the strength is ≤ 1 + 1/(t + 2Σ_j 1/m_j). Its supremum is **4/3** (t = 3, m_j → ∞), the same as path inequalities. It is never attained.

**[NUMERIC] the bound is exact in every instance tried.** All instances had tour min = rhs (valid and tight), λ = 0 (TT), and SEP min = tA + 2Γ:

| α | tooth levels | n | rhs | SEP min | strength |
|---|---|---|---|---|---|
| (1,1) | {0,1,2},{0,1,2},{0,2} | 10 | 16 | 14 | 8/7 |
| (1,2) | 3×{0,1,2} | 9 | 24 | 21 | 8/7 |
| (1,2) | {0,1,2},{0,2},{0,2} | 8 | 28 | 25 | 1.12 |
| (3,1) | 3×{0,1,2} | 10 | 34 | 30 | 1.1333 |
| (1,1,1) | {0,1,3},{0,2,3},{0,1,2,3} | 10 | 22 | 19 | 22/19 |
| (2,1,2) | {0,1,2,3},{0,1,3},{0,2,3}, γ_2 += 1 | 10 | 38 | 33 | 38/33 |
| (1,1) | 5 teeth {0,1,2} | 15 | 22 | 20 | 11/10 |
| (1,1,1,1) | 3×{0..4} (= 3-path, n_i = 5) | 15 | 22 | 18 | 11/9 |

(Level ℓ means the vertex lies in H^{ℓ+1} \ H^ℓ; level h means outside H^h.) Exactness in general (a primal x attaining tA + 2Γ) is **not proved**.

**Hyperstars** (Fleischmann, unpublished, per Letchford's lecture notes): definition **[UNVERIFIED]**, not found.

---

## 3. LADDER inequalities (Boyd, Cunningham, Queyranne, Wang 1995)

### Definition [VERIFIED, "Ladders for travelling salesmen", *SIAM J. Optim.* 5 (1995) 408–420; preprint https://math.uwaterloo.ca/~whcunnin/ladder.pdf, §3 eq. (2)]

- Handles H_1, H_2 are disjoint.
- Teeth T_1..T_{t+m} are pairwise disjoint proper subsets, with t ≥ 2, m ≥ 0, and t+m even and ≥ 4.
- A tooth is *degenerate* if T_j \ (H_1 ∪ H_2) = ∅. T_1..T_t are nondegenerate and T_{t+1}..T_{t+m} are degenerate.
- T_1 meets only H_1 and T_2 meets only H_2 (these are the *pendent* teeth). Every T_k with k ≥ 3 meets both handles.
- d_j is the number of handles that T_j meets.

The inequality is in ≤ (E(S)) form:

```
Σ_{i=1,2} x(E(H_i)) + Σ_{j≤t} x(E(T_j)) + Σ_{j>t} 2x(E(T_j)) + x(E(T_1∩H_1 : T_2∩H_2))
   ≤ Σ|H_i| + t + m − 2 + Σ_{j≤t}(|T_j| − d_j − 1) + Σ_{j>t} 2(|T_j| − 2).
```

It is facet-inducing (primitive ladders: Prop. 4.2; general ladders via cloning in §5) and has Chvátal rank 2. Without the last LHS term it is a special bipartition inequality. The smallest ladder has 8 nodes.

### Cut (≥) form, for coding [DERIVED; checked NUMERICALLY]

Substitute x(E(S)) = |S| − ½x(δ(S)) and multiply by −2. With A := T_1 ∩ H_1 and B := T_2 ∩ H_2:

**Σ_{i=1,2} x(δ(H_i)) + Σ_{j≤t} x(δ(T_j)) + 2Σ_{j>t} x(δ(T_j)) − 2·x(E(A:B)) ≥ 4t + 6m.**

So a_e = #{H_1, H_2, nondegenerate T_j whose cut contains e} + 2·#{degenerate T_j whose cut contains e} − 2·[e ∈ E(A:B)].

[NUMERIC] For primitive ladders (one node per handle∩tooth cell, optional g-nodes and w/u nodes), this form is nonnegative and metric, already TT (λ = 0), and has tour min = rhs (brute force for n ≤ 10).

| nonpendant teeth (D = degenerate, N = nondegenerate) | w,u | n | rhs = 4t+6m | SEP min | strength |
|---|---|---|---|---|---|
| D,D (the 8-node ladder) | –,–/w/w,u | 8–10 | 20 | 18 | 10/9 |
| D,N | any | 9–11 | 18 | 16 | 9/8 |
| N,N | any | 10–12 | 16 | 14 | **8/7** |
| D,D,D,D | – | 12 | 32 | 30 | 16/15 |

The observed pattern is SEP min = rhs − 2, so strength = (4t+6m)/(4t+6m−2). The maximum is **8/7**, at t = 4, m = 0. This is a conjecture from small cases only (no dual proof). Cloned (non-primitive) ladders were not tested.

---

## 4. BIPARTITION inequalities (Boyd & Cunningham 1991)

### Definition [VERIFIED, Cook–Espinoza–Goycoolea 2010, §2.2, eq. (3)]

- Handles H^1..H^h are pairwise disjoint and teeth T^1..T^t are pairwise disjoint (all proper subsets).
- T^j \ H^i ≠ ∅ for all i, j.
- t_j is the number of handles meeting T^j, with t_j ≥ 1. β_j = 1 if T^j \ ∪H ≠ ∅; otherwise β_j = t_j/(t_j − 1) (a *degenerate* tooth).
- h_i is the number of teeth meeting H^i, and h_i must be odd.

**Σ_i x(δ(H^i)) + Σ_j β_j x(δ(T^j)) ≥ h + Σ_i h_i + 2Σ_j β_j.**

With all β = 1 and a tree intersection graph, this is the clique tree. Facet conditions are in Cunningham–Wang. The intersection graph may contain cycles, as in the 3-handle, 10-tooth example in the paper.

**[NUMERIC] strengths** (TT shift 0 in all cases, tour min = rhs where n ≤ 10):
- K_{2,3} intersection graph with nondegenerate teeth: **7/6**. This exceeds the clique-tree bound of 8/7.
- K_{2,3} with one, two or three degenerate teeth: 8/7, 9/8, 10/9.
- Ladder skeleton (2 pendant teeth + 2 degenerate): 10/9.
- 6-cycle intersection graph (3 handles) + 3 pendant teeth: 8/7.
- K_{2,5}, nondegenerate: 11/10.
- K_{3,3} and K_{4,3}: 1 and 11/12. These are not tight (valid but implied by SP; not facets).

**[DERIVED]** With h = 2, complementing H^2 turns a bipartition inequality into nested handles H^1 ⊂ V \ H^2. The K_{2,3} nondegenerate case is exactly the 3-regular 3-path (strength 7/6). So 2-handle bipartitions with nondegenerate teeth fall under the star bound (< 4/3). For general h the strength is **unknown**.

---

## 5. DOMINO-PARITY (Letchford 2000) and generalisations

### Definition [VERIFIED, Cook–Espinoza–Goycoolea 2010, §2.1, eq. (2)]

- A domino is {T_1, T} with ∅ ≠ T_1 ⊊ T ⊊ V.
- Take d odd, a family 𝒯 of d dominoes, a handle H ⊊ V and F ⊆ E such that {F} ∪ {E(T_1 : T\T_1)} supports δ(H). That is, δ(H) is exactly the set of edges lying in an odd number of these sets.
- μ^H_e = #{dominoes with e ∈ E(T_1 : T\T_1)} + 1_F(e).

**Σ_e μ^H_e x_e + Σ_{T∈𝒯} x(δ(T)) ≥ 3d + 1.**

This generalises combs (domino {T∩H, T}). The source writes dominoes as {T_1, T}; Letchford's original notation is (A, B) with T = A ∪ B.

**Strength bound [DERIVED].** These inequalities are GTSP-valid: the validity proof uses only subtour constraints and parity, both of which hold for Eulerian multigraphs. For each domino, x(δ(T)) + 2x(E(T_1:T\T_1)) = x(δ(T_1)) + x(δ(T\T_1)) ≥ 4, and x(δ(T)) ≥ 2. Hence x(δ(T)) + x(E(T_1:T\T_1)) ≥ 3, and the LHS is ≥ 3d on SP.
**Strength ≤ (3d+1)/(3d) ≤ 10/9** for d ≥ 3, the same as combs. For d = 1 the strength is trivially 1, since μx ≥ x(δH) ≥ 2.

**k-parity / GDP** (Cook–Espinoza–Goycoolea IPCO 2005 and MOR 2010) generalise clique trees, bipartition, path and star inequalities. In IPCO 2005, eq. (4): Σ_{H} μ^H x + Σ_T β_T x(δ(T)) ≥ Σ_H |Λ(H)| + 2Σ_T β_T + |ℋ|. **Strength not analysed by anyone (as far as we found).**

---

## 6. Classes NOT analysed for strength

The literature search found no strength computation for any class below. The only post-1995 strength computation we found is the circlet paper.

| Class | Source | Definition status here | Strength status |
|---|---|---|---|
| Star (Fleischmann 1988, MP 40:225–246) | CEG 2010 §2.3 | VERIFIED (§2) | **DERIVED here: < 4/3, sup 4/3** |
| Hyperstar (Fleischmann, unpubl.) | — | UNVERIFIED | unknown |
| Bipartition (Boyd–Cunningham 1991) | CEG 2010 §2.2 | VERIFIED (§4) | unknown; numeric examples up to 7/6 |
| Binested (Naddef 1992, MOR 17:882–900) | — | **UNVERIFIED** (believed to generalise clique trees, bipartition and star with nested handle families) | unknown; Goemans mentions it but does not analyse it |
| Path-tree (Naddef–Rinaldi 1991) | — | UNVERIFIED | only planted clique trees done (≤ 8/7, or 7/6 when h = 1) |
| Ladder (BCQW 1995) | ladder.pdf eq. (2) | VERIFIED (§3) | NUMERIC: (4t+6m)/(4t+6m−2) ≤ 8/7 on small cases |
| Domino-parity (Letchford 2000) | CEG 2010 §2.1 | VERIFIED (§5) | DERIVED ≤ 10/9 |
| k-parity / GDP (CEG 2005/2010) | CEG | VERIFIED (formula) | unknown |
| Chain (Padberg–Hong 1980) | — | **UNVERIFIED** | unknown |
| Hypotraceable / rank (Grötschel 1980) | — | **UNVERIFIED** | unknown; only hypohamiltonian done (≤ 11/10) |
| "Regular parity path" | — | **not found** under this name | — |
| "Hypercomb" | — | **not found** as a symmetric-TSP facet class | — |
| Circlet (Gutekunst–Williamson 2020) | arXiv:2012.12363 | VERIFIED | ≤ 11/10 (Thm 6.2) |

**Takeaway for the 4/3 search.**
- Every handle-and-tooth class we could check is capped well below 4/3. The single exception is the path/star family, whose supremum is exactly 4/3 and never attained.
- Combs and domino-parity are capped at 10/9; clique trees, ladders and the bipartitions tested at 8/7 or 7/6; crown, circlet and hypohamiltonian at 11/10.
- A counterexample facet must have strength > 4/3. It therefore cannot lie in any of these classes. It must be a non-template facet (compare the Christof–Jünger–Reinelt finding that most facets of STSP(n) for n ≤ 10 are not handle-and-tooth), or lie in binested, bipartition (h ≥ 3), GDP or chain families with unanalysed strength.

---

## 7. Minimal code to compute strength (n ≤ ~14)

```python
import itertools, numpy as np
from scipy.optimize import linprog
def cutcoef(n, weighted_sets):           # a_e = sum of w over sets S with e in delta(S)
    a=np.zeros((n,n))
    for w,S in weighted_sets:
        S=set(S)
        for i in range(n):
            for j in range(i+1,n):
                if (i in S)!=(j in S): a[i,j]+=w; a[j,i]+=w
    return a
def tighten(a,b):                         # TT form via degree multiples
    n=len(a); lam=np.array([-0.5*min(a[i,v]+a[v,k]-a[i,k] for i in range(n) for k in range(n)
                     if len({i,k,v})==3) for v in range(n)])
    a2=a+lam[:,None]+lam[None,:]; np.fill_diagonal(a2,0); return a2, b+2*lam.sum()
def sep_min(a):                           # subtour polytope (degree=2), all cuts enumerated
    n=len(a); E=[(i,j) for i in range(n) for j in range(i+1,n)]
    Aeq=[[1 if v in e else 0 for e in E] for v in range(n)]
    Aub=[];bub=[]
    for k in range(1,n-2):
        for T in itertools.combinations(range(1,n),k):
            S={0,*T}
            if 2<=len(S)<=n-2: Aub.append([-1 if ((i in S)!=(j in S)) else 0 for i,j in E]); bub.append(-2)
    r=linprog([a[i,j] for i,j in E],A_ub=Aub,b_ub=bub,A_eq=Aeq,b_eq=[2]*n,bounds=(0,None),method='highs')
    return r.fun
# strength = b2 / sep_min(a2) after (a2,b2)=tighten(a,b); check validity by brute-force tour min for n<=10.
```

Ladder: build a with `cutcoef` (weight 1 for H_1, H_2 and nondegenerate teeth; weight 2 for degenerate teeth), subtract 2 on E(T_1∩H_1 : T_2∩H_2), and set rhs = 4t+6m.
Star: weights α_i on the H^i and γ_j on the T^j; rhs = (t+1)Σα + 2Σγ.

---

## Sources
- Goemans 1995 (read in full): https://math.mit.edu/~goemans/PAPERS/Goemans-1995-WorstCaseComparisonOfValidInequalitiesForTheTSP.pdf
- Boyd, Cunningham, Queyranne, Wang, "Ladders for travelling salesmen" (preprint of SIAM J. Optim. 5 (1995)): https://math.uwaterloo.ca/~whcunnin/ladder.pdf
- Cook, Espinoza, Goycoolea, "Generalized domino-parity inequalities for the STSP", Math. OR 35 (2010): https://math.uwaterloo.ca/~bico/papers/kp.pdf
- Cook, Espinoza, Goycoolea, "A study of domino-parity and k-parity constraints for the TSP", IPCO 2005: https://math.uwaterloo.ca/~bico/papers/ipco2005.pdf
- Gutekunst, Williamson, "The circlet inequalities", arXiv:2012.12363: https://arxiv.org/html/2012.12363
- Letchford, "The TSP: inequalities and separation" (lecture slides; class/author list only): http://www.mat.uc.pt/~jsoares/teaching/textos_de_outrem/TSPSeparationTalk1.pdf
- Not obtained (paywalled or unreachable): Fleischmann 1988 (MP 40); Naddef 1992 binested (MOR 17); Naddef–Pochet 2001 (MOR 26); Naddef's 2002 survey chapter; "Survey of facial results for the TSP polytope" (Math. Comput. Modelling 1998, HTTP 403).
