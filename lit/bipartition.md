# Bipartition inequalities: definition and strength scan

Compiled 2026-11-26. Tags follow `facet_strength.md`: [VERIFIED] means read in the source text, [DERIVED] means our own argument, [NUMERIC] means our computation.

## 0. Attribution

The class was introduced by **Boyd & Cunningham**, "Small travelling salesman polytopes", *Math. OR* 16(2) (1991) 259–271. It is not from Naddef–Rinaldi. We found no Naddef–Rinaldi paper that defines a class under this name; their 1991 and 1993 papers are about composition and the graphical relaxation (TT form, GTSP facets).

Sources read:
- Cunningham & Wang, "Restricted 2-factor polytopes", *Math. Prog.* 87 (2000). Preprint: https://math.uwaterloo.ca/~whcunnin/facnew.pdf, §2 eq. (2) and §3–4.
- Cook, Espinoza & Goycoolea, *Math. OR* 35 (2010), §2.2 eq. (3). PDF: https://math.uwaterloo.ca/~bico/papers/kp.pdf

## 1. Definition [VERIFIED, both sources agree]

**Cunningham–Wang §2, nearly verbatim.**
- H = {H_1, …, H_h} is a collection of mutually disjoint subsets of V, called *handles*.
- T_1, …, T_{t+m} are mutually disjoint proper subsets of V, called *teeth*.
- A tooth is *degenerate* if it is contained in the union of the handles; otherwise it is *nondegenerate*.
- No T_j is contained in any H_i. T_j is nondegenerate if and only if 1 ≤ j ≤ t.
- Each handle H_i intersects 2k_i + 1 teeth, where k_i ≥ 1 is an integer.
- d_j is the number of handles that tooth T_j intersects.

The inequality, with x(S) := x(E(S)):

    Σ_i x(E(H_i)) + Σ_{j≤t} x(E(T_j)) + Σ_{j>t} d_j/(d_j−1) · x(E(T_j))
      ≤ Σ_i |H_i| + Σ_i k_i + Σ_{j≤t} (|T_j| − d_j − 1) + Σ_{j>t} d_j/(d_j−1) · (|T_j| − d_j).

**Special cases, from the same source.**
- h = 0, t = 1, m = 0 gives a subtour elimination (SE) inequality.
- h = 1 gives a comb.
- m = 0 with a tree intersection graph gives a clique tree.

The smallest ladder (8 nodes) is a bipartition inequality that is *not* facet-inducing (Boyd–Cunningham; see also `facet_strength.md` §3).

**Cut form** (CEG 2010 eq. (3); [DERIVED] equivalent to the above via x(E(S)) = |S| − ½x(δ(S))):
- β_j = 1 for a nondegenerate tooth and β_j = d_j/(d_j−1) for a degenerate one (so d_j ≥ 2).
- h_i = 2k_i + 1 is the number of teeth meeting H_i (odd, ≥ 3).

    Σ_i x(δ(H_i)) + Σ_j β_j x(δ(T_j))  ≥  h + Σ_i h_i + 2 Σ_j β_j.

Check: the CEG Figure 1 example (3 handles, 10 nondegenerate teeth, Σh_i = 21) gives rhs 3 + 21 + 20 = 44, as printed.

**Coefficients for coding.** a_uv = #{i : |{u,v} ∩ H_i| = 1} + Σ_j β_j·[|{u,v} ∩ T_j| = 1]. This is a nonnegative combination of cut semimetrics, so it is metric. Vertices with the same membership pattern (an "atom") are at distance 0.

**Facet conditions** (Cunningham–Wang; [VERIFIED] statements only):
- *Thm 3.1.* Assume there are no two complementary handles or teeth. A **degenerate cut** is a set W ⊂ V such that each of W and V∖W contains a node of some tooth or handle, and no handle or nondegenerate tooth meets both W and V∖W. If a degenerate cut exists, the inequality is not a facet. In particular, a tree intersection graph together with a degenerate tooth gives no facet.
- *Lemma 3.4.* The inequality is not a facet if its face lies inside {x_e = 0} for some edge e.
- *Conj. 3.5.* These two necessary conditions are sufficient. *Thm 4.1* proves this for teeth of size ≤ 3 (in the restricted 2-factor setting).

## 2. Reductions used in the scan [DERIVED]

- **Cloning does not change OPT or SEP.** Let v' be a 0-distance clone of v. For OPT, shortcutting handles it. For SEP, given x on V, split each edge at v half to v and half to v' and set x_{vv'} = 1. Degrees stay 2 and every cut is ≥ 2.
  - The TT tightening λ_v of a cloned atom is 0, while a single-vertex atom may have λ_v < 0, which raises the ratio. So the **primitive** version (one vertex per atom) maximises the TT strength.
  - The scan therefore enumerates primitive configurations only. Their atoms are: cells H_i ∩ T_j, tips T_j ∖ ∪H (nondegenerate teeth only), optional handle-only atoms H_i ∖ ∪T, and an optional outside atom.
- **Strength computed** = OPT(a_TT) / SEP(a_TT). The TT tightening is the one-pass λ shift from `facet_strength.md` §0. Using OPT instead of the formula rhs makes the result the integrality gap of the cost a_TT, so it is well defined even when the inequality is not tight or not a facet.

## 3. A strength bound for every bipartition inequality [DERIVED]

**Lemma 1 (TT).** The cut form above is already tight-triangular (TT), with λ ≡ 0, whenever there are ≥ 2 teeth. A vertex v lies on a geodesic i–v–k exactly when every set with v in its cut has v on the same side as i or as k. The witnesses (i, k) are:
- cell (i, j): i is the tip of T_j (or, if T_j is degenerate, another cell of T_j); k is a cell (i, j') of another tooth in the same handle;
- tip of T_j: a cell of T_j and the tip of another tooth;
- handle-only vertex of H_i: two cells of H_i in different teeth;
- outside vertex: tips of two teeth.

Cloned vertices are trivially tight. So strength = rhs/SEP whenever the inequality is tight (OPT = rhs).

**Lemma 2 (dual).** Let Σ range over all teeth. Then

    min{ax : x ∈ SP}  ≥  rhs − h  =  Σ_i h_i + 2Σ_j β_j.

*Proof.* Use the following feasible dual of the subtour LP (cut packing):
- y(T_j) = β_j/2 for every tooth;
- y(T_j ∖ ∪H) = ½ for each nondegenerate tooth (its tip set);
- y(H_i ∩ T_j) = β_j/2 for each cell. This is ½ for a nondegenerate tooth and ≤ 1 for a degenerate one, since β_j ≤ 2.
- Handles get y = 0.

Check edge by edge (load ≤ a_e):
- cell–tip of the same tooth: ½ + ½ = 1 = a.
- two cells of the same tooth: β_j ≤ 2 = a.
- cells (i, j), (i, j') of the same handle: β_j + β_j' = a.
- tip–tip: ½ + β_j/2 + ½ + β_j'/2 ≤ β_j + β_j' (because β ≥ 1).
- Every other edge, including those at handle-only or outside vertices, has strictly more slack.

The value is 2Σy = Σ_N (1 + 1 + d_j) + Σ_D (β_j + d_jβ_j). Using β_j(d_j − 1) = d_j for a degenerate tooth, this equals Σ_j d_j + 2Σ_j β_j = rhs − h. ∎

**Corollary.** Every bipartition inequality that is tight (in particular every facet) has strength

    rhs/SEP  ≤  1 + h / (Σ_i h_i + 2Σ_j β_j)  ≤  1 + h / (3h + 2t)  <  4/3.

- **Checks.**
  - Clique tree: Σh_i = t + h − 1 and β ≡ 1 give (3t + 2h − 1)/(3t + h − 1), which is Goemans' Thm 4.
  - Comb: (3t + 1)/(3t).
  - K_{2,3}: 7/6.
- If OPT > rhs, the inequality is not even supporting, so it is not a facet. Its cost still has some OPT/SEP gap, and the scan reports that too.
- To approach 4/3 you would need h → ∞ with h_i = 3 for every handle and Σβ_j = o(h), i.e. very few teeth each meeting very many handles. The K_{h,3} family (every tooth meets every handle) is of this kind, but it is not tight for h ≥ 3. Example [NUMERIC], h = 5: rhs 26, OPT 30, SEP 30, gap 1.

## 4. Results [NUMERIC]

Script: `search/bipartition.py scan H NMAX [--extras]`.

**What it enumerates.** All primitive configurations, up to permuting the handles:
- a multiset of tooth types (S ⊆ handles, plus a degenerate flag, which requires |S| ≥ 2);
- every handle meets an odd number ≥ 3 of teeth;
- the intersection graph is connected;
- n ≤ NMAX.

`--extras` also adds every subset of handle-only vertices and an optional outside vertex.

**Pipeline.** OPT comes from C Held-Karp (`core.tsp_int`) and SEP from `core.sep`. The best instances were re-checked with `gate/verify.held_karp` using `one ... --verify`, and they agree.

| h | n ≤ | configs (instances) | tight (OPT = rhs) | max strength | attained by |
|---|---|---|---|---|---|
| 2 | 16 | 45 (261 with extras) | 261 | **7/6** | K_{2,3}, nondegenerate (= 3-regular 3-path), n = 9 |
| 3 | 16 | 289 | 286 | **8/7** (24/21) | e.g. teeth {0},{0},{0,1},{1,2},{1,2},{2}, all nondegenerate, n = 15 (the intersection graph contains a 4-cycle H_1–T–H_2–T'; not a clique tree) |
| 3 | 15 | 178 (1163 with extras) | 1125 | 8/7 | same |
| 4 | 16 | 762 | 736 | **8/7** (32/28) | e.g. teeth {0,1},{0,1},{0,2},{1,3} nondegenerate and {2,3}×2 degenerate, n = 16, no degenerate cut |

**Consistency checks.**
- Every instance has OPT ≥ formula rhs, so all are valid.
- Every instance has λ ≡ 0 (Lemma 1) and SEP ≥ rhs − h (Lemma 2), with no violations.
- Equality SEP = rhs − h holds in 221/261, 114/1163 and 85/762 instances respectively.
- Extras (handle-only and outside vertices) never increased the strength.
- Non-tight configurations (K_{3,3}-like, where teeth meet ≥ 3 handles) have OPT > rhs and gap ≈ 1.

**Nothing exceeds 4/3. Nothing exceeds 7/6.**

**Trend.**
- The maximum drops from 7/6 (h = 2) to 8/7 (h = 3, 4) at n ≤ 16. For h = 3, 4 the constraint n ≤ 16 forces rhs − h ≥ 21 (resp. ≥ 28) on tight instances.
- The Corollary caps every tight bipartition at 1 + h/(Σh_i + 2Σβ_j) < 4/3, since Σh_i ≥ 3h.
- Getting close to 4/3 would need t = o(h) teeth that each meet many handles. Every such example we tried (K_{h,3}) is not supporting.
- Open: the supremum of h/(Σh_i + 2Σβ_j) over *tight* bipartitions. The numerics suggest it is 1/6, attained only at h = 2.
- **Conclusion:** bipartition inequalities, of any number of handles, cannot be a counterexample to 4/3.
