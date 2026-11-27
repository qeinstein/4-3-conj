# Interior Law Resolution, Narrow-Cut Chains, Facet Strengths & JKW Cores

Date: 2026-11-27. Covers Workstreams 3 (`search/interior_attack/`) and 4 (`search/facets/`, `search/jkw_core/`).
All numbers below are float search (`glaw.py`/`joracle.c`, HiGHS, `hk.c`/`concorde_bin`), `lb = ub` to `1e-6` unless noted.

## 1. Analytic & Computational Disproof of the Empirical 3.5-Interior Law
`lit/gadget_hunt.md` conjectured `2P + T <= 4 L_R + 4 L_N + 3.5 L_I` (`int_slope <= 3.5`).
**Counterexample family (`results/templates/t14.txt` #69 edge `(0, 6)` and its `k`-rung generalization):**
- For any `k >= 4`, take `n = 2k + 4` vertices (`s = 0`, `t = k + 1`, `q = k + 2`):
  - Two fractional `1/2`-chains joining `s` and `t` through vertices `1..k` and `q..2q-1`,
  - `k` zero-length rigid rungs `(i, q + i)` (`x = 1, l = 0`, `i = 1..k`),
  - Rigid return edge `(q, 2q - 1)` (`x = 1, l = k - 1`, `L_R = (k-1)/(2k)`).
  - End edges `(0, q), (0, q+1), (k+1, 2q-2), (k+1, 2q-1)` have `l = 1` (`L_N = 1/(2k)`), and the `2k` interior `1/2`-edges have `l = 1` (`L_I = k/(2k) = 1/2`), total LP `L = 2k`.
- Exact values (normalized `L = 1`): `P = (3k - 1)/(2k)`, `T = 1`, `T2 = 0`, `(2P + T)/L = 4 - 1/k`, giving exact interior slope **`4 - 2/k -> 4.0`** as `k -> inf`:
  - `k = 4` (`n = 12`): `lb = ub = 3.7500000`, `int_slope = 3.500000`
  - `k = 5` (`n = 14`, `t14 #69 (0,6)`): `lb = ub = 3.8000000`, `int_slope = 3.600000` (`P = 1.40, T = 1.00`)
  - `k = 6` (`n = 16`): `lb = ub = 3.8333333`, `int_slope = 3.666667` (`P = 1.41667, T = 1.00`)
  - `k = 7` (`n = 18`): `lb = ub = 3.8571429`, `int_slope = 3.714286` (`P = 1.42857, T = 1.00`)
- Mechanism: contracting the zero-length rungs reduces the gadget to a `k`-edge path in parallel with a rigid return arm; it still satisfies `2P + T <= 4L` (never violates `law2p`).

## 2. Narrow-Cut Chains & Non-Half-Integral / Non-Cubic Gadgets (`search/interior_attack/`)
- **Observation (parity of half-integral cuts):** for any `x in {0, 1/2, 1}^E` path-LP point (`deg(s) = deg(t) = 1`, `deg(v) = 2` elsewhere), `2 x(E(S))` is an integer, so every cut `x(delta(S))` is an integer. Thus genuine narrow cuts `1 < x(delta(S)) < 2` require non-half-integral denominators.
- **Explicit narrow-cut chains (`narrow_chain.py`, `s-t` max-flow `interior_mask_fast`):**
  - `chain34` (`3/4`-rails, cut `3/2`, `k=2..5`, `n=14..26`): `law2p = 4.0`, `Pmax = 1.5` (with rigid diagonals), `int30 <= 3.742857`, `int_all <= 3.151429`.
  - `chain53` (`(2/3, 2/3, 1/3)` 3-rails, cut `5/3`, `k=2`, `n=16`): `law2p = 4.0`, `Pmax = 1.058824`, `int30 = 3.700000`, `int_all = 3.010000`.
  - `chain43` (`2/3`-rails, cut `4/3`, `k=2..5`, `n=14..26`): `law2p = 4.0`, `Pmax = 1.5`, `int30 = 3.700000`, `int_all = 3.010000`.
- **Bonndata `v12`, `hi13`, `hi14` scans (`scan_v12.py`):**
  - `vertices12.txt`: 21,545 primitive non-half-integral even-denom vertices have an `x=1` edge; scanned strided `800` (`4,232` WL-deduped gadgets): `max law2p = 4.0000000`, `max Pmax = 1.5000000`.
  - `half_integral_vertices13.txt` (first `400` non-cubic `>= 2` deg-4 vertices, `2,220` gadgets): `max law2p = 4.0000000`, `max Pmax = 1.5000000`.
  - `half_integral_vertices14.txt` (first `400` non-cubic `>= 2` deg-4 vertices, `2,375` gadgets): `max law2p = 4.0000000`, `max Pmax = 1.5000000`.

## 3. Dual Facet Strengths & Cut-Metric Optimization (`search/facets/strength_eval.py`)
- Exact TT tightening + Floyd-Warshall metric closure evaluated via exact SEP + exact TSP (`hk.c` / `concorde_bin`).
- **Calibration (exact match):** `crown_k2_n8 = 1.1000000` (`11/10`), `3path_n9 = 1.1666667` (`7/6`), `3path_n15 = 1.2222222` (`11/9`).
- **Binested cut-metric chains (`3x3x2`, `4x3x2`, `3x3x3`, `uniform/skew/with_teeth`):** all 9 instances gave `OPT / SEP = 1.0000000`.
- **Multi-handle bipartition / GDP / ladder-style (`n = 18`):**
  - `bip_K4_nondeg_18`: `28 / 24 = 1.1666667` (`7/6`)
  - `bip_prism_deg_18`: `60 / 54 = 1.1111111` (`10/9`)
  - `gdp_K4_deg_lad_18`: `34 / 32 = 1.0625000`
  - `path3_halfcross_18`: `1.0487805`
  - `path3_cross3_18`: `1.0357143`
- **Cut-metric coordinate ascent seeded at `3-path` (`n = 15, 18`):** stayed at `1.2222222` (`11/9`) and `1.2380952` (`26/21`); no crossing cut improved the ratio.

## 4. JKW 4-Regular Degree-Cut Cores (`search/jkw_core/scan_4reg.py`)
- Tested 25 4-regular 4EC graphs with `x = 1/2` everywhere (`circ_{19,20,22,24}`, `rand4_{19,20,22}`, `L(Petersen)` `n=15`, `L(J5)` `n=30`, `C5 x C4` `n=20`, `C5 x C5` `n=25`).
- Every graph gave `lb <= 1.0000` (`ub` converged to `1.047415` on `L_Petersen_15` and `1.217961–1.269410` on `n=20` cores; `n >= 22` hit the 30–45s per-graph wall cap with `ub` in `1.43–1.77`).
