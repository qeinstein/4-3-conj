# Wave 3 Results: Deep Non-Rigid Path Walk, Stretched Rank-2 Facets, `n0 = 18` Cubic & `k = 6, 7` Squares, and `SEP(17, 18)` 1-Skeleton Walk

Date: 2026-11-27. Final wave prior to closing out the search (no counterexample found). All values are float search / exact-oracle LP values (`libpath_hk.so`, `libhk.so`, `concorde_bin`, `engine/rigid.py`, `engine/core.py`).

---

## 1. Workstream 3A — Direct Non-Rigid `s-t` Path-TSP & `PathSEP` Walk (`search/wave3_path_deep/`)

- **Self-test & spliced path constructions (`spliced_path.py`, `search/wave3_path_deep/out/spliced_path.tsv`):**
  - 27 feasible instances tested: classic 2-path prisms at `n = 12, 14, 16` match exact non-rigid `P_nonrigid = 1.333333, 1.357143, 1.375000` (with exact rigid `law2_rig = 4.000000`).
  - Diamond-capped jumping narrow-cut chains (`n = 12..16`, denominators `3..12`, up to `7` narrow cuts and `12` jumping edges crossing up to `3` cuts) all stay at `P_nonrigid = 1.000000` (`ub <= 1.149794`).
- **`PathSEP(14, 15, 16)` 1-skeleton walks (`path_walk.py`, `path_walk_n{14,15,16}.tsv`):**
  - `n = 14`: 30/14 unique vertices visited, `best_any P_nonrigid = 1.357143`, `best_nhi = 1.250000` (polished `1.250000`).
  - `n = 15`: 13 unique vertices visited, `best_any P_nonrigid = 1.358974`.
  - `n = 16`: 19 unique vertices visited, `best_any P_nonrigid = 1.375000`, `best_nhi = 1.250000` (polished `1.250000`).
  - Note: an approximate `2 * MST` upper bound on non-rigid `T2` triggered false-positive `ALERT_prism2_*` prints on 2-path prisms (exact `T2` uses a cycle `<= 1.0 L`, and exact `law2_rig == 4.000000`).

---

## 2. Workstream 3B — Path-Stretched Rank-2 & Polar GTSP Facets (`search/wave3_facets/`)

- **Calibration (`stretched_facets.py`):** exact match on `crown_k2 (n=8) = 1.1000000` (`11/10`), `ladder_NN (n=10) = 1.1428571` (`8/7`), `3path_n15 = 1.2222222` (`11/9`).
- **Stretched facets (`stretched_facets.tsv`, 69 instances, `n = 8..24`):**
  - Stretching non-pendant ladder teeth into `p = 2..5` levels, 3-handle ladders (`1.037037`), stretched cyclic `C6` bipartitions (`st_c6_p2 = 8/7` down to `st_c6_p5 = 1.0526`), and stretched crowns/Petersen (`1.1000` base down to `1.0449` at `n = 24`) consistently **dilutes** strength as `p` increases (`max = 8/7 = 1.1428571` attained only at base `ladder_NN` / `p=2`).
- **Polar `GTSP(10..12)` metrics + edge subdivisions (`polar_facets.py`, `polar_facets.tsv`, 180 metrics):**
  - 45 prism-free NHI seeds (`lcm in {3..8}`) from `vertices10..12.txt` + `top2_k2`, `top4_k2`, `top2_k3` metric subdivisions (`n = 10..19`): `max ratio = 1.1250000` (`9/8`).

---

## 3. Workstream 3C — Uncovered `n0 = 18` Prism-Free Cubic Templates & `k = 6, 7` Squares (`search/wave3_cubic18/`)

- **`scan_cubic18.py` (`cubic18.tsv`):**
  - Screened `1,200` general 3-edge-connected cubic 18-vertex graphs (from `engine/geng`) plus `nonham18.g6` (where nearly all graphs contain 3-cuts / fail prism-free check): extracted `107` unique prism-free templates across `theta in {1/2, 1/3, 1/4}`.
  - **103/107 (96.3%)** were certified `<= 4/3` by `gen_clean_mass`; all **4** uncertified templates (`h_1/3`, `clean_mass in [0.611, 0.889]`) gave exact rigid gap **`lb = ub = 1.200000`** (`6/5`, `frac_share = 0.0000`).
- **`scan_squares_k6_7.py` (`squares_k6_7.tsv`):**
  - Evaluated **32** `k = 6` (`n0 = 24`) prism-free Boyd–Carr square points (`max lb = ub = 1.153846 = 15/13` on `rand4ec_6_32_hetero` at `frac_share = 0.5385`) and an initial **15** `k = 7` (`n0 = 28`) circulant / random 4EC points (`max lb = 1.000000`).

---

## 4. Workstream 3D — 1-Skeleton Walk on `SEP(17)` and `SEP(18)` (`search/wave3_bilevel/`)

- **`vertex_walk.py` (`walk_n17.tsv`, `walk_n18.tsv`):**
  - Hard-filtered out `|supp| < n + 6` and 3-arm prism cuts; seeded from lifted high-rigid-gap NHI `vertices12.txt` points (`lcm >= 3`).
  - `SEP(17)`: 16 unique prism-free vertices explored, `best = 1.153846` (`15/13`, `supp = 23`, `fs = 0.7308`), top NHI polished `1.142857 = 8/7` (`fs = 0.7857`, `w2_v12#77`).
  - `SEP(18)`: 9 unique vertices explored, top polished `1.142857 = 8/7` (`fs = 0.7857`, `w2_v12#78`) and walked NHI vertices `st7` (`1.125 = 9/8`) and `st19` (`1.123077`).

---

## Final Experiment Conclusion

Across Waves 1–3 (and the full project corpus: CHP vertex lists `n <= 12`, half-integral templates `n0 <= 18`, `theta`-cyclic / heterogeneous templates `n0 <= 32`, `259,425` skew 4-terminal pieces, `1,129` 3-terminal hubs, `39` exact directional-derivative probes, `>100k` 2-terminal gadgets including jumping narrow cuts and `PathSEP(14..16)` walks, stretched GTSP facets, JKW 4-regular cores, and lifted/walked `SEP(17, 18)` NHI points), **no instance exceeded `4/3`** for Metric TSP (or `3/2` for `s-t` Path TSP). All `4/3`-tight configurations collapse to Lemma A zero-fractional-length / prism-parity equality, and the exact verification gate `gate/verify.py` was never triggered by a counterexample.
