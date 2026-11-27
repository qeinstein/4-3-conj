# Wave 2 Results: 3-Hub Laws, Directional Derivatives, Jumping Narrow Cuts, Non-Prism Skew4, and `n = 17–19` Search

Date: 2026-11-27. Summary of Wave 2 execution across four untested loopholes. All scores below are float search / exact-oracle LP values (`libjoracle.so`, `libporacle4.so`, `libpath_hk.so`, `libhk.so`, `engine/rigid.py`, `engine/core.py`). No candidate exceeded `4/3`.

---

## 1. Workstream 2A — 3-Terminal Connected Hub Law & Exact Directional Derivatives (`search/wave2_hubs/`)

### 1.1 Connected Hub Law (`hub_conn_law.py`)
- **Self-test:** Exact match on the `1/2`-triangle hub (`H_conn = 4.000000`, `H_mix = 3.333333`) and exact agreement between `libjoracle.so` (`zmode=0`) and `libporacle4.so` (`nb=1`) within `< 1e-12`.
- **Dataset:** **1,129** WL-deduplicated 3-terminal hubs (`3 <= |H| <= 11`, `c <= 14`) extracted from `vertices8..11.txt` (143), `vertices12.txt` (398 NHI + 29 HI), `t12.txt` (49), and `t14.txt` (510).
- **Results (`search/wave2_hubs/out/hub_laws.tsv`):**
  - `max H_conn = 4.000000`
  - `max H_conn_f50 = 4.000000` (forced `>= 0.5` fractional LP share)
  - `max H_mix = 4.000000`
  - Notably, several non-half-integral and template hubs (e.g. `v12#54783`, `v12#24360`, `t14.txt#510`) attain `H_conn = 4.000000` at `frac_share_hc = 1.0000` (zero rigid-arm length inside the hub), yet never exceed `4.0`.

### 1.2 Exact Directional Derivatives at `4/3`-Tight Points (`dir_deriv.py`)
- **Method:** Modified `rigid.Template` MILP (`min_tour_restricted`) constrains `l*(T) <= OPT(l*) + 1e-7` and minimizes `delta(T)` over zero-length edges `delta >= 0, x . delta = 1`.
- **Self-test:** On the 6-vertex prism (`l_arms = 1/3`, `l_tri = 0`), `OPT(l*) = 1.333333` and `dir_deriv = 1.000000` (`lb = ub = 1.000000`), because optimal prism tours use 1 edge in one triangle and 2 edges in the other (`3 * 1/3 = 1.0`).
- **Results (`search/wave2_hubs/out/dir_deriv.tsv`, 39 instances):**
  - `t12_104_th1_4` and coupled `t14` hubs (`#1246, #1249, #1267, #2664`) give `dir_deriv = 1.333333` (`dd_lb = dd_ub`),
  - `t14_388_th1_4`, `self_v12#58713`, `self_t14.txt#510`, `tri_t14.txt#510` give `1.200000` (`6/5`),
  - `g18` (`lit/ideation_1.md`) gives `1.142857` (`8/7`).
  - **No `4/3`-tight instance has directional derivative `> 4/3`.**

---

## 2. Workstream 2B — Non-Half-Integral `s-t` Path-TSP with Jumping Narrow Cuts (`search/wave2_path/`)

- **Exact `s-t` Path Held-Karp (`path_hk.c` -> `libpath_hk.so`):** Validated against brute force (`n <= 8`) and dummy-vertex `core.tsp_int` (`n = 5..10`).
- **Explicit Jumping Narrow-Cut Chains (`jump_chains.py`):** **34/55** feasible non-half-integral chains with `n_narrow in 2..4`, `n_jump in 2..6` (`max_cross = 2`) across families `J1`, `J2`, `J3` (`search/wave2_path/out/jump_chains.tsv`):
  - `max law2p = 4.000000`, `max law2 = 3.151515`, `max Pmax = 1.116279`, `max P_nonrigid = 1.116279`.
- **Narrow-Cut-Shaped CEM (`path_cem.py`):** Multi-scale layered-prior CEM runs keeping primitive non-half-integral `s-t` path-LP vertices (`c <= 14`) at `n = 14` (`path_cem_nhi_n14.tsv`, 20 unique vertices) and `n = 16` (`path_cem_nhi_n16.tsv`, 24 unique vertices):
  - Reached up to **10 narrow cuts** (`1 < x(delta(U)) < 2`) and **6 jumping edges** crossing up to **7 narrow cuts** simultaneously.
  - All vertices satisfy `law2p <= 4.000000`, `law2 <= 4.000000`, `Pmax <= 1.500000`, and `P_nonrigid <= 1.250000`.

---

## 3. Workstream 2C — Non-Prism Skew 4-Port Complementary Gluing (`search/skew4/scan_nonprism.py`)

- Extended `search/skew4/glue4.py` with `min_frac_share`; validated `min_frac_share = 0.35` against `rigid.Template.gap(min_frac_share=0.35)` on 3 skew port types (`diff <= 3.89e-14`).
- Filtered internal 3-arm prism hubs, profiled 350 pieces per port type (266 for `1/6/1/2/1/2/5/6`) via 6D fractional-length port biases, and glued **595** complementary pairs across 7 skew port types (`search/skew4/out/nonprism_results.tsv`, 1024.1s):

| Port type | `skipped_prism` | Pairs glued | `best_f35` | `best_f00` (`frac_share`) |
|---|---|---|---|---|
| `1/3/1/2/1/2/2/3` | 0/350 | 70 | `1.272727` (`14/11`) | `1.272727` (`0.4545`) |
| `1/4/1/2/1/2/3/4` | 2/350 | 70 | `1.250000` (`5/4`) | `1.250000` (`0.5000`) |
| `1/6/1/2/1/2/5/6` | 0/266 | 70 | `1.250000` (`5/4`) | `1.250000` (`0.5000`) |
| `1/4/1/4/3/4/3/4` | 13/350 | 140 | `1.217391` (`28/23`) | — |
| `1/4/1/4/1/2/1` | 2/350 | 70 | `1.200000` (`6/5`) | — |
| `1/6/1/3/1/2/1` | 0/350 | 35 | `1.200000` (`6/5`) | — |
| `1/3/1/3/2/3/2/3` | 0/350 | 140 | `1.190741` | — |

- Once internal hidden prisms are excluded or `min_frac_share = 0.35` is enforced, complementary skew pairs top out at `14/11`.

---

## 4. Workstream 2D — Uncovered General Non-Half-Integral `n = 17–19` Search (`search/wave2_n17_19/`)

- **SEP-preserving lifting from prism-free `vertices12.txt` (`lift_v12.py`):**
  - `lcm = 3` batch (`lift_v12.tsv`): 36 unique prism-free NHI points (`n in {17, 18, 19}`), top-5 polished `max gap = 1.122449`.
  - `lcm >= 4` (`--denom4`, `lift_v12_d4.tsv`): 27/30 lifted `lcm in {4, 6}` points (`n in {17, 18}`), `max gap = 1.142857` (`8/7`, `frac_share = 0.7857`, seeded from `v12#77` and `v12#78`).
- **Anti-prism evolutionary graph search (`evo_n17_18.py`, penalizing `n_supp < n + 6` or `frac_share < 0.25`):**
  - `n = 17` (35 gens × 28 pop, 84.7s): `best_clean = 1.095652`, `best_any = 1.101695`.
  - `n = 18` (28 gens × 24 pop, 105.5s): `best_clean = 1.054688` (`supp = 26`, `fs = 0.625`, `nhi = True`).
