# Non-Half-Integral θ-Cyclic & Heterogeneous-θ Template Hunt (`search/theta_hunt/`)

Date: 2026-11-27. Goal: test θ-cyclic and heterogeneous-θ cubic rigid-arm templates (`n0 = 12..32`), including the `θ = 1/4` regime where `M union M_{1-θ}` can disconnect into `8 + 8` components only at `n0 >= 16`.

All numbers below are float search (`engine/rigid.py` MILP + `search/gadgethunt/glaw.py` / `joracle.c` exact within float, `lb = ub` except where `ub > lb` is noted at `n0 >= 24`).

## 1. Generalized Clean-1/3 Certificate (`search/theta_hunt/common.py`)
- Extends `engine/clean_cert.py` to arbitrary `x_f` on `F = E \ M`:
  - `P(e in N) <= 1/3` for arms `e in M`,
  - `P(f in N) >= 1 - (4/3) x_f` for `f in F`,
  - `(E \ N) union M` connected for every PM `N` in support.
- LP infeasible (`cm = -1.0`) is treated as uncertified.
- **Validation:** exact match with `engine/clean_cert.clean_mass` on 50 `t12` half-integral templates (`diff < 1e-9`); reproduces `lit/ideation_1.md` §0.2 counts on `t12.txt` (`θ = 1/3`: 483 feasible, 14 uncertified; `θ = 1/4`: 454 feasible, 0 uncertified).

## 2. Exhaustive & Strided Template Scans (`search/theta_hunt/scan_theta.py`)

| Template set | Mode | Feasible | `M union M_{>1/2}` disc | Uncertified | Max rigid gap | Max `law2p` | Max `Pmax` | Notes |
|---|---|---|---|---|---|---|---|---|
| `t12.txt` (330) | `all` (uniform `{1/3,2/5,1/4,3/8}` + hetero) | 1,183 | 351 | 41 | `1.333333` (`h_1/4_1`, `h_1/3_1`) | `4.0` | `1.5` | `4/3` hits = Lemma A (0 frac len) |
| `sq4.txt` (20) | `all` | 435 | 374 | 2 | `1.200000` (`h_1/3_1`) | `4.0` | `1.263158` | `u_2/5` gives `1.190476` |
| `sq5.txt` (94) | `all` | 6,189 | 5,902 | 10 | `1.250000` (`h_1/4_2`) | `4.0` | `1.333333` | |
| `t14.txt` (3,184) | `t16_u` (`{1/3, 1/4}` uniform, full) | 3,919 | 185 | 127 | `1.166667` (`u_1/3`) | `4.0` | `1.2` | |
| `t14.txt` (strided `step=4`) | `t16_h` (hetero `1/2 + {1/4,1/3}`) | 840 | 840 | 38 | `1.333333` (`h_1/4_1`, `h_1/3_1`) | `4.0` | `1.5` | `4/3` hits = Lemma A (0 frac len) |
| `t16.txt` (`idx 0..10700/41460`) | `t16_q4_disc` (`θ=1/4`, `heavy_comps >= 2`) | 157+ | 157+ | 83+ (`115` rows saved) | `1.142857` (`8/7`) | `4.0` | `1.166667` | Stopped at 15 min budget |

- Note on `4/3` hits in `t12` (`idx 104`) and `t14` (`idx 388`): inspecting optimal lengths confirms all weight sits on three `x=1` rigid arms (`1/3` each) with `0` on all fractional edges (hidden prism / Lemma A equality).

## 3. Multi-Component `θ`-Cyclic & Hybrid Grafts (`search/theta_hunt/multicomp.py`)

| Construction | `n0` | Feasible | Uncertified (`cm<1`) | `max lb` | `max ub` |
|---|---|---|---|---|---|
| `th1/3_p3_cyc` (`3 x 6`-cycles) | 18 | 20/20 | 0 | `0` (all cert) | `0` |
| `th1/3_p3_rnd` (`3 x 6`-cycles) | 18 | 30/30 | 23 | `1.173913` | `1.173913` |
| `th1/3_p4_k4` (`4 x 6`-cycles on `K4`) | 24 | 25/25 | `n>20` skipped `cm` | `1.074055` | `1.459948` |
| `th1/4_p2_rnd` (`2 x 8`-cycles) | 16 | 20/20 | 10 | `1.120000` | `1.120000` |
| `th1/4_p3_cyc` (`3 x 8`-cycles) | 24 | 8/8 | `n>20` skipped `cm` | `1.083333` | `2.000000` |
| `th1/4_p3_rnd` (`3 x 8`-cycles) | 24 | 8/8 | `n>20` skipped `cm` | `1.041667` | `2.000000` |
| `th1/4_p4_rnd` (`4 x 8`-cycles) | 32 | 3/4 | `n>20` skipped `cm` | `1.000000` | `4.000000` |
| `hyb_tri_6_6` (2 triangles + 2 `6`-cyc) | 18 | 6/20 | 2 (plus LP-infeas `cm=-1`) | `1.333333` | `1.333333` |
| `hyb_tri_8_8` (2 triangles + 2 `8`-cyc) | 22 | 7/10 | `n>20` skipped `cm` | `1.333333` | `1.333333` |
| `hyb_sq_8_8` (2 squares + 2 `8`-cyc) | 24 | 2/6 | `n>20` skipped `cm` | `1.000000` | `1.394789` |
| `hyb_tri_12` (2 triangles + `12`-cyc) | 18 | 7/20 | 1 (`cm<0`) | `1.333333` | `1.333333` |

- Pure `θ = 1/3` and `θ = 1/4` multi-component constructions stay weak (`<= 1.174`), and heterogeneous grafts only reach `4/3` when the two `1/2`-triangles form a hidden prism.
