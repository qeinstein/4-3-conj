# Skew-Port 4-Cut Gluing (`search/skew4/`)

Date: 2026-11-27. Goal: test `ideation_1.md` C3 (non-half-integral, non-cubic 4-cut gluing `A +_pi B` with rigid `x=1` arms), where pattern distributions across a tight 4-cut are NOT determined by edge marginals.

All numbers below are float search (`poracle4.c` + HiGHS row generation, `lb = ub` to `1e-6`), validated against `engine/rigid.Template.gap()` MILP.

## 1. Piece Extraction (`search/skew4/extract_ports.py`)
- Source: `data/bonndata/vertices/vertices{8..12}.txt`.
- Extracted both (a) degree-4 port vertices `z` (`n=8..12` exhaustive) and (b) nontrivial tight 4-edge cuts `delta(S)` (`3 <= |S| <= n-3`, 4 distinct endpoints in `S`, exhaustive for `n=8..11`, even-denominator non-half-integral for `n=12`).
- Excluded `(1/2, 1/2, 1/2, 1/2)` (already covered in `lit/four_terminal.md`).
- Total distinct skew pieces (WL-deduped, saved in gitignored `search/skew4/out/ports.json`): **259,425** (`n=8`: 1, `n=9`: 35, `n=10`: 771, `n=11`: 14,554, `n=12`: 259,425).
- Top port types:
  - `1/3/1/3/1/3/1`: 90,769
  - `1/3/1/3/2/3/2/3`: 58,011
  - `1/4/1/4/1/2/1`: 57,778
  - `1/4/1/2/1/2/3/4`: 13,462
  - `1/4/1/4/3/4/3/4`: 9,165
  - `1/5/2/5/2/5/1`: 9,042; `1/5/1/5/3/5/1`: 8,969; `1/6/1/3/1/2/1`: 2,723; `1/6/1/6/2/3/1`: 1,618; `1/3/1/2/1/2/2/3`: 580; `1/6/1/3/2/3/5/6`: 366; `1/6/1/2/1/2/5/6`: 266.

## 2. Exact Rigid-Arm 4-Terminal Gluing Engine (`poracle4.c` + `glue4.py`)
- `poracle4.c` (`libporacle4.so`) solves each piece (`m <= 12`) in `O(2^c)` Gray-code cycle-space enumeration with lazy subset-MST evaluation over the contracted `J union R` components (`<= 15` terminal partitions `sigma`).
- Gluing `A +_perm B` evaluates the exact min-cost glued tour via minimal join-complete partition pairs `(sigma_A, sigma_B)` with `sigma_A vee sigma_B = {A_act}` across all 40 `(O_mask, A_mask)` boundary states.
- **Validation against `engine/rigid.Template.gap()`:**
  - `ideation_1.md` C3 (`n=17`, `1/3/1/3/2/3/2/3`): `glue4 = 1.2000000`, `rigid = 1.2000000`.
  - 5 random skew pairs (`m=(10,10)` across `1/4/1/4/3/4/3/4`, `1/4/1/2/1/2/3/4`, `1/4/1/4/1/2/1`, `1/3/1/3/2/3/2/3`, `1/3/1/3/1/3/1`): exact agreement, `max |diff| = 1.65e-13`.

## 3. Gluing Scan Results (`scan_glue.py`)
Pieces were prioritized by uniform-length heavy-pair / 4-crossing pressure (`piece_pressure`).

| Port type | Count | Pairs x perms tested | Max rigid-limit gap | Notes |
|---|---|---|---|---|
| `1/4/1/4/3/4/3/4` | 9,165 | 80 x 4 = 320 | `1.2173913` (`28/23`) | All tight (`lb = ub`) |
| `1/4/1/2/1/2/3/4` | 13,462 | 25 x 2 = 50 | `1.3333333` (`4/3`) | Hidden prism inside `[11, 4578, 'z', 5]` |
| `1/4/1/4/1/2/1` | 57,778 | partial (~350+ pairs) | `1.3333333` (`4/3`) | Hidden prism inside `[10, 118, 'z', 8]` |
| `1/3/1/2/1/2/2/3` | 580 | 25 x 2 = 50 | `1.2727273` (`14/11`) | |
| `1/6/1/2/1/2/5/6` | 266 | 25 x 2 = 50 | `1.2500000` (`5/4`) | |
| `1/6/1/3/1/2/1` | 2,723 | 25 x 1 = 25 | `1.2000000` (`6/5`) | |
| `1/6/1/6/2/3/1` | 1,618 | 25 x 2 = 50 | `1.2000000` (`6/5`) | |
| `1/6/1/3/2/3/5/6` | 366 | 25 x 1 = 25 | `1.2000000` (`6/5`) | |
| `1/3/1/3/1/3/1` | 90,769 | early sample | `1.2000000` (`6/5`) | Odd denominator (`B0`) |

## 4. Diagnosis of `4/3` Hits (Lemma A Collapse)
- `1/4/1/4/1/2/1` `[9, 36, 'z', 7] + [10, 118, 'z', 8]` (`lb = ub = 1.3333333`): optimal lengths place `l = 1/3` on three `x=1` rigid edges `(8,9), (10,16), (11,14)` inside `[10, 118]` and `0` on all other edges (including all fractional edges and ports).
- `1/4/1/2/1/2/3/4` `[11, 4578, 'z', 5] + [12, 12874, 'S', 4]` (`lb = ub = 1.3333333`): optimal lengths place `l = 1/3` on three `x=1` rigid edges `(0,4), (1,3), (2,7)` inside `[11, 4578]` and `0` on all other edges.
- In both cases the `4/3` tightness comes solely from a 3-arm prism substructure inside one side (Lemma A equality); the 4-cut port never carries length or forces pattern incompatibility (`D_A cap D_B = empty` never observed).
