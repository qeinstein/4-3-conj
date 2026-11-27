# Gadget hunt: primitive 2-terminal law violators at m = 11..18 (2026-11-27)

Goal: a 2-terminal gadget (path-LP point x on S, terminals s,t of x-degree 1, other x=1 edges rigid arms) with
2P + T > 4L (law 2') or 2P + T2 > 4L (law 2). Since T2 <= T, law-2 violation implies law-2' violation, so
law2p = max_l (2P+T)/L is the decisive number. Code: search/gadgethunt/, outputs search/gadgethunt/out/.

## 1. Tool: fast exact rigid oracle (joracle.c + glaw.py)
Every optimal structure (connected multigraph, rigid arms multiplicity 1 or 2, others 0..2, prescribed parities) is
  J (a T-join, multiplicity 1) + rigid arms not in J (x2) + a minimum spanning forest of G/(J u R) (x2),
so cost = min over J in J0 + cycle space of  l(J) + 2 l(R\J) + 2 MST(G/(J u R)).  For gadget supports the cycle
space has dimension c = |E| - m + 1 = 5..12, so a Gray-code enumeration + Kruskal in C is exact and takes
microseconds-milliseconds. T2: extra vertex z joined to s,t by free edges usable only in the MST part.
Validated against the MILP oracles of search/absurdB/gadget_law.py (random lengths, all three modes, n = 9,10,12:
zero mismatches; identical law values). ~40x faster (0.05-0.2 s per law value vs 3-14 s).
glaw.Gadget.maximize: generic concave objective a.(P,T,T2) + mu*min(0, b.(P,T,T2) - beta) by row generation, with
optional constraints "fractional LP share >= sigma" and "uniform floor l >= phi*uniform". All values below: lb = ub.

## 2. Exhaustive scans (all converged, lb = ub)
| family | gadgets | max law2p | max law2 | max P/L | max P s.t. T >= L |
|---|---|---|---|---|---|
| bonndata ALL SEP vertices n = 11 (4973), every x=1 edge as s-t | 24135 | 4 | 4 | | |
| half-integral cubic templates n0 = 12 (301 primitive), WL-dedup | 1806 | 4 | 4 | | 1.5 |
| half-integral cubic templates n0 = 14 (2972 primitive) | 18536 | 4 | 4 | | 1.5 |
| templates n0 = 16 corner scan, first 4608 of 41460 (4488 primitive), stopped | 32533 | 4 | | 1.5 | cT = cT2 = 1 (908 corner gadgets) |
(bonndata n=10 sample: Pmax = PT1 = 1.5 already at n = 10; the antipodal-cycle corner is realised exactly.)
"Primitive" template = no nontrivial cut consisting of two x=1 edges (else series substitution of smaller pieces).

## 3. Flatness of the landscape (why naive steering fails)
law2p = 4 exactly for almost every gadget: any s-t cut of x-value 1 (narrow cut) gives P = L, T = 2L on lengths
placed across it, so the path corner is always reached; likewise the corner P = 1.5L, T = L is reached exactly by
thousands of template gadgets. Also "max 2P+T with fractional share >= 0.5" = 4 (fractional narrow cuts) and
"max 2P+T s.t. P >= p0" = 4 for p0 up to 1.5. Non-flat steering scores used instead:
- f25 = max (2P+T)/L with l >= 0.25*uniform (t12/t14 max 3.923; never 4),
- cTf = max T/L + 8 min(0, P/L - 1.5) with l >= 0.1*uniform (corner objective made non-flat).

## 4. Corner push (P >= 1.5L with T or T2 > L), m = 14..18 (ccem.py, run_ccem.sh)
CEM over objectives w on K_m (SEP vertex, x_01 forced to 1, s,t = 0,1), seeds = Benoit-Boyd prisms with s-t on an arm
(= antipodal 2-arm cycle) and 2085 corner template gadgets from t12/t14 (out/corner_pool.jsonl), random relabelling,
restarts on stall. Score cTf (above). Every new vertex: exact law2p, Pmax; if Pmax >= 1.5 exact
cT = max T/L and cT2 = max T2/L subject to P >= 1.5L.
| m | unique vertices | corner gadgets (Pmax = 1.5) | max law2p | max cT | max cT2 |
|---|---|---|---|---|---|
| 14 | 1655 | 777 | 4 | 1 | 1 |
| 15 | 2435 | 1291 | 4 | 1 | 1 |
| 16 | 4110 | 1706 | 4 | 1 | 1 |
| 17 | 4412 | 1901 | 4 | 1 | 1 |
| 18 | 4410 | 1447 | 4 | 1 | 1 |
Pmax never exceeds 1.5 (rigid path-LP gap; consistent with the path-TSP 3/2 conjecture at these sizes).
In every corner gadget, T = T2 = L exactly at P = 1.5L.

KEY OBSERVATION: the corner is only reachable with ZERO fractional length (Lemma A regime, where the law is a
theorem). On 300 random corner gadgets: max T/L s.t. P >= 1.5L and fractional LP share >= 0.05 / 0.2 / 0.4 is
0.833 / 0.333 / -0.333 (penalised), i.e. P drops below 1.5L as soon as fractional edges carry length.
Points with P ~ 1.45L and T ~ 1.1L with fractional length exist (e.g. t14 #3104 s-t (2,8), #692 (1,11)) but they
are series compositions: the fractional length sits on delta(s) (two 1/2-edges = narrow cut {s}, path corner) next
to two rigid arms (cycle corner): P = 1.5a + b, T = a + 2b, exactly on the line.

## 5. Interior fractional length: a sharper empirical law
Define interior fractional edges = fractional edges crossing NO s-t cut of x-value 1 (incl. delta(s), delta(t));
length on narrow-cut edges is the on-line path corner. Score I = max (2P+T)/L s.t. P >= 1.25L and interior share
>= sigma (util.interior_mask, glaw share_mask). t14 sample (558 gadgets): max I = 3.95 (sigma = 0.1), 3.85 (sigma
= 0.3), i.e. exactly 4 - sigma/2; also at P >= 1.0 and 1.4. CEM on I (run_int.sh, SCORE=interior, ~9200 vertices,
m = 14,15,16,18): best 3.94286 < 3.95 at every m. Empirically
    2P + T <= 4 L_rigid + 4 L_narrow + 3.5 L_interior,
so interior fractional length is paid at most 3.5 per unit LP. A violator needs fractional length in the interior
paid at > 4 per unit; nothing comes close (the slack is a clean 1/2 per unit, no gradient toward 0).

## 6. Status
No law value above 4 anywhere (all lb = ub). No candidate saved, nothing for the gate.
Totals (rigid, exact): ~78k gadgets exhaustive (bonndata n = 11 all; templates n0 = 12, 14 all; n0 = 16 first 11%)
+ ~26k CEM vertices at m = 14..18. Loopholes left: theta != 1/2 / non-cubic interior structures at m >= 17 where the
interior slope 3.5 could break; proving 2P + T <= 4L_R + 4L_N + 3.5L_I would close 2-terminal liftings entirely
(it implies law 2' with margin whenever interior length is positive).
