# Absurd-B: exotic LP points (LP side) — notes

Theme: SEP points x the LP loves and tours hate (large denominators, symmetric supports, twisted/Mobius structures,
designs, deep tight-set hierarchies, recursive substitution). Code: search/absurdB/ (common.py helpers; outputs in
search/absurdB/out/). All numbers are exact rigid-limit gaps (engine/rigid.py MILP, lb = ub) unless marked otherwise.

## B0. Structural observation: odd denominators kill the parity mechanism (proved, elementary)
If every x_e lies in (1/d)Z with d ODD, then x(delta(S)) = 2|S| - 2x(E(S)) lies in (2/d)Z, so an integer-valued cut
is EVEN. In particular there is NO cut consisting of exactly 3 (or any odd number of) arms, and every fractional
cluster (component of the fractional support) meets an even number of arm-ends. So in Lemma A the T-join set T is
empty: with zero-length fractional edges the rigid-limit gap is exactly 1. Odd-denominator points can only gain via
length on fractional edges.
Data (existing rigid-limit scans results/rlim_v*.tsv, split by max denominator d of x):
| n | d=2 | d=3 | d=4 | d=5 | d=6 | d=7 | d=8 |
|---|---|---|---|---|---|---|---|
| 10 | 4/3 (207) | 1.2 (204) | 4/3 (46) | 1.25 (4) | | | |
| 11 | 4/3 (1022) | 1.2 (2737) | 4/3 (1011) | 1.25 (173) | 1.2 (26) | 1.1667 (2) | 1.2 (1) |
| 12 (partial, 12131) | 4/3 (2135) | 1.2 (7047) | 4/3 (2520) | 1.25 (367) | 4/3 (62) | | |
796 of the 2737 d=3 vertices at n=11 sit exactly at 6/5; NONE above, n = 10, 11, 12. The "large denominator" route is
the WRONG direction: the 4/3 mechanism needs 1/2-type (even-denominator) cuts of value 3.

## B1. Highly symmetric cubic supports beyond the exhaustive range (n0 = 18..28), half-integral, M rigid
search/absurdB/exp1_sym.py. Generalized Petersen GP(n,k) (spokes or random PMs rigid), flower snarks J5, J7.
| support | gap s=0 | gap s=0.3 |
|---|---|---|
| GP(9,2) spokes / pm0 / pm1 / pm2 | 1.1111 / 1.1429 / 1.2000 / 1.1429 | 1.0944 / 1.1033 / 1.1400 / 1.1033 |
| GP(9,4) spokes / pm0 / pm1 | 1.1111 / 1.1429 / 1.0000 | 1.0944 / 1.1033 / 1.0 |
| GP(10,3) (several M) | <= 1.1429 | <= 1.10 |
| GP(11,2) spokes | 1.0909 | 1.0727 |
| J5 (n0=20), 6 PMs | 1.1111 - 1.1429 | 1.0906 - 1.1143 |
| J7 (n0=28) pm0 | 1.0909 | 1.0784 |
Symmetry + high cyclic connectivity = many tours. Gaps FALL with size. Dead.

## B2. Mobius (twisted) square donut
Ring of k squares (theta=1/2), consecutive squares joined by 2 arms; twist = swap the two arms at one junction.
k=4: 5/4 (both), k=5: 14/11 (both). Twisting changes nothing: contracting the zero-length vertical square edges turns
the donut into a ring of "2-arm bundles" and "1/2+1/2 bundles"; parity is a single Z2 bit per junction super-vertex,
so a twist is invisible. Worst lengths k=5: horizontal edges 1, vertical 0, ONE arm pair length 3, all other arms 0.
Ring-of-bundles algebra: per unit, odd option 3a + w, even option 2a + 2w, LP 2a + w -> exactly 4/3 at a = w; the ring
saves one unit (break) -> (4k-6)/(3k-4). General ring of series gadgets: min(sum P, sum T) <= (2 sum P + sum T)/3 <=
4/3 sum L as soon as every piece obeys law 2' (2P + T <= 4L). So a ring needs a law-2' violator, nothing else.

## B3. RIGID-LIMIT law test of 2-terminal gadgets (new: earlier law scans were non-rigid / s4-subdivided)
search/absurdB/gadget_law.py. Gadget = SEP vertex minus an x=1 edge s-t; every other x=1 edge is a rigid arm.
P = Hamiltonian s-t pass, T = connected closed cover, T2 = closed cover with components at s or t (exact MILP
oracles with an auxiliary vertex z joined to s,t: P -> z-edges fixed 1; T2 -> z-edges in {0,2}; T -> no z), then
rho2 = max_l min(2P+T2)/L and rho2' = max_l min(2P+T)/L by row generation (in-out stabilised), lb = ub.
Why it matters: rho2 > 4 => prism of 3 copies beats 4/3; rho2' > 4 => ring of copies + arms beats 4/3 (B2 algebra);
both laws => every bridgeless cubic hub graph of copies <= 4/3 (ideation_2 0.2). Rigid stretching can only raise the
values, and gadgets of n = 9,10 vertices in the rigid limit lead to composites of 30-40+ vertices (no exhaustive cover).
Also: Boyd-Carr square gadgets (search/absurdB/square_gadgets.py): k squares (theta=1/2), s and t two ports, all other
ports matched by rigid arms between different squares, WL-dedup, SEP-checked after closing s-t.
Ring/law picture (own): the tight gadgets lie on the line 2P + T = 4L between the ARM (P=L, T=2L) and the 2-ARM CYCLE
(P=1.5L, T=L, = path-TSP 3/2 example in rigid form); series, parallel and ring compositions of on-line pieces stay ON
the line exactly (checked algebraically for parallel: 2P+T2 = 8 - 2P_h + 2min(P_h, 4-2P_h) = 8 for P_h <= 4/3).
A single gadget with P = 1.5L and T >= 1.05L would already give a ring > 4/3 (with arms). Crossed-square middle hub
(two 2-arm cycles in series through a square whose cheap matching pairs the two left ports): exactly ON the line
(P = 6a+w, T = 4a+2w, L = 4a+w), because it is a series composition (cycle | value-1 connection | cycle).
Results so far (all lb = ub):
| set | gadgets | max rho2 (2P+T2) | max rho2' (2P+T) |
|---|---|---|---|
| bonndata n=7 | 7 | 4 | 4 |
| bonndata n=8 | 47 | 4 | 4 |
| bonndata n=9 | 231 | 4 | 4 (77 gadgets exactly 4) |
| bonndata n=10 (partial, ~204 of ~1900) | 204 | 4 | 4 |
| square gadgets k=3 (11 classes) | 11 | 3.6 | 4 |
| square gadgets k=4 (85 SEP classes) | running | | |
Rigid stretching lifts many fractional gadgets from < 4 (non-rigid: 3.25..3.67) to EXACTLY 4, never above.
Still running at handback: search/absurdB/out/law_rigid_10_{0,1}.tsv, out/sqg_k4.tsv (logs out/law_a.log,
out/law_b.log, out/sqg_k4.log). gadget_law.py has EVEN_DENOM=1 filter ready for n=11 (B0: odd denominators useless).
