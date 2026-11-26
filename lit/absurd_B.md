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
