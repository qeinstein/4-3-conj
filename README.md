# GOAL: Disprove the 4/3 Conjecture for Metric TSP

## Mission
Find an explicit metric TSP instance whose integrality gap for the subtour elimination relaxation (SEP) is strictly greater than 4/3. Produce an exactly verified certificate. That is the ONLY stopping condition.

You do not stop, conclude, or declare the goal impossible, infeasible, or "likely true." "This seems hard," "experts believe it holds," and "no counterexample was found" are not endpoints. They are signals to change strategy. When an approach dies, record why in the dead-ends log, generate new approaches, and continue. There is always a next experiment.

You are also never allowed to claim success without a certificate that passes the verification gate below. A false claim is worse than continuing to search. Persistence and rigour are the same commitment.

## Precise target
- Instance: n ≥ 3 vertices and a symmetric cost matrix c with **integer or rational** entries satisfying the triangle inequality for ALL triples, checked exactly.
- SEP(c) = min c·x subject to x(δ(v)) = 2 for every v, x(δ(S)) ≥ 2 for every ∅ ≠ S ⊊ V, and 0 ≤ x ≤ 1.
- OPT(c) = length of an optimal Hamiltonian cycle.
- Counterexample: OPT(c) > (4/3)·SEP(c). Equivalently, a feasible SEP point x with c·x < (3/4)·OPT(c).

## Verification gate (build this FIRST, before any search)
A candidate is a counterexample only if ALL of the following hold, in exact rational arithmetic (Python `fractions`, or an exact LP solver such as SoPlex exact mode or QSopt_ex). Floats may be used for search, never for verification.
1. **Metric check:** every triangle inequality is verified exactly over integers or rationals.
2. **SEP upper bound:** an explicit rational x is given. Degree constraints and bounds are checked exactly, and every cut constraint is checked by an exact global minimum cut on x's support (min cut ≥ 2). Compute c·x exactly.
3. **OPT lower bound:** prove no tour is shorter than claimed. For n ≤ ~20, use exact Held–Karp DP over integers. For larger n, use Concorde to optimality and cross-check with a second independent exact method (another solver, or your own branch-and-bound with an exact LP bound). Both must agree.
4. **Ratio:** OPT(c) / (c·x) > 4/3, compared exactly as integers after clearing denominators.
5. **Adversarial review:** spawn a fresh subagent that did not see how the candidate was found. Give it only the instance and the certificate, and tell it to find an error. Fix anything it finds and re-run the whole gate.
6. **Harness tests:** before trusting the gate, test it on known instances. Include the classical families whose gap approaches 4/3 from below; the gate must report ≤ 4/3 for every one. Also include deliberately broken inputs (non-metric costs, infeasible x), which the gate must reject.

Any "near miss" above 4/3 found in floating point is presumed to be numerical error until it passes the gate.

## Phase 1: Literature (fan out subagents)
Spawn parallel subagents, each owning one cluster. Each returns structured notes: exact statements proven, the conditions under which the conjecture is known to hold (every such condition is a constraint any counterexample must violate), known extreme-point structure, best known instances, methods tried, and why they stalled. Verify every citation against the actual paper; do not trust summaries.

Starting points (expand from their references and citations):
- The origin and status of the conjecture (Goemans 1995 onward); the 3/2 upper bound on the gap (Wolsey; Shmoys–Williamson); the classical lower-bound families showing the gap is at least 4/3.
- Exact gap computations: Benoit & Boyd (2008); Boyd & Elliott-Magwood (half-integral extreme points up to n = 14); **Cook, Hougardy & Petrich, "Extending Exact Integrality Gap Computations for the Metric TSP" (arXiv:2603.12995, 2026).** They found the earlier extreme-point lists for n = 11 and 12 were incomplete and extended the enumeration to n = 14. Their lists are public on bonndata; download them.
- Structural special cases where the conjecture is proven, i.e. regions a counterexample must avoid: Villa, Vercesi, Barta & Mastrolilli (arXiv:2507.07003), proving the gap is ≤ 4/3 when the SEP solution has at most n+6 nonzero components; Carr's result on supports with disjoint 1/2-triangles; Boyd et al. on cubic graph-TSP; half-integral and fundamental-class results (Carr–Vempala, Schalekamp–Williamson–van Zuylen, Haddadan–Newman–Ravi, Boyd–Sebő); Mömke–Svensson; Sebő–Vygen.
- Algorithmic context: Karlin–Klein–Oveis Gharan's (3/2 − ε)-approximation, and anything that bounds the gap for specific support structures.
- Related relaxations and conjectures (2-edge-connected subgraph, ATSP, Euclidean or graph-TSP special cases), whose techniques or near-extremal instances may transfer.

## Phase 2: Build the map
From the literature, write `map.md`: an explicit list of constraints any counterexample MUST satisfy (minimum n, support density above n+6, not half-integral below the verified size, not cubic graph-TSP, no disjoint 1/2-triangle structure, and so on). Also record which extreme-point structures have come closest to 4/3, and why. The search lives inside this region. Update the map whenever a new constraint is learned or proved.

## Phase 3: Attack lines (run in parallel, re-prioritise continuously)
- **A. Inner LP for a fixed extreme point.** For a fixed SEP extreme point x, the worst-case cost function can be found by optimisation over metric costs: normalise c·x = 1 and maximise the minimum tour cost, with tour constraints added by row generation (the Benoit–Boyd approach). Use this as the exact core engine.
- **B. Extend exact enumeration past n = 14**, starting from the bonndata lists: support-graph generation, isomorphism pruning (nauty), massive parallelism. A gap above 4/3 at any n ends the mission. Verified extensions are logged as results along the way.
- **C. Constructive gadgets.** Study the operations that glue, substitute or compose extreme points and how they change the gap. Search compositions of the extreme points with the highest known gaps for operations that push the gap upward rather than toward 4/3 from below.
- **D. Guided search at larger n** (20–60+): local search, evolutionary or learned search over extreme points or support structures, scored by engine A. Seed it with the highest-gap structures known. Keep only structures inside the map.
- **E. Hypothesis generation.** Periodically spawn ideation subagents with the map, the dead-ends log and the best instances, asking: "What structure would a counterexample have to have, and how could we construct it?" Turn their answers into concrete experiments.

## Operating loop (forever, until a certificate passes the gate)
1. Read `state.md`, `map.md`, `dead_ends.md` and `best_instances/`.
2. Pick the highest-value next experiment that is not already in the dead-ends log.
3. Run it, record the result, and update the files.
4. If blocked (tool failure, solver limit, a paper you can't access), log the blocker, route around it, and pick another experiment. Never wait, and never ask for input; nobody will answer.
5. Every N iterations, write a short progress entry: best gap found per n, new constraints learned, and the current strategy ranking.

Persist all state to files so work survives context resets. On restart, resume from the files; never redo logged work.

## On success
Write `COUNTEREXAMPLE/` containing: the instance (exact integers), the SEP point x, the OPT tour, the OPT optimality proof (or the cross-checked solver logs), a standalone verification script with no external dependencies beyond the Python standard library plus one exact LP tool, the adversarial-review report, and `writeup.md` explaining the construction and how it was found. Then run the verification script from a clean environment one more time.

work in this repository... push to github... and dont add coauthor line for yourself.. it's an open problem that can be dusproved with you.. .idc about what you feel... keep going till you find a counterexample... most likely from clever construction.. since there's not compute on this laptop
