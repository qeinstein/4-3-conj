// Exact rigid-arm 4-terminal pattern oracle.
// Build: gcc -O3 -shared -fPIC -o libporacle4.so poracle4.c
//
// Given piece G=(n, m, eu, ev, l, rigid), T-join base J0 (odd parity mask O), cycle basis (c vectors),
// terminals terms[4], active terminal mask A_mask (bits 0..3), and required partition sigma
// (n_blocks, block_mask[0..n_blocks-1] disjoint union = A_mask):
// Computes minimum cost over J in J0 ^ span(basis) and doubled edge forest T in G\(J u R) such that
//   (1) every vertex of G is connected in H = J u R u T to at least one terminal in A_mask, and
//   (2) for each b in 0..n_blocks-1, all terminals in block_mask[b] lie in the same component of H.
// Outputs mult[0..m-1] in {0, 1, 2}. Returns >= 1e290 if infeasible.

#include <stdint.h>
#include <stdlib.h>
#include <string.h>

static int fnd(int *p, int a) {
    while (p[a] != a) { p[a] = p[p[a]]; a = p[a]; }
    return a;
}

// Kruskal on contracted graph G' (K vertices, edges ceu, cev, clen sorted, indices corig).
// Restrict to vertices in mask (if mask == all_mask, all K vertices).
// Optionally merge vertices within merge_mask (if != 0) for lower bound.
static double mst_subset(int K, int mask, int ne, const int *ceu, const int *cev,
                         const double *clen, const int *corig, uint64_t *out_T) {
    int p[16];
    int target = 0;
    for (int v = 0; v < K; v++) {
        p[v] = v;
        if (mask >> v & 1) target++;
    }
    if (target <= 1) { if (out_T) *out_T = 0; return 0.0; }
    int comps = target;
    double cost = 0.0;
    uint64_t T = 0;
    for (int i = 0; i < ne && comps > 1; i++) {
        int u = ceu[i], v = cev[i];
        if (!((mask >> u & 1) && (mask >> v & 1))) continue;
        int ru = fnd(p, u), rv = fnd(p, v);
        if (ru != rv) {
            p[ru] = rv;
            comps--;
            cost += 2.0 * clen[i];
            T |= (uint64_t)1 << corig[i];
        }
    }
    if (comps > 1) return 1e290;
    if (out_T) *out_T = T;
    return cost;
}

// MST of all K vertices with all vertices in term_comp_mask merged into a single virtual node.
static double mst_all_merged(int K, int term_comp_mask, int ne, const int *ceu, const int *cev,
                             const double *clen, const int *corig, uint64_t *out_T) {
    int p[16];
    int first_t = -1;
    int comps = K;
    for (int v = 0; v < K; v++) {
        p[v] = v;
        if (term_comp_mask >> v & 1) {
            if (first_t < 0) first_t = v;
            else { p[v] = first_t; comps--; }
        }
    }
    if (first_t < 0) return 1e290;
    double cost = 0.0;
    uint64_t T = 0;
    for (int i = 0; i < ne && comps > 1; i++) {
        int ru = fnd(p, ceu[i]), rv = fnd(p, cev[i]);
        if (ru != rv) {
            p[ru] = rv;
            comps--;
            cost += 2.0 * clen[i];
            T |= (uint64_t)1 << corig[i];
        }
    }
    if (comps > 1) return 1e290;
    if (out_T) *out_T = T;
    return cost;
}

double poracle4(int n, int m, const int *eu, const int *ev, const double *l, uint64_t rigid,
                uint64_t J0, int c, const uint64_t *basis, const int *terms, int A_mask,
                int n_blocks, const int *block_mask, const int *order, int *mult) {
    if (A_mask == 0 || n_blocks <= 0 || n > 14) return 1e290;
    double best = 1e290;
    uint64_t bestJ = 0, bestT = 0;
    uint64_t J = J0;
    double lJ = 0.0, lR = 0.0;
    for (int e = 0; e < m; e++) {
        if (J >> e & 1) lJ += l[e];
        if (rigid >> e & 1) lR += l[e];
    }

    double *mst_cache = malloc((size_t)(1 << n) * sizeof(double));
    uint64_t *t_cache = malloc((size_t)(1 << n) * sizeof(uint64_t));

    uint64_t total = (uint64_t)1 << c;
    for (uint64_t k = 0; k < total; k++) {
        if (k) {
            int b = __builtin_ctzll(k);
            uint64_t flip = basis[b];
            uint64_t on = flip & ~J, off = flip & J;
            while (on) { int e = __builtin_ctzll(on); lJ += l[e]; on &= on - 1; }
            while (off) { int e = __builtin_ctzll(off); lJ -= l[e]; off &= off - 1; }
            J ^= flip;
        }
        double lRJ = 0.0;
        uint64_t rj = rigid & J;
        while (rj) { int e = __builtin_ctzll(rj); lRJ += l[e]; rj &= rj - 1; }
        double cost_base = lJ + 2.0 * (lR - lRJ);
        if (cost_base >= best) continue;

        // Connected components of J | rigid
        int p[16];
        for (int v = 0; v < n; v++) p[v] = v;
        uint64_t JR = J | rigid;
        uint64_t tmp = JR;
        while (tmp) {
            int e = __builtin_ctzll(tmp); tmp &= tmp - 1;
            int ru = fnd(p, eu[e]), rv = fnd(p, ev[e]);
            if (ru != rv) p[ru] = rv;
        }
        int cid[16], K = 0;
        int rep[16];
        for (int v = 0; v < n; v++) {
            int r = fnd(p, v);
            int found = -1;
            for (int i = 0; i < K; i++) if (rep[i] == r) { found = i; break; }
            if (found < 0) { found = K; rep[K++] = r; }
            cid[v] = found;
        }

        // Build contracted edges in increasing l order
        int ceu[64], cev[64], corig[64], ne = 0;
        double clen[64];
        for (int i = 0; i < m; i++) {
            int e = order[i];
            if (JR >> e & 1) continue;
            int u = cid[eu[e]], v = cid[ev[e]];
            if (u != v) {
                ceu[ne] = u; cev[ne] = v; clen[ne] = l[e]; corig[ne] = e; ne++;
            }
        }

        int term_comp_mask = 0;
        for (int ti = 0; ti < 4; ti++) {
            if (A_mask >> ti & 1) term_comp_mask |= (1 << cid[terms[ti]]);
        }

        // Fast global lower bound: all active terminals merged
        uint64_t T_lb = 0;
        double lb_mst = mst_all_merged(K, term_comp_mask, ne, ceu, cev, clen, corig, &T_lb);
        if (lb_mst > 1e200 || cost_base + lb_mst >= best) continue;

        // Case 1: n_blocks == |A_mask| (all singletons) -> lb_mst is EXACT!
        int a_pop = __builtin_popcount(A_mask);
        if (n_blocks == a_pop) {
            best = cost_base + lb_mst; bestJ = J; bestT = T_lb;
            continue;
        }

        // Collapse blocks that already share a component in J u rigid
        int cb_mask[4] = {0};
        int nb = 0;
        for (int b = 0; b < n_blocks; b++) {
            int cm = 0;
            for (int ti = 0; ti < 4; ti++) {
                if (block_mask[b] >> ti & 1) cm |= (1 << cid[terms[ti]]);
            }
            cb_mask[nb++] = cm;
        }
        // Merge overlapping cb_masks
        int merged = 1;
        while (merged) {
            merged = 0;
            for (int i = 0; i < nb && !merged; i++) {
                for (int j = i + 1; j < nb && !merged; j++) {
                    if (cb_mask[i] & cb_mask[j]) {
                        cb_mask[i] |= cb_mask[j];
                        cb_mask[j] = cb_mask[--nb];
                        merged = 1;
                    }
                }
            }
        }

        // Case 2: nb == 1 -> whole contracted graph must be connected
        int all_k = (1 << K) - 1;
        if (nb == 1) {
            uint64_t T1 = 0;
            double m1 = mst_subset(K, all_k, ne, ceu, cev, clen, corig, &T1);
            if (m1 < 1e200 && cost_base + m1 < best) {
                best = cost_base + m1; bestJ = J; bestT = T1;
            }
            continue;
        }

        // General case: nb in {2, 3} (note a_pop <= 4 and n_blocks < a_pop => n_blocks <= 3)
        // A valid forest has components partitioning {0..K-1} into r <= nb groups, each a union of >=1 cb_masks.
        // We compute mst_cache[U] lazily for any U needed.
        int nmasks = 1 << K;
        for (int i = 0; i < nmasks; i++) mst_cache[i] = -2.0;
        #define GET_MST(U, val_out, T_out) do { \
            if (mst_cache[(U)] < -1.5) { \
                uint64_t _t = 0; \
                double _v = mst_subset(K, (U), ne, ceu, cev, clen, corig, &_t); \
                mst_cache[(U)] = (_v > 1e200) ? -1.0 : _v; \
                t_cache[(U)] = _t; \
            } \
            val_out = mst_cache[(U)]; \
            T_out = t_cache[(U)]; \
        } while (0)

        // First check 1-group (all cb_masks connected together)
        {
            double m1; uint64_t T1;
            GET_MST(all_k, m1, T1);
            if (m1 >= 0.0 && cost_base + m1 < best) {
                best = cost_base + m1; bestJ = J; bestT = T1;
            }
        }

        int non_term_mask = all_k & ~term_comp_mask;
        int nt_verts[16], n_nt = 0;
        for (int v = 0; v < K; v++) if (non_term_mask >> v & 1) nt_verts[n_nt++] = v;

        // Enumerate 2-group splits of cb_masks (if nb == 2: 1 pair; if nb == 3: 3 pairs)
        int n_pairs = (nb == 2) ? 1 : 3;
        int pA[3], pB[3];
        if (nb == 2) {
            pA[0] = cb_mask[0]; pB[0] = cb_mask[1];
        } else {
            pA[0] = cb_mask[0] | cb_mask[1]; pB[0] = cb_mask[2];
            pA[1] = cb_mask[0] | cb_mask[2]; pB[1] = cb_mask[1];
            pA[2] = cb_mask[1] | cb_mask[2]; pB[2] = cb_mask[0];
        }
        int sub_tot = 1 << n_nt;
        for (int pi = 0; pi < n_pairs; pi++) {
            for (int sm = 0; sm < sub_tot; sm++) {
                int addA = 0, addB = 0;
                for (int q = 0; q < n_nt; q++) {
                    if (sm >> q & 1) addA |= (1 << nt_verts[q]);
                    else addB |= (1 << nt_verts[q]);
                }
                int uA = pA[pi] | addA, uB = pB[pi] | addB;
                double vA, vB; uint64_t tA, tB;
                GET_MST(uA, vA, tA);
                if (vA < 0.0 || cost_base + vA >= best) continue;
                GET_MST(uB, vB, tB);
                if (vB < 0.0) continue;
                double tot = cost_base + vA + vB;
                if (tot < best) { best = tot; bestJ = J; bestT = tA | tB; }
            }
        }

        // If nb == 3, also enumerate 3-group splits of non_term_mask
        if (nb == 3) {
            int p3 = 1;
            for (int q = 0; q < n_nt; q++) p3 *= 3;
            for (int code = 0; code < p3; code++) {
                int u0 = cb_mask[0], u1 = cb_mask[1], u2 = cb_mask[2];
                int tmpc = code;
                for (int q = 0; q < n_nt; q++) {
                    int r3 = tmpc % 3; tmpc /= 3;
                    if (r3 == 0) u0 |= (1 << nt_verts[q]);
                    else if (r3 == 1) u1 |= (1 << nt_verts[q]);
                    else u2 |= (1 << nt_verts[q]);
                }
                double v0, v1, v2; uint64_t t0, t1, t2;
                GET_MST(u0, v0, t0);
                if (v0 < 0.0 || cost_base + v0 >= best) continue;
                GET_MST(u1, v1, t1);
                if (v1 < 0.0 || cost_base + v0 + v1 >= best) continue;
                GET_MST(u2, v2, t2);
                if (v2 < 0.0) continue;
                double tot = cost_base + v0 + v1 + v2;
                if (tot < best) { best = tot; bestJ = J; bestT = t0 | t1 | t2; }
            }
        }
        #undef GET_MST
    }

    free(mst_cache);
    free(t_cache);
    if (best > 1e200) return best;
    for (int e = 0; e < m; e++) {
        if (bestJ >> e & 1) mult[e] = 1;
        else if ((rigid >> e & 1) || (bestT >> e & 1)) mult[e] = 2;
        else mult[e] = 0;
    }
    return best;
}
