// 4-terminal child pattern oracle.  Build: gcc -O3 -shared -fPIC -o libpatterns.so patterns.c
// Input: m <= 14 vertices, metric c (int64 m*m), terms[4] (vertex ids), patterns (Omask, Amask over terminal idx 0..3).
// f(O,A) = min cost multigraph spanning all m vertices, odd set = terminals in O, every component contains a terminal of A
//        = min over partitions into path blocks (one per pair of a pairing of O) + closed blocks each containing a
//          terminal of A\O.  Output value and the multiset of metric pairs (u,v) realising it.
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

#define INF (INT64_MAX / 8)

static int M;
static const int64_t *C;
static int64_t *dp[4];   // dp[t][mask*M+j] path from term t to j covering mask
static int8_t *pr[4];
static int T[4];

static void path_dp(int ti) {
    size_t full = (size_t)1 << M;
    int64_t *d = dp[ti];
    int8_t *p = pr[ti];
    for (size_t i = 0; i < full * M; i++) { d[i] = INF; p[i] = -1; }
    int r = T[ti];
    d[((size_t)1 << r) * M + r] = 0;
    for (size_t mask = 1; mask < full; mask++) {
        if (!(mask >> r & 1)) continue;
        for (int j = 0; j < M; j++) {
            if (!(mask >> j & 1) || j == r) continue;
            size_t pm = mask ^ ((size_t)1 << j);
            int64_t best = INF; int bi = -1;
            for (int i = 0; i < M; i++) {
                int64_t v = d[pm * M + i];
                if (v >= INF) continue;
                v += C[i * M + j];
                if (v < best) { best = v; bi = i; }
            }
            d[mask * M + j] = best; p[mask * M + j] = (int8_t)bi;
        }
    }
}

static int64_t cyc(int ti, size_t B, int *arg) {  // closed tour through B rooted at T[ti]
    int r = T[ti];
    if (!(B >> r & 1)) return INF;
    if (B == ((size_t)1 << r)) { *arg = -1; return 0; }
    int64_t best = INF;
    for (int j = 0; j < M; j++) {
        if (j == r || !(B >> j & 1)) continue;
        int64_t v = dp[ti][B * M + j];
        if (v >= INF) continue;
        v += C[j * M + r];
        if (v < best) { best = v; *arg = j; }
    }
    return best;
}

static int emit_path(int ti, size_t B, int j, int *out, int k) {  // path T[ti] -> j covering B
    while (j != T[ti]) {
        int i = pr[ti][B * M + j];
        out[2 * k] = i; out[2 * k + 1] = j; k++;
        B ^= (size_t)1 << j; j = i;
    }
    return k;
}

int eval_patterns(int m, const int64_t *c, const int *terms, int np, const int *Om, const int *Am,
                  int64_t *val, int *pairs, int *npairs) {
    M = m; C = c;
    size_t full = (size_t)1 << m;
    for (int t = 0; t < 4; t++) {
        T[t] = terms[t];
        dp[t] = malloc(full * m * sizeof(int64_t)); pr[t] = malloc(full * m);
        if (!dp[t] || !pr[t]) return -1;
        path_dp(t);
    }
    int64_t *g = malloc(full * sizeof(int64_t));
    int64_t *gc = malloc(full * sizeof(int64_t));   // best single rooted block cost
    int8_t *groot = malloc(full); int8_t *gend = malloc(full);
    size_t *gch = malloc(full * sizeof(size_t));
    for (int p = 0; p < np; p++) {
        int R = Am[p] & ~Om[p];
        // single block costs
        for (size_t B = 1; B < full; B++) {
            gc[B] = INF; groot[B] = -1;
            for (int t = 0; t < 4; t++) if (R >> t & 1) {
                int a = -1; int64_t v = cyc(t, B, &a);
                if (v < gc[B]) { gc[B] = v; groot[B] = t; gend[B] = a; }
            }
        }
        g[0] = 0;
        for (size_t mask = 1; mask < full; mask++) {
            g[mask] = INF;
            if (!R) continue;
            size_t low = mask & (~mask + 1);
            size_t rest = mask ^ low;
            for (size_t s = rest;; s = (s - 1) & rest) {
                size_t B = s | low;
                if (gc[B] < INF && g[mask ^ B] < INF) {
                    int64_t v = gc[B] + g[mask ^ B];
                    if (v < g[mask]) { g[mask] = v; gch[mask] = B; }
                }
                if (s == 0) break;
            }
        }
        int O[4], no = 0;
        for (int t = 0; t < 4; t++) if (Om[p] >> t & 1) O[no++] = t;
        int64_t best = INF; size_t bB1 = 0, bB2 = 0; int bpa[4] = {0};
        size_t fm = full - 1;
        if (no == 0) { best = g[fm]; }
        else if (no == 2) {
            int a = O[0], b = O[1];
            size_t need = ((size_t)1 << T[a]) | ((size_t)1 << T[b]);
            for (size_t B = 1; B < full; B++) {
                if ((B & need) != need) continue;
                int64_t v = dp[a][B * M + T[b]];
                if (v >= INF || g[fm ^ B] >= INF) continue;
                v += g[fm ^ B];
                if (v < best) { best = v; bB1 = B; bpa[0] = a; bpa[1] = b; }
            }
        } else if (no == 4) {
            int prs[3][4] = {{0, 1, 2, 3}, {0, 2, 1, 3}, {0, 3, 1, 2}};
            for (int q = 0; q < 3; q++) {
                int a1 = prs[q][0], b1 = prs[q][1], a2 = prs[q][2], b2 = prs[q][3];
                size_t n1 = ((size_t)1 << T[a1]) | ((size_t)1 << T[b1]);
                size_t n2 = ((size_t)1 << T[a2]) | ((size_t)1 << T[b2]);
                for (size_t B1 = 1; B1 < full; B1++) {
                    if ((B1 & n1) != n1 || (B1 & n2)) continue;
                    int64_t v1 = dp[a1][B1 * M + T[b1]];
                    if (v1 >= INF) continue;
                    size_t rest = fm ^ B1;
                    for (size_t B2 = rest;; B2 = (B2 - 1) & rest) {
                        if ((B2 & n2) == n2) {
                            int64_t v2 = dp[a2][B2 * M + T[b2]];
                            if (v2 < INF && g[rest ^ B2] < INF) {
                                int64_t v = v1 + v2 + g[rest ^ B2];
                                if (v < best) { best = v; bB1 = B1; bB2 = B2; bpa[0] = a1; bpa[1] = b1; bpa[2] = a2; bpa[3] = b2; }
                            }
                        }
                        if (B2 == 0) break;
                    }
                }
            }
        }
        val[p] = best;
        int *out = pairs + (size_t)p * 4 * m; int k = 0;
        if (best < INF) {
            size_t used = 0;
            if (no >= 2) { k = emit_path(bpa[0], bB1, T[bpa[1]], out, k); used |= bB1; }
            if (no == 4) { k = emit_path(bpa[2], bB2, T[bpa[3]], out, k); used |= bB2; }
            size_t mask = fm ^ used;
            while (mask) {
                size_t B = gch[mask];
                int t = groot[B], e = gend[B];
                if (e >= 0) {
                    k = emit_path(t, B, e, out, k);
                    out[2 * k] = e; out[2 * k + 1] = T[t]; k++;
                }
                mask ^= B;
            }
        }
        npairs[p] = k;
    }
    for (int t = 0; t < 4; t++) { free(dp[t]); free(pr[t]); }
    free(g); free(gc); free(groot); free(gend); free(gch);
    return 0;
}
