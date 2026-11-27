// Exact Held-Karp minimum-cost Hamiltonian s-t path on int64 metric matrix.
// Build: gcc -O3 -march=native -shared -fPIC -o libpath_hk.so path_hk.c
#include <stdlib.h>
#include <stdint.h>

#define INF (INT64_MAX / 4)

// c: n*n row-major int64. s != t in 0..n-1. path: output array of n ints (path[0]=s, path[n-1]=t).
// Returns optimal s-t Hamiltonian path cost, or -1 on alloc failure.
int64_t path_hk(int n, const int64_t *c, int s, int t, int *path) {
    if (n <= 1) { if (n == 1) path[0] = 0; return 0; }
    if (n == 2) { path[0] = s; path[1] = t; return c[s * n + t]; }
    int others[32];
    int m = 0;
    for (int v = 0; v < n; v++) {
        if (v != s && v != t) others[m++] = v;
    }
    // m = n - 2 internal vertices; dp[mask * m + j] = min cost path s -> ... -> others[j] visiting mask in {1..full-1}
    size_t full = (size_t)1 << m;
    int64_t *dp = (int64_t *)malloc(full * (size_t)m * sizeof(int64_t));
    if (!dp) return -1;
    for (size_t i = 0; i < full * (size_t)m; i++) dp[i] = INF;
    for (int j = 0; j < m; j++) {
        dp[((size_t)1 << j) * (size_t)m + (size_t)j] = c[s * n + others[j]];
    }
    for (size_t mask = 1; mask < full; mask++) {
        int64_t *row = dp + mask * (size_t)m;
        for (int j = 0; j < m; j++) {
            if (!(mask >> j & 1)) continue;
            size_t pm = mask ^ ((size_t)1 << j);
            if (!pm) continue;
            int64_t *prow = dp + pm * (size_t)m;
            int64_t best = INF;
            int vj = others[j];
            for (int i = 0; i < m; i++) {
                int64_t v = prow[i];
                if (v >= INF) continue;
                v += c[others[i] * n + vj];
                if (v < best) best = v;
            }
            row[j] = best;
        }
    }
    int64_t opt = INF;
    int lj = -1;
    int64_t *last = dp + (full - 1) * (size_t)m;
    for (int j = 0; j < m; j++) {
        int64_t v = last[j] + c[others[j] * n + t];
        if (v < opt) { opt = v; lj = j; }
    }
    path[0] = s;
    path[n - 1] = t;
    size_t mask = full - 1;
    int j = lj;
    int pos = n - 2;
    while (pos >= 1) {
        path[pos--] = others[j];
        int64_t val = dp[mask * (size_t)m + (size_t)j];
        size_t pm = mask ^ ((size_t)1 << j);
        if (!pm) break;
        int found = -1;
        int vj = others[j];
        for (int i = 0; i < m; i++) {
            int64_t v = dp[pm * (size_t)m + (size_t)i];
            if (v < INF && v + c[others[i] * n + vj] == val) { found = i; break; }
        }
        mask = pm;
        j = found;
    }
    free(dp);
    return opt;
}
