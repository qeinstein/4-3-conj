// Fast exact Held-Karp TSP for search (int64 costs). Build: gcc -O2 -shared -fPIC -o libhk.so hk.c
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

#define INF (INT64_MAX / 4)

// c: n*n row-major int64. tour: output array of n ints. returns optimal length, or -1 on alloc failure.
int64_t hk(int n, const int64_t *c, int *tour) {
    if (n <= 3) {
        int64_t s = 0;
        for (int i = 0; i < n; i++) { tour[i] = i; s += c[i * n + (i + 1) % n]; }
        return s;
    }
    int m = n - 1;
    size_t full = (size_t)1 << m;
    int64_t *dp = (int64_t *)malloc(full * m * sizeof(int64_t));
    if (!dp) return -1;
    for (size_t i = 0; i < full * m; i++) dp[i] = INF;
    for (int j = 0; j < m; j++) dp[((size_t)1 << j) * m + j] = c[0 * n + j + 1];
    for (size_t mask = 1; mask < full; mask++) {
        int64_t *row = dp + mask * m;
        for (int j = 0; j < m; j++) {
            if (!(mask >> j & 1)) continue;
            size_t pm = mask ^ ((size_t)1 << j);
            if (!pm) continue;
            int64_t *prow = dp + pm * m;
            int64_t best = INF;
            const int64_t *cj = c + (j + 1);
            for (int i = 0; i < m; i++) {
                int64_t v = prow[i];
                if (v >= INF) continue;
                v += cj[(i + 1) * n];
                if (v < best) best = v;
            }
            row[j] = best;
        }
    }
    int64_t opt = INF; int lj = -1;
    int64_t *last = dp + (full - 1) * m;
    for (int j = 0; j < m; j++) {
        int64_t v = last[j] + c[(j + 1) * n];
        if (v < opt) { opt = v; lj = j; }
    }
    size_t mask = full - 1; int j = lj; int pos = n - 1;
    while (1) {
        tour[pos--] = j + 1;
        int64_t val = dp[mask * m + j];
        size_t pm = mask ^ ((size_t)1 << j);
        if (!pm) break;
        int found = -1;
        for (int i = 0; i < m; i++) {
            int64_t v = dp[pm * m + i];
            if (v < INF && v + c[(i + 1) * n + j + 1] == val) { found = i; break; }
        }
        mask = pm; j = found;
    }
    tour[0] = 0;
    free(dp);
    return opt;
}
