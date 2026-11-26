// Subset DPs for gadget analysis. Build: gcc -O3 -shared -fPIC -o libsubsets.so subsets.c
#include <stdlib.h>
#include <stdint.h>

#define INF (INT64_MAX / 4)

// For root r, compute f[mask] = min cost closed tour through exactly the vertices in mask (mask must contain r),
// for every mask over n vertices (array of size 2^n, INF if mask lacks r). f[{r}] = 0, f[{r,a}] = 2 c[r][a].
// Also returns via parent arrays nothing (reconstruction done separately by re-running DP on small sets).
int subset_tours(int n, const int64_t *c, int r, int64_t *f) {
    size_t full = (size_t)1 << n;
    int64_t *dp = (int64_t *)malloc(full * n * sizeof(int64_t));  // dp[mask][j]: path r -> j covering mask
    if (!dp) return -1;
    for (size_t i = 0; i < full * n; i++) dp[i] = INF;
    size_t rb = (size_t)1 << r;
    dp[rb * n + r] = 0;
    for (size_t mask = 1; mask < full; mask++) {
        if (!(mask & rb)) { f[mask] = INF; continue; }
        int64_t *row = dp + mask * n;
        if (mask != rb) {
            for (int j = 0; j < n; j++) {
                if (j == r || !(mask >> j & 1)) continue;
                size_t pm = mask ^ ((size_t)1 << j);
                int64_t *prow = dp + pm * n;
                int64_t best = INF;
                for (int i = 0; i < n; i++) {
                    int64_t v = prow[i];
                    if (v >= INF) continue;
                    v += c[i * n + j];
                    if (v < best) best = v;
                }
                row[j] = best;
            }
        }
        int64_t best = (mask == rb) ? 0 : INF;
        for (int j = 0; j < n; j++) {
            if (j == r || row[j] >= INF) continue;
            int64_t v = row[j] + c[j * n + r];
            if (v < best) best = v;
        }
        f[mask] = best;
    }
    free(dp);
    return 0;
}
