// Exact rigid-arm structure oracle for small sparse graphs (gadget hunt).
// Build: gcc -O3 -shared -fPIC -o libjoracle.so joracle.c
//
// Structure = connected spanning multigraph H on supp, multiplicities: rigid edges in {1,2}, others in {0,1,2},
// vertex parities prescribed.  Every such optimum = J (a T-join, mult 1) + rigid edges not in J (mult 2) +
// a minimum spanning forest of G/(J u R) on the remaining non-rigid edges (mult 2).
//   cost(J) = l(J) + 2 l(R \ J) + 2 MST(G / (J u R)).
// J ranges over J0 xor span(cycle basis) (Gray code).  Optional extra vertex z = n joined to s and t by free
// edges usable only in the MST part (T2 mode: every component of the cover contains s or t).
#include <stdint.h>
#include <stdlib.h>

static int par[80];
static int fnd(int a) { while (par[a] != a) { par[a] = par[par[a]]; a = par[a]; } return a; }

// returns best cost; outputs mult[] (0,1,2 per edge)
double joracle(int n, int m, const int *eu, const int *ev, const double *l, uint64_t rigid,
               uint64_t J0, int c, const uint64_t *basis, int zmode, int s, int t, const int *order,
               int *mult) {
    // order: indices of edges sorted by increasing l (all edges; rigid/J ones skipped in Kruskal)
    double best = 1e300;
    uint64_t bestJ = 0, bestT = 0;
    uint64_t J = J0;
    double lJ = 0, lR = 0;
    for (int e = 0; e < m; e++) {
        if (J >> e & 1) lJ += l[e];
        if (rigid >> e & 1) lR += l[e];
    }
    uint64_t total = (uint64_t)1 << c;
    for (uint64_t k = 0; k < total; k++) {
        if (k) {
            int b = __builtin_ctzll(k);
            uint64_t flip = basis[b];
            // update lJ
            uint64_t on = flip & ~J, off = flip & J;
            while (on) { int e = __builtin_ctzll(on); lJ += l[e]; on &= on - 1; }
            while (off) { int e = __builtin_ctzll(off); lJ -= l[e]; off &= off - 1; }
            J ^= flip;
        }
        // cost lower bound prune: l(J) + 2 l(R\J)
        double lRJ = 0;
        uint64_t rj = rigid & J;
        while (rj) { int e = __builtin_ctzll(rj); lRJ += l[e]; rj &= rj - 1; }
        double cost = lJ + 2 * (lR - lRJ);
        if (cost >= best) continue;
        int nv = zmode ? n + 1 : n;
        for (int v = 0; v < nv; v++) par[v] = v;
        int comps = nv;
        uint64_t JR = J | rigid;
        uint64_t tmp = JR;
        while (tmp) {
            int e = __builtin_ctzll(tmp); tmp &= tmp - 1;
            int a = fnd(eu[e]), b = fnd(ev[e]);
            if (a != b) { par[a] = b; comps--; }
        }
        if (zmode) {
            int a = fnd(n), b = fnd(s);
            if (a != b) { par[a] = b; comps--; }
            a = fnd(n); b = fnd(t);
            if (a != b) { par[a] = b; comps--; }
        }
        uint64_t T = 0;
        for (int i = 0; i < m && comps > 1; i++) {
            int e = order[i];
            if (JR >> e & 1) continue;
            int a = fnd(eu[e]), b = fnd(ev[e]);
            if (a != b) {
                par[a] = b; comps--; cost += 2 * l[e]; T |= (uint64_t)1 << e;
                if (cost >= best) break;
            }
        }
        if (comps > 1 || cost >= best) continue;
        best = cost; bestJ = J; bestT = T;
    }
    for (int e = 0; e < m; e++) {
        if (bestJ >> e & 1) mult[e] = 1;
        else if ((rigid >> e & 1) || (bestT >> e & 1)) mult[e] = 2;
        else mult[e] = 0;
    }
    return best;
}
