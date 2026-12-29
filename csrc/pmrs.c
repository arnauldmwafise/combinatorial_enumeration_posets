/* pmrs.c -- reverse-search variant of Procedure 1 (supplementary, not in the paper): reverse-search ("canonical parent")
 * enumeration of G(general), G(min), G(max) without any deduplication ("Method B").
 *
 * Part of combinatorial_enumeration_posets (MIT licence).
 *
 * Canonical parent of M in G_n (n>=3): let (j*,B*) be the lexicographically largest
 * pair (position j in 0..n-2, B in {I2,C2}) such that the contraction A of M at
 * (j,j+1) is a poset matrix and A o_j B = M.  Property (H) (docs/COMPUTATIONS.md) guarantees
 * A in G_{n-1}; independently, whenever the number of visited matrices of order n equals
 * |G_n| = S_{n-1} (Theorems 2.8, 2.14), every member has been visited exactly once.  A child M = A o_i B of A is accepted iff (i,B) = (j*,B*) and the
 * contraction at (j*,B*) equals A (automatic), so every element is visited exactly
 * once.  Memory: O(n^2) words; no hash table.
 *
 * usage: pmrs RULE NMAX [conn]   (RULE in general|min|max; 'conn' starts from {C2})
 * prints, for each n <= NMAX: total, connected, selfdual(F), selfdual&connected
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define MAXN 24
typedef struct { uint32_t r[MAXN]; } mat;
enum { OP_GEN, OP_MIN, OP_MAX };
static int OP;
static int NMAX;
static unsigned long long cnt[MAXN + 1], ccon[MAXN + 1], csd[MAXN + 1], csdc[MAXN + 1];

static void compose(const mat *A, int p, int bc, int i, mat *M) {
    uint32_t pre = (1u << i) - 1, ri = A->r[i] & pre;
    int bmin1 = (bc == 0), bmax0 = (bc == 0);        /* C2: b0 min only, b1 max only */
    for (int a = 0; a < i; a++) M->r[a] = A->r[a];
    for (int b = 0; b < 2; b++) {
        uint32_t U = ri;
        if (OP == OP_MAX && b == 0 && !bmax0) U = 0;
        uint32_t Bp = (bc == 1 && b == 1) ? 3u : (1u << b);
        M->r[i + b] = U | (Bp << i);
    }
    for (int a = i + 1; a < p; a++) {
        uint32_t X = A->r[a] & pre;
        uint32_t ci = (A->r[a] >> i) & 1u;
        uint32_t V = 0;
        if (ci) { V = 1u << i; if (!(OP == OP_MIN && !bmin1)) V |= 1u << (i + 1); }
        M->r[a + 1] = X | V | ((A->r[a] >> (i + 1)) << (i + 2));
    }
}
static int is_poset(const mat *m, int n) {
    for (int a = 0; a < n; a++) {
        uint32_t r = m->r[a];
        if (!((r >> a) & 1) || (r >> (a + 1))) return 0;
        uint32_t x = r & ~(1u << a);
        while (x) { int b = __builtin_ctz(x); x &= x - 1; if (m->r[b] & ~r) return 0; }
    }
    return 1;
}
/* contraction at (j,j+1): merged point at j; row source rr, column source cc */
static void contract(const mat *M, int n, int j, mat *A) {
    int rr = (OP == OP_MAX) ? j + 1 : j, cc = (OP == OP_MAX) ? j + 1 : j;
    uint32_t low = (1u << j) - 1;
    for (int a = 0; a < j; a++) A->r[a] = M->r[a];
    A->r[j] = (M->r[rr] & low) | (1u << j);
    for (int a = j + 2; a < n; a++) {
        uint32_t r = M->r[a];
        uint32_t bit = (r >> cc) & 1u;
        A->r[a - 1] = (r & low) | (bit << j) | ((r >> (j + 2)) << (j + 1));
    }
}
static int eq(const mat *x, const mat *y, int n) { for (int a = 0; a < n; a++) if (x->r[a] != y->r[a]) return 0; return 1; }
/* returns 1 if (j,bc) is a valid decomposition of M */
static int valid(const mat *M, int n, int j, int bc, mat *A) {
    /* quick B test: B must be the induced 2x2 block */
    int chain = (M->r[j + 1] >> j) & 1;
    if (chain != bc) return 0;
    contract(M, n, j, A);
    if (!is_poset(A, n - 1)) return 0;
    mat T; compose(A, n - 1, bc, j, &T);
    return eq(&T, M, n);
}
static int connected(const mat *m, int n) {
    uint32_t adj[MAXN] = {0};
    for (int a = 0; a < n; a++) { adj[a] |= m->r[a]; uint32_t x = m->r[a]; while (x) { int b = __builtin_ctz(x); x &= x - 1; adj[b] |= 1u << a; } }
    uint32_t seen = 1, fr = 1, all = (1u << n) - 1;
    while (fr) { uint32_t nw = 0, x = fr; while (x) { int b = __builtin_ctz(x); x &= x - 1; nw |= adj[b]; } fr = nw & ~seen; seen |= nw; }
    return seen == all;
}
static int selfdual(const mat *m, int n) {
    uint32_t o[MAXN] = {0};
    for (int a = 0; a < n; a++) { uint32_t x = m->r[a]; while (x) { int b = __builtin_ctz(x); x &= x - 1; o[n - 1 - b] |= 1u << (n - 1 - a); } }
    for (int a = 0; a < n; a++) if (o[a] != m->r[a]) return 0;
    return 1;
}
static void visit(const mat *M, int n) {
    cnt[n]++;
    int c = connected(M, n), s = selfdual(M, n);
    ccon[n] += c; csd[n] += s; csdc[n] += (c && s);
    if (n == NMAX) return;
    mat C, A;
    for (int i = n - 1; i >= 0; i--)
        for (int bc = 1; bc >= 0; bc--) {
            compose(M, n, bc, i, &C);
            /* canonical (largest) decomposition of C must be (i,bc) */
            int ok = 1;
            for (int j = n - 1; j >= i && ok; j--)
                for (int b2 = 1; b2 >= 0; b2--) {
                    if (j == i && b2 == bc) goto done;
                    if (valid(&C, n + 1, j, b2, &A)) { ok = 0; break; }
                }
        done:
            if (ok) visit(&C, n + 1);
        }
}
int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage: pmrs general|min|max NMAX [conn]\n"); return 1; }
    OP = !strcmp(argv[1], "general") ? OP_GEN : !strcmp(argv[1], "min") ? OP_MIN : OP_MAX;
    NMAX = atoi(argv[2]); if (NMAX > MAXN) NMAX = MAXN;
    mat I2 = {{1, 2}}, C2 = {{1, 3}};
    clock_t t0 = clock();
    int conn = (argc > 3 && !strcmp(argv[3], "conn"));
    if (!conn) visit(&I2, 2);
    visit(&C2, 2);
    for (int n = 2; n <= NMAX; n++)
        printf("n=%d total=%llu connected=%llu selfdual=%llu selfdual_conn=%llu\n", n, cnt[n], ccon[n], csd[n], csdc[n]);
    printf("time=%.2fs\n", (double)(clock() - t0) / CLOCKS_PER_SEC);
    return 0;
}
