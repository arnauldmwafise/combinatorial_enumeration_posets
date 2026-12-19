/* pmgen.c -- compiled implementation of Procedure 1 (EnumerateOperadicPosets): breadth-first generation of the
 * families G_n(rule) by left growth, with hash-based deduplication ("Method A").
 *
 * Part of combinatorial_enumeration_posets (MIT licence).
 *
 * Representation: an n x n lower-triangular poset matrix M (M[a][b]=1 iff b <= a
 * in the naturally labelled poset on {0,..,n-1}) is stored as n row bitmasks
 * row[a] = { b : b <= a }.  For hashing, the strictly lower part is packed into a
 * 128-bit key (n(n-1)/2 <= 120 bits for n <= 16); unpack() restores the unit diagonal, so the
 * encoding is injective on poset matrices of a fixed order.
 *
 * usage: pmgen RULE INIT NMAX [DUMP_N [CHECK]]
 *   RULE   general | min | max | boundary | a | b | c | d | e | f | g
 *   INIT   agg  (G_2 = {I2, C2})  or  conn  (G_2 = {C2});  insertions always {I2, C2}
 *   NMAX   largest order (<= 16 because keys are 128-bit)
 *   DUMP_N print all members of order DUMP_N, one per line, rows separated by '/'
 *   CHECK  if nonzero, verify that every generated matrix is a poset matrix
 * Output: one line per n: total, connected, selfdual (= F-symmetric), selfdual_conn,
 *         and the time spent on that level.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

typedef unsigned __int128 u128;
#define MAXN 16
typedef struct { uint16_t r[MAXN]; } mat;

enum { OP_GEN, OP_MIN, OP_MAX, OP_BND, OP_A, OP_B, OP_C, OP_D, OP_E, OP_F, OP_G };
static int parse_op(const char *s) {
    const char *names[] = {"general","min","max","boundary","a","b","c","d","e","f","g"};
    for (int k = 0; k < 11; k++) if (!strcmp(s, names[k])) return k;
    fprintf(stderr, "bad op %s\n", s); exit(1);
}

static u128 pack(const mat *m, int n) {
    u128 k = 0; int sh = 0;
    for (int a = 1; a < n; a++) { k |= ((u128)(m->r[a] & ((1u << a) - 1))) << sh; sh += a; }
    return k | ((u128)1 << 127);
}
static void unpack(u128 k, int n, mat *m) {
    int sh = 0; m->r[0] = 1;
    for (int a = 1; a < n; a++) {
        m->r[a] = (uint16_t)(((k >> sh) & (((u128)1 << a) - 1)) | (1u << a)); sh += a;
    }
}

/* B in PM(2): code 0 = antichain I2 (both elements min and max), 1 = chain C2 (0<1) */
static void compose(const mat *A, int p, int bcode, int i, int op, mat *M) {
    const int q = 2;
    uint16_t pre = (uint16_t)((1u << i) - 1);
    uint16_t ri = A->r[i] & pre;                 /* strict down-set of i */
    int bmin[2], bmax[2];
    if (bcode == 0) { bmin[0]=bmin[1]=1; bmax[0]=bmax[1]=1; }
    else            { bmin[0]=1; bmin[1]=0; bmax[0]=0; bmax[1]=1; }
    for (int a = 0; a < i; a++) M->r[a] = A->r[a];
    for (int b = 0; b < q; b++) {
        uint16_t U;
        switch (op) {
            case OP_GEN: case OP_MIN: U = ri; break;
            case OP_MAX: case OP_BND: U = bmax[b] ? ri : 0; break;
            case OP_A: case OP_C: case OP_G: U = pre; break;
            default: U = 0;
        }
        uint16_t Bpart = (bcode == 1 && b == 1) ? 3u : (uint16_t)(1u << b);
        M->r[i + b] = U | (uint16_t)(Bpart << i);
    }
    for (int a = i + 1; a < p; a++) {
        uint16_t X;
        switch (op) {
            case OP_GEN: case OP_MIN: case OP_MAX: case OP_BND: X = A->r[a] & pre; break;
            case OP_A: case OP_B: case OP_C: case OP_D: X = pre; break;
            default: X = 0;
        }
        int ci = (A->r[a] >> i) & 1;
        uint16_t V = 0;
        for (int b = 0; b < q; b++) {
            int v;
            switch (op) {
                case OP_GEN: case OP_MAX: v = ci; break;
                case OP_MIN: case OP_BND: v = bmin[b] ? ci : 0; break;
                case OP_A: case OP_D: case OP_F: v = 1; break;
                default: v = 0;
            }
            if (v) V |= (uint16_t)(1u << (i + b));
        }
        uint16_t hi = (uint16_t)(((uint32_t)(A->r[a] >> (i + 1))) << (i + q));
        M->r[a + q - 1] = X | V | hi;
    }
}

static int is_poset(const mat *m, int n) {
    for (int a = 0; a < n; a++) {
        uint16_t r = m->r[a];
        if (!((r >> a) & 1) || (r >> (a + 1))) return 0;
        uint16_t x = r;
        while (x) { int b = __builtin_ctz(x); x &= x - 1; if (m->r[b] & ~r) return 0; }
    }
    return 1;
}
static int connected(const mat *m, int n) {
    uint32_t adj[MAXN] = {0};
    for (int a = 0; a < n; a++) {
        adj[a] |= m->r[a];
        uint16_t x = m->r[a];
        while (x) { int b = __builtin_ctz(x); x &= x - 1; adj[b] |= 1u << a; }
    }
    uint32_t seen = 1, fr = 1, all = (n == 32) ? 0xffffffffu : ((1u << n) - 1);
    while (fr) { uint32_t nw = 0, x = fr; while (x) { int b = __builtin_ctz(x); x &= x - 1; nw |= adj[b]; } fr = nw & ~seen; seen |= nw; }
    return seen == all;
}
static void flipF(const mat *m, int n, mat *o) {
    for (int a = 0; a < n; a++) o->r[a] = 0;
    for (int a = 0; a < n; a++) { uint16_t x = m->r[a]; while (x) { int b = __builtin_ctz(x); x &= x - 1; o->r[n-1-b] |= (uint16_t)(1u << (n-1-a)); } }
}
static int selfdual(const mat *m, int n) { mat o; flipF(m, n, &o); for (int a = 0; a < n; a++) if (o.r[a] != m->r[a]) return 0; return 1; }

/* ---- open-addressing hash set of u128 keys (0 = empty) ---- */
typedef struct { u128 *t; size_t cap, cnt; } hset;
static inline uint64_t hmix(u128 k) {
    uint64_t h = (uint64_t)k ^ ((uint64_t)(k >> 64) * 0x9E3779B97F4A7C15ULL);
    h ^= h >> 33; h *= 0xff51afd7ed558ccdULL; h ^= h >> 33; h *= 0xc4ceb9fe1a85ec53ULL; h ^= h >> 33; return h;
}
static void hinit(hset *h, size_t cap) { h->cap = 1; while (h->cap < cap) h->cap <<= 1; h->t = calloc(h->cap, sizeof(u128)); h->cnt = 0; if (!h->t) { perror("calloc"); exit(2);} }
static void hgrow(hset *h);
static inline void hadd(hset *h, u128 k) {
    if (2 * (h->cnt + 1) > h->cap) hgrow(h);
    size_t mask = h->cap - 1, j = hmix(k) & mask;
    while (h->t[j]) { if (h->t[j] == k) return; j = (j + 1) & mask; }
    h->t[j] = k; h->cnt++;
}
static void hgrow(hset *h) {
    hset g; hinit(&g, h->cap * 2);
    for (size_t j = 0; j < h->cap; j++) if (h->t[j]) { size_t mask = g.cap - 1, s = hmix(h->t[j]) & mask; while (g.t[s]) s = (s + 1) & mask; g.t[s] = h->t[j]; g.cnt++; }
    free(h->t); *h = g;
}

int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage: pmgen RULE agg|conn NMAX [DUMP_N [CHECK]]\n"); return 1; }
    int op = parse_op(argv[1]);
    int conn_init = !strcmp(argv[2], "conn");
    int nmax = atoi(argv[3]); if (nmax > MAXN) nmax = MAXN;
    int dumpN = argc > 4 ? atoi(argv[4]) : 0;
    int check = argc > 5 ? atoi(argv[5]) : 0;
    mat I2 = {{1, 2}}, C2 = {{1, 3}};
    size_t len = conn_init ? 1 : 2;
    u128 *level = malloc(len * sizeof(u128));
    if (conn_init) level[0] = pack(&C2, 2); else { level[0] = pack(&I2, 2); level[1] = pack(&C2, 2); }
    printf("n=2 total=%zu\n", len);
    for (int n = 3; n <= nmax; n++) {
        clock_t t0 = clock();
        hset h; hinit(&h, len * 8 + 16);
        mat A, M;
        for (size_t k = 0; k < len; k++) {
            unpack(level[k], n - 1, &A);
            for (int bc = 0; bc < 2; bc++)
                for (int i = 0; i < n - 1; i++) {
                    compose(&A, n - 1, bc, i, op, &M);
                    if (check && !is_poset(&M, n)) { fprintf(stderr, "NOT A POSET\n"); return 3; }
                    hadd(&h, pack(&M, n));
                }
        }
        free(level);
        level = malloc(h.cnt * sizeof(u128)); len = 0;
        for (size_t j = 0; j < h.cap; j++) if (h.t[j]) level[len++] = h.t[j];
        free(h.t);
        size_t con = 0, sd = 0, sdcon = 0;
        for (size_t k = 0; k < len; k++) {
            unpack(level[k], n, &M);
            int c = connected(&M, n), s = selfdual(&M, n);
            con += c; sd += s; sdcon += (c && s);
            if (n == dumpN) { for (int a = 0; a < n; a++) { for (int b = 0; b < n; b++) putchar((M.r[a] >> b) & 1 ? '1' : '0'); putchar(a + 1 < n ? '/' : '\n'); } }
        }
        printf("n=%d total=%zu connected=%zu selfdual=%zu selfdual_conn=%zu time=%.2fs\n", n, len, con, sd, sdcon, (double)(clock() - t0) / CLOCKS_PER_SEC);
        fflush(stdout);
    }
    return 0;
}
