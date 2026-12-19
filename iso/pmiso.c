/* pmiso.c -- isomorphism classes of the families G_n(rule) (and of all poset matrices), via nauty. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#include "nauty.h"
#include "nautinv.h"

typedef unsigned __int128 u128;
#define PMAX 16
typedef struct { uint16_t r[PMAX]; } mat;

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
    uint32_t adj[PMAX] = {0};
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


/* ---- isomorphism classes: nauty canonical form of the digraph of the strict order ----
 * Arc a -> b iff b < a (b strictly below a).  Initial ordered partition by the invariant key(v) =
 * (down-set size, up-set size), cells sorted by key; since the colouring is isomorphism-invariant and
 * the cell order is determined by the key values, the canonical graph together with the sorted key
 * sequence is a complete isomorphism invariant (as in rcount.cpp of riordan-poset-enumeration). */
static DEFAULTOPTIONS_DIGRAPH(nopt);
static inline uint64_t mix64(uint64_t z) { z += 0x9E3779B97F4A7C15ULL; z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL; return z ^ (z >> 31); }
static u128 class_hash(const mat *m, int n) {
    graph g[64], cg[64]; int lab[64], ptn[64], orbits[64]; uint64_t key[64];
    uint16_t up[PMAX] = {0};
    for (int a = 0; a < n; a++) { uint16_t x = m->r[a]; while (x) { int b = __builtin_ctz(x); x &= x - 1; up[b]++; } }
    for (int v = 0; v < n; v++) key[v] = ((uint64_t)__builtin_popcount(m->r[v]) << 8) | up[v];
    for (int v = 0; v < n; v++) lab[v] = v;
    for (int s = 1; s < n; s++) { int t = lab[s], k = s; while (k > 0 && (key[lab[k-1]] > key[t] || (key[lab[k-1]] == key[t] && lab[k-1] > t))) { lab[k] = lab[k-1]; k--; } lab[k] = t; }
    for (int k = 0; k < n; k++) ptn[k] = (k + 1 < n && key[lab[k+1]] == key[lab[k]]) ? 1 : 0;
    EMPTYGRAPH(g, 1, n);
    for (int a = 0; a < n; a++) { uint16_t x = m->r[a] & (uint16_t)~(1u << a); while (x) { int b = __builtin_ctz(x); x &= x - 1; ADDONEARC(g, a, b, 1); } }
    optionblk opt = nopt; opt.getcanon = TRUE; opt.defaultptn = FALSE; statsblk st;
    densenauty(g, lab, ptn, orbits, &opt, &st, 1, n, cg);
    uint64_t h1 = 0x243F6A8885A308D3ULL ^ (uint64_t)n, h2 = 0x13198A2E03707344ULL + (uint64_t)n;
    for (int k = 0; k < n; k++) { uint64_t v = key[lab[k]]; h1 = mix64(h1 ^ v); h2 = mix64(h2 + v * 0x9E3779B97F4A7C15ULL + (uint64_t)k); }
    for (int k = 0; k < n; k++) { uint64_t v = (uint64_t)cg[k]; h1 = mix64(h1 ^ v); h2 = mix64(h2 + (v ^ 0xA5A5A5A5A5A5A5A5ULL) + (uint64_t)k * 31); }
    return (((u128)h1) << 64 | h2) | ((u128)1 << 127);
}

/* all naturally labelled posets of order n, extending each poset of order n-1 by a new top label whose
 * strict down-set is any down-closed subset (calibration mode "all") */
static void extend_all(const u128 *lev, size_t len, int n, u128 **out, size_t *outlen) {
    size_t cap = len * 8 + 16, cnt = 0; u128 *o = malloc(cap * sizeof(u128)); mat A, M;
    for (size_t k = 0; k < len; k++) {
        unpack(lev[k], n - 1, &A);
        for (uint32_t D = 0; D < (1u << (n - 1)); D++) {
            int ok = 1; uint32_t x = D;
            while (x) { int b = __builtin_ctz(x); x &= x - 1; if ((A.r[b] & ~D) & ~(1u << b)) { ok = 0; break; } }
            if (!ok) continue;
            for (int a = 0; a < n - 1; a++) M.r[a] = A.r[a];
            M.r[n - 1] = (uint16_t)(D | (1u << (n - 1)));
            if (cnt == cap) { cap *= 2; o = realloc(o, cap * sizeof(u128)); }
            o[cnt++] = pack(&M, n);
        }
    }
    *out = o; *outlen = cnt;
}

int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage: pmiso RULE|all agg|conn NMAX [NMIN]\n"); return 1; }
    int all = !strcmp(argv[1], "all");
    int op = all ? -1 : parse_op(argv[1]);
    int conn_init = !strcmp(argv[2], "conn");
    int nmax = atoi(argv[3]); if (nmax > PMAX) nmax = PMAX;
    int nmin = argc > 4 ? atoi(argv[4]) : 1;
    nauty_check(WORDSIZE, 1, 64, NAUTYVERSIONID);
    mat I2 = {{1, 2}}, C2 = {{1, 3}}, P1 = {{1}};
    size_t len; u128 *level;
    if (all) { len = 1; level = malloc(sizeof(u128)); level[0] = pack(&P1, 1); }
    else { len = conn_init ? 1 : 2; level = malloc(len * sizeof(u128));
           if (conn_init) level[0] = pack(&C2, 2); else { level[0] = pack(&I2, 2); level[1] = pack(&C2, 2); } }
    for (int n = all ? 1 : 2; n <= nmax; n++) {
        clock_t t0 = clock();
        if (n > (all ? 1 : 2)) {
            if (all) { u128 *nl; size_t nlen; extend_all(level, len, n, &nl, &nlen); free(level); level = nl; len = nlen; }
            else {
                hset h; hinit(&h, len * 8 + 16); mat A, M;
                for (size_t k = 0; k < len; k++) { unpack(level[k], n - 1, &A);
                    for (int bc = 0; bc < 2; bc++) for (int i = 0; i < n - 1; i++) { compose(&A, n - 1, bc, i, op, &M); hadd(&h, pack(&M, n)); } }
                free(level); level = malloc(h.cnt * sizeof(u128)); len = 0;
                for (size_t j = 0; j < h.cap; j++) if (h.t[j]) level[len++] = h.t[j];
                free(h.t);
            }
        }
        if (n < nmin) continue;
        /* classes, with flags: connected, isomorphic to the dual */
        hset cls, ccls, sdcls, sdccls; hinit(&cls, 1024); hinit(&ccls, 1024); hinit(&sdcls, 1024); hinit(&sdccls, 1024);
        mat M, O; size_t con = 0;
        for (size_t k = 0; k < len; k++) {
            unpack(level[k], n, &M);
            u128 h = class_hash(&M, n);
            size_t before = cls.cnt; hadd(&cls, h);
            int c = connected(&M, n); con += c;
            if (cls.cnt != before) {                    /* first member of a new class */
                flipF(&M, n, &O);
                int sd = (class_hash(&O, n) == h);
                if (c) hadd(&ccls, h);
                if (sd) hadd(&sdcls, h);
                if (sd && c) hadd(&sdccls, h);
            }
        }
        printf("n=%d labelled=%zu labelled_conn=%zu classes=%zu classes_conn=%zu classes_selfdual=%zu classes_selfdual_conn=%zu time=%.1fs\n",
               n, len, con, cls.cnt, ccls.cnt, sdcls.cnt, sdccls.cnt, (double)(clock() - t0) / CLOCKS_PER_SEC);
        fflush(stdout);
        free(cls.t); free(ccls.t); free(sdcls.t); free(sdccls.t);
    }
    return 0;
}
