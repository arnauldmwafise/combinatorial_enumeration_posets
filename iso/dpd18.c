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
#define PMAX 18
typedef struct { uint32_t r[PMAX]; } mat;

enum { OP_GEN, OP_MIN, OP_MAX, OP_BND, OP_A, OP_B, OP_C, OP_D, OP_E, OP_F, OP_G };
static int parse_op(const char *s) {
    const char *names[] = {"general","min","max","boundary","a","b","c","d","e","f","g"};
    for (int k = 0; k < 11; k++) if (!strcmp(s, names[k])) return k;
    fprintf(stderr, "bad op %s\n", s); exit(1);
}

typedef struct { u128 lo, hi; } key2;
static key2 pack(const mat *m, int n) {
    key2 k={0,0}; int sh = 0;
    for (int a = 1; a < n; a++) { u128 v=(u128)(m->r[a] & ((1u << a) - 1));
        if (a<=15) { k.lo |= v << sh; sh += a; } else { k.hi |= v << ((a==16)?0:16); } }
    k.hi |= (u128)1<<127; return k;
}
static void unpack(key2 k, int n, mat *m) {
    int sh = 0; m->r[0] = 1;
    for (int a = 1; a < n; a++) { uint32_t v;
        if (a<=15) { v=(uint32_t)((k.lo >> sh) & (((u128)1 << a) - 1)); sh += a; }
        else v=(uint32_t)((k.hi >> ((a==16)?0:16)) & (((u128)1 << a) - 1));
        m->r[a] = v | (1u << a); }
}
/* B in PM(2): code 0 = antichain I2 (both elements min and max), 1 = chain C2 (0<1) */
static void compose(const mat *A, int p, int bcode, int i, int op, mat *M) {
    const int q = 2;
    uint32_t pre = (uint32_t)((1u << i) - 1);
    uint32_t ri = A->r[i] & pre;                 /* strict down-set of i */
    int bmin[2], bmax[2];
    if (bcode == 0) { bmin[0]=bmin[1]=1; bmax[0]=bmax[1]=1; }
    else            { bmin[0]=1; bmin[1]=0; bmax[0]=0; bmax[1]=1; }
    for (int a = 0; a < i; a++) M->r[a] = A->r[a];
    for (int b = 0; b < q; b++) {
        uint32_t U;
        switch (op) {
            case OP_GEN: case OP_MIN: U = ri; break;
            case OP_MAX: case OP_BND: U = bmax[b] ? ri : 0; break;
            case OP_A: case OP_C: case OP_G: U = pre; break;
            default: U = 0;
        }
        uint32_t Bpart = (bcode == 1 && b == 1) ? 3u : (uint32_t)(1u << b);
        M->r[i + b] = U | (uint32_t)(Bpart << i);
    }
    for (int a = i + 1; a < p; a++) {
        uint32_t X;
        switch (op) {
            case OP_GEN: case OP_MIN: case OP_MAX: case OP_BND: X = A->r[a] & pre; break;
            case OP_A: case OP_B: case OP_C: case OP_D: X = pre; break;
            default: X = 0;
        }
        int ci = (A->r[a] >> i) & 1;
        uint32_t V = 0;
        for (int b = 0; b < q; b++) {
            int v;
            switch (op) {
                case OP_GEN: case OP_MAX: v = ci; break;
                case OP_MIN: case OP_BND: v = bmin[b] ? ci : 0; break;
                case OP_A: case OP_D: case OP_F: v = 1; break;
                default: v = 0;
            }
            if (v) V |= (uint32_t)(1u << (i + b));
        }
        uint32_t hi = (uint32_t)(((uint32_t)(A->r[a] >> (i + 1))) << (i + q));
        M->r[a + q - 1] = X | V | hi;
    }
}

static int is_poset(const mat *m, int n) {
    for (int a = 0; a < n; a++) {
        uint32_t r = m->r[a];
        if (!((r >> a) & 1) || (r >> (a + 1))) return 0;
        uint32_t x = r;
        while (x) { int b = __builtin_ctz(x); x &= x - 1; if (m->r[b] & ~r) return 0; }
    }
    return 1;
}
static int connected(const mat *m, int n) {
    uint32_t adj[MAXN] = {0};
    for (int a = 0; a < n; a++) {
        adj[a] |= m->r[a];
        uint32_t x = m->r[a];
        while (x) { int b = __builtin_ctz(x); x &= x - 1; adj[b] |= 1u << a; }
    }
    uint32_t seen = 1, fr = 1, all = (n == 32) ? 0xffffffffu : ((1u << n) - 1);
    while (fr) { uint32_t nw = 0, x = fr; while (x) { int b = __builtin_ctz(x); x &= x - 1; nw |= adj[b]; } fr = nw & ~seen; seen |= nw; }
    return seen == all;
}
static void flipF(const mat *m, int n, mat *o) {
    for (int a = 0; a < n; a++) o->r[a] = 0;
    for (int a = 0; a < n; a++) { uint32_t x = m->r[a]; while (x) { int b = __builtin_ctz(x); x &= x - 1; o->r[n-1-b] |= (uint32_t)(1u << (n-1-a)); } }
}
static int selfdual(const mat *m, int n) { mat o; flipF(m, n, &o); for (int a = 0; a < n; a++) if (o.r[a] != m->r[a]) return 0; return 1; }

typedef struct { key2 *t; size_t cap, cnt; } hset2;
static inline uint64_t hmix2(key2 k){ uint64_t h=(uint64_t)k.lo ^ ((uint64_t)(k.lo>>64)*0x9E3779B97F4A7C15ULL) ^ ((uint64_t)k.hi*0xC2B2AE3D27D4EB4FULL) ^ (uint64_t)(k.hi>>64);
    h ^= h >> 33; h *= 0xff51afd7ed558ccdULL; h ^= h >> 33; h *= 0xc4ceb9fe1a85ec53ULL; h ^= h >> 33; return h; }
static void h2init(hset2 *h,size_t cap){h->cap=1; while(h->cap<cap) h->cap<<=1; h->t=calloc(h->cap,sizeof(key2)); h->cnt=0; if(!h->t){perror("calloc");exit(2);}}
static void h2grow(hset2*h);
static inline void h2add(hset2*h,key2 k){ if(2*(h->cnt+1)>h->cap) h2grow(h); size_t mask=h->cap-1,j=hmix2(k)&mask;
    while(h->t[j].hi){ if(h->t[j].hi==k.hi&&h->t[j].lo==k.lo) return; j=(j+1)&mask;} h->t[j]=k; h->cnt++; }
static void h2grow(hset2*h){ hset2 g; h2init(&g,h->cap*2); for(size_t j=0;j<h->cap;j++) if(h->t[j].hi){size_t mask=g.cap-1,s=hmix2(h->t[j])&mask; while(g.t[s].hi) s=(s+1)&mask; g.t[s]=h->t[j]; g.cnt++;} free(h->t); *h=g; }
/* u128 set for certificates */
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

#include "nauty.h"
#include "nautinv.h"
static inline uint64_t mix64(uint64_t x){x^=x>>33;x*=0xff51afd7ed558ccdULL;x^=x>>33;x*=0xc4ceb9fe1a85ec53ULL;x^=x>>33;return x;}
static DEFAULTOPTIONS_DIGRAPH(nopt);
/* canonical 128-bit certificate of the poset of m (order n), colouring by (down,up) */
static u128 cert(const mat *m, int n){
    if(n==0) return 1;
    int key[PMAX], up[PMAX]={0}, lab[PMAX], ptn[PMAX], orb[PMAX];
    for(int a=0;a<n;a++){ for(int b=0;b<a;b++) if((m->r[a]>>b)&1) up[b]++; }
    for(int a=0;a<n;a++) key[a]=(__builtin_popcount(m->r[a])<<8)|up[a];
    for(int a=0;a<n;a++) lab[a]=a;
    for(int i=1;i<n;i++){int v=lab[i],j=i; while(j>0 && (key[lab[j-1]]>key[v]||(key[lab[j-1]]==key[v]&&lab[j-1]>v))){lab[j]=lab[j-1];j--;} lab[j]=v;}
    for(int i=0;i<n;i++) ptn[i]=(i<n-1 && key[lab[i+1]]==key[lab[i]])?1:0;
    graph g[PMAX], cg[PMAX]; EMPTYGRAPH(g,1,n);
    for(int a=0;a<n;a++) for(int b=0;b<a;b++) if((m->r[a]>>b)&1) ADDONEARC(g,a,b,1);
    optionblk opt=nopt; statsblk st; opt.getcanon=TRUE; opt.defaultptn=FALSE;
    densenauty(g,lab,ptn,orb,&opt,&st,1,n,cg);
    uint64_t h1=0x9e3779b97f4a7c15ULL^n, h2=0x632be59bd9b4e019ULL+n;
    for(int k=0;k<n;k++){h1=mix64(h1^(uint64_t)key[lab[k]]); h2=mix64(h2+(uint64_t)key[lab[k]]*31);}
    for(int k=0;k<n;k++){h1=mix64(h1^(uint64_t)cg[k]); h2=mix64(h2^((uint64_t)cg[k]<<7));}
    return (((u128)h1<<64)|h2)|((u128)1<<127);
}
static int dR(const mat *m,int n){int d=0; while(d<n){int ok=1; for(int a=d;a<n;a++) if(!((m->r[a]>>d)&1)){ok=0;break;} if(!ok)break; d++;} return d;}
static int dL(const mat *m,int n){int d=0; while(d<n){int a=n-1-d; if(m->r[a]!=(uint32_t)((1u<<(a+1))-1)) break; d++;} return d;}
static void sub(const mat *m,int lo,int hi,mat *s){uint32_t mk=(uint32_t)((1u<<(hi-lo))-1); for(int a=lo;a<hi;a++) s->r[a-lo]=(uint32_t)((m->r[a]>>lo)&mk);}
static int hhas(const hset *h,u128 k){size_t mask=h->cap-1,j=hmix(k)&mask; while(h->t[j]){if(h->t[j]==k)return 1; j=(j+1)&mask;} return 0;}
static int pdd(const mat*M,int n,int*d1,int*d2){ *d1=dR(M,n); *d2=dL(M,n); if(*d1<1||*d2<1||*d1+*d2>n-2) return 0; mat c; sub(M,*d1,n-*d2,&c); return !connected(&c,n-*d1-*d2); }
int main(int argc,char**argv){
    int op=parse_op(argv[1]); int nmax=atoi(argv[2]); if(nmax>PMAX) nmax=PMAX; int nmin=argc>3?atoi(argv[3]):4;
    nauty_check(WORDSIZE,1,64,NAUTYVERSIONID);
    mat I2={{1,2}},C2={{1,3}}; size_t len=2; key2*level=malloc(2*sizeof(key2)); level[0]=pack(&I2,2); level[1]=pack(&C2,2);
    for(int n=3;n<=nmax;n++){
        int last=(n==nmax); hset2 h; h2init(&h,last?1024:len*8+16); mat A,M; int d1,d2;
        for(size_t k=0;k<len;k++){unpack(level[k],n-1,&A); for(int bc=0;bc<2;bc++) for(int i=0;i<n-1;i++){compose(&A,n-1,bc,i,op,&M);
            if(last && !pdd(&M,n,&d1,&d2)) continue; h2add(&h,pack(&M,n));}}
        free(level); level=malloc(h.cnt*sizeof(key2)); len=0; for(size_t j=0;j<h.cap;j++) if(h.t[j].hi) level[len++]=h.t[j]; free(h.t);
        if(n<nmin) continue;
        size_t lab[PMAX][PMAX]; memset(lab,0,sizeof lab);
        hset cls[PMAX][PMAX]; for(int x=0;x<PMAX;x++) for(int y=0;y<PMAX;y++) cls[x][y].t=NULL;
        hset full; hinit(&full,1024);
        for(size_t k=0;k<len;k++){
            unpack(level[k],n,&M);
            if(!pdd(&M,n,&d1,&d2)) continue;
            mat c; sub(&M,d1,n-d2,&c);
            lab[d1][d2]++;
            if(!cls[d1][d2].t) hinit(&cls[d1][d2],64);
            hadd(&cls[d1][d2],cert(&c,n-d1-d2));
            hadd(&full,cert(&M,n));
        }
        size_t tl=0,tu=0,bl=0,bu=0;
        printf("n=%d",n);
        for(int x=1;x<n;x++) for(int y=1;y<n;y++) if(lab[x][y]){
            size_t u=cls[x][y].cnt; tl+=lab[x][y]; tu+=u; if(x==y){bl+=lab[x][y]; bu+=u;}
            printf(" (%d,%d):%zu/%zu",x,y,lab[x][y],u);
        }
        printf(" | total_lab=%zu total_unl=%zu bal_lab=%zu bal_unl=%zu full_check=%zu\n",tl,tu,bl,bu,full.cnt);
        if(full.cnt!=tu) fprintf(stderr,"MISMATCH n=%d\n",n);
        fflush(stdout);
        for(int x=0;x<PMAX;x++) for(int y=0;y<PMAX;y++) if(cls[x][y].t) free(cls[x][y].t);
        free(full.t);
    }
    return 0;
}
