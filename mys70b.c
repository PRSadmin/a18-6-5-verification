/* mys70b.c - independent reimplementation of the 70-word exclusion search.
 *
 * Written from the technical report (sections 3-4) only, not from the
 * supplied C sources.  Per root:
 *   W  = 5-sets avoiding x,y compatible with the twenty words through x
 *   E  = 4-sets avoiding x,y compatible with the twenty words through x,
 *        meeting each of the five triples in at most one point
 *   second links = 15 pairwise compatible members of E (limit 1)
 *   D  = members of W compatible with the second link
 *   third centre p: k(p) = 20 - deg(p), options = k(p)-cliques through p
 *   terminal: 35-k clique search among candidates avoiding p
 *
 * columns: t j y K second afterK thirdOptions thirdChosen restSum nodes secs
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

typedef unsigned int u32;
typedef unsigned long long u64;
static int pc(u32 x){ return __builtin_popcount(x); }

static u32 A[15];
static u32 X = 1u<<17, Y = 1u<<16;

#define MAXW 4096
#define NWW (MAXW/64)

static u32 W[MAXW]; static int nW;
static u32 D[4096]; static int nD;
static u64 adjD[4096][NWW];
static u64 adjW[MAXW][NWW];

static u32 E[4096]; static int nE;
static u64 adjE[4096][NWW];
static u32 slink[15];

static long long second_cnt, kept_cnt, third_cnt, chosen_cnt, rest_sum, node_sum;
static int Kx;
static int nobound;
static double tscan, tbudget, tdfs;

/* ---------------- terminal clique search ------------------------------- */
static int need_words;
static int path[80];
static long long nodes;
static int curk, curp; static u32 curu[20];


/* ---------- generic colour-bounded clique enumeration ------------------- */
typedef void (*reporter)(int *path);
static u64 (*g_adj)[NWW];
static int g_n;
static reporter g_rep;
static int g_path[80];
static long long g_nodes;

static void gdfs(u64 *avail, int need, int depth, int *gpath)
{
    if (need == 0) { g_rep(gpath); return; }
    g_nodes++;
    u64 U[NWW], Q[NWW];
    memcpy(U, avail, sizeof(u64)*NWW);
    int order[MAXW]; int nord = 0; int colour = 0;
    int any = 0;
    for (int i = 0; i < NWW; i++) if (U[i]) { any = 1; break; }
    while (any) {
        colour++;
        memcpy(Q, U, sizeof(u64)*NWW);
        int q_any = 0;
        for (int i = 0; i < NWW; i++) if (Q[i]) { q_any = 1; break; }
        while (q_any) {
            int wi = 0; while (!Q[wi]) wi++;
            int v = wi*64 + __builtin_ctzll(Q[wi]);
            Q[wi] &= Q[wi]-1; U[wi] &= ~(1ULL << (v%64));
            if (colour >= need) order[nord++] = v;
            for (int k = 0; k < NWW; k++) Q[k] &= ~g_adj[v][k];
            q_any = 0;
            for (int i = 0; i < NWW; i++) if (Q[i]) { q_any = 1; break; }
        }
        any = 0;
        for (int i = 0; i < NWW; i++) if (U[i]) { any = 1; break; }
    }
    if (colour < need) return;
    u64 cur[NWW];
    memcpy(cur, avail, sizeof(u64)*NWW);
    for (int i = 0; i < NWW; i++) {
        while (cur[i]) {
            int b = __builtin_ctzll(cur[i]);
            int v = i*64 + b;
            cur[i] &= cur[i]-1;
            gpath[depth] = v;
            u64 nxt[NWW];
            for (int k = 0; k < NWW; k++) nxt[k] = cur[k] & g_adj[v][k];
            gdfs(nxt, need-1, depth+1, gpath);
        }
    }
}

static void report_found(int *path)
{
    (void)path;
    printf("FOUND");
    for (int h = 0; h < 5; h++) printf(" %u", (7u<<(3*h)) | Y | X);
    for (int a = 0; a < 15; a++) printf(" %u", A[a] | X);
    for (int a = 0; a < 15; a++) printf(" %u", slink[a] | Y);
    for (int a = 0; a < curk; a++) printf(" %u", curu[a] | (1u<<curp));
    for (int a = 0; a < need_words; a++) printf(" %u", D[path[a]]);
    printf("\n");
    exit(0);
}

static void dfs(u64 *avail, int need, int depth)
{
    g_adj = adjD; g_n = nD; g_rep = report_found; g_nodes = 0;
    int gp[80]; gdfs(avail, need, 0, gp);
    nodes += g_nodes;
}

/* allowed candidates (indices into W) for one option */
static u64 allowed[NWW];
static int qlist[16][MAXW]; static int qn[16];

static void terminal(int p, int k, u32 *u)
{
    double _t0 = (double)clock()/CLOCKS_PER_SEC;
    memset(allowed, 0, sizeof allowed);
    for (int i = 0; i < 16; i++) qn[i] = 0;
    for (int i = 0; i < nD; i++) {
        u32 v = D[i];
        if (v >> p & 1) continue;
        int ok = 1;
        for (int a = 0; a < k && ok; a++) if (pc(u[a] & v) > 2) ok = 0;
        if (!ok) continue;
        allowed[i/64] |= 1ULL << (i%64);
        for (u32 m = v; m; m &= m-1) qlist[__builtin_ctz(m)][qn[__builtin_ctz(m)]++] = i;
    }
    int ng = 0;
    for (int i = 0; i < NWW; i++) ng += __builtin_popcountll(allowed[i]);
    rest_sum += ng;
    tscan += (double)clock()/CLOCKS_PER_SEC - _t0;
    double _t1 = (double)clock()/CLOCKS_PER_SEC;
    int budget = 0;
    for (int q = 0; q < 16; q++) {
        if (q == p) continue;
        u32 cls[33]; int l = 0, full = 0;
        for (int a = 0; a < qn[q]; a++) {
            u32 v = W[qlist[q][a]];
            int h = 0;
            for (; h < l; h++) if (pc(cls[h] & v) >= 3) { cls[h] &= v; break; }
            if (h == l) { if (l == 32) { full = 1; break; } cls[l++] = v; }
        }
        int cap = 20 - (q != 15);
        for (int a = 0; a < 15; a++) cap -= (A[a] >> q) & 1;
        for (int a = 0; a < 15; a++) cap -= (slink[a] >> q) & 1;
        for (int a = 0; a < k; a++) cap -= (u[a] >> q) & 1;
        budget += full ? cap : (l < cap ? l : cap);
    }
    tbudget += (double)clock()/CLOCKS_PER_SEC - _t1;
    if (!nobound && budget < 5*(35-k)) return;
    double _t2 = (double)clock()/CLOCKS_PER_SEC;
    need_words = 35-k; curk = k; curp = p;
    for (int a = 0; a < k; a++) curu[a] = u[a];
    nodes = 0;
    u64 av[NWW]; memcpy(av, allowed, sizeof av);
    dfs(av, need_words, 0);
    node_sum += nodes;
    tdfs += (double)clock()/CLOCKS_PER_SEC - _t2;
}

/* ---------------- third-link options ----------------------------------- */
typedef struct { u32 w[20]; } Opt;
typedef struct { int p, k; int off, n; } Branch;
static Branch br[16]; static int nb;
static Opt *optbuf; static int optcap, optn;

static u32 omask[4096]; static int onc;
static u64 adjO[4096][NWW];
static int ord[20];

static int optk;
static void opt_report(int *path)
{
    if (optn == optcap) { optcap = optcap? optcap*2 : 4096;
        optbuf = realloc(optbuf, (size_t)optcap*sizeof(Opt));
        if (!optbuf) { fprintf(stderr,"oom\n"); exit(2); } }
    for (int a = 0; a < optk; a++) optbuf[optn].w[a] = omask[path[a]];
    optn++;
}

static void third_stage(void)
{
    nD = 0;
    for (int i = 0; i < nW; i++) {
        u32 v = W[i]; int ok = 1;
        for (int a = 0; a < 15 && ok; a++) if (pc(v & slink[a]) > 2) ok = 0;
        if (ok && nD < 4096) D[nD++] = v;
    }
    for (int i = 0; i < nD; i++) {
        memset(adjD[i], 0, sizeof(u64)*NWW);
        for (int j2 = i+1; j2 < nD; j2++)
            if (pc(D[i] & D[j2]) <= 2) {
                adjD[i][j2/64] |= 1ULL << (j2%64);
                adjD[j2][i/64] |= 1ULL << (i%64);
            }
    }
    nb = 0; optn = 0;
    for (int p = 0; p < 16; p++) {
        int k = 20 - (p != 15);
        for (int a = 0; a < 15; a++) k -= (A[a] >> p) & 1;
        for (int a = 0; a < 15; a++) k -= (slink[a] >> p) & 1;
        if (p == 15 && k == 10) continue;
        onc = 0;
        for (int i = 0; i < nD; i++) if (D[i] >> p & 1) { omask[onc] = D[i]; onc++; }
        for (int i = 0; i < onc; i++) {
            memset(adjO[i], 0, sizeof(u64)*NWW);
            for (int j2 = i+1; j2 < onc; j2++)
                if (pc((omask[i] ^ (1u<<p)) & (omask[j2] ^ (1u<<p))) <= 1) {
                    adjO[i][j2/64] |= 1ULL << (j2%64);
                    adjO[j2][i/64] |= 1ULL << (i%64);
                }
        }
        double t0 = (double)clock()/CLOCKS_PER_SEC;
        int before = optn;
        { u64 av[NWW]; memset(av,0,sizeof av);
          for (int i = 0; i < onc; i++) av[i/64] |= 1ULL << (i%64);
          optk = k; g_adj = adjO; g_n = onc; g_rep = opt_report;
          int gp[80]; gdfs(av, k, 0, gp); }
        int got = optn - before;
        third_cnt += got;
        if (got) { br[nb].p = p; br[nb].k = k; br[nb].off = before; br[nb].n = got; nb++; }
    }
    for (int i = 1; i < nb; i++) {
        Branch b = br[i]; int j = i-1;
        while (j >= 0 && br[j].n > b.n) { br[j+1] = br[j]; j--; }
        br[j+1] = b;
    }
    double t1 = (double)clock()/CLOCKS_PER_SEC;
    for (int i = 0; i + 6 <= nb; i++)
        for (int a = 0; a < br[i].n; a++) {
            chosen_cnt++;
            terminal(br[i].p, br[i].k, optbuf[br[i].off + a].w);
        }
}

/* ---------------- second links ----------------------------------------- */
static void slink_report(int *path)
{
    second_cnt++;
    for (int a = 0; a < 15; a++) slink[a] = E[path[a]];
    int L = 0;
    for (int p = 0; p < 16; p++) {
        int lam = (p != 15);
        for (int a = 0; a < 15; a++) lam += (slink[a] >> p) & 1;
        if (lam < 5) L++;
    }
    if (L <= Kx) { kept_cnt++; if (getenv("NO3")) { return; }
        { u64 (*sv)[NWW] = g_adj; reporter sr = g_rep;
          third_stage();
          g_adj = sv; g_rep = sr; }
        if (getenv("STOPAFTER") && kept_cnt >= atoi(getenv("STOPAFTER"))) {
            fprintf(stderr,"stop after %lld kept; scan %.2f budget %.2f dfs %.2f\n",kept_cnt,tscan,tbudget,tdfs); exit(0); } }
}

int main(int argc, char **argv)
{
    const char *fn = argc > 1 ? argv[1] : "allroots";
    int wi = argc > 2 ? atoi(argv[2]) : -1, wj = argc > 3 ? atoi(argv[3]) : -1;
    nobound = getenv("NOBOUND") != NULL;
    FILE *f = fopen(fn, "r");
    if (!f) { perror(fn); return 1; }
    int t, j, y;
    while (fscanf(f, "%d %d %d", &t, &j, &y) == 3) {
        for (int a = 0; a < 15; a++) if (fscanf(f, "%u", &A[a]) != 1) return 1;
        if (wi > 0 && (t != wi || (wj >= 0 && j != wj))) continue;
        clock_t st = clock();
        tscan=tbudget=tdfs=0;
        second_cnt = kept_cnt = third_cnt = chosen_cnt = rest_sum = node_sum = 0;
        /* W and E */
        nW = 0; nE = 0;
        for (u32 v = 1; v < 65536; v++) {
            int w = pc(v);
            if (w != 4 && w != 5) continue;
            int ok = 1;
            for (int a = 0; a < 15 && ok; a++) if (pc(v & A[a]) > 2) ok = 0;
            for (int h = 0; h < 5 && ok; h++)
                if (pc(v & (7u << (3*h))) > (w == 4 ? 1 : 2)) ok = 0;
            if (!ok) continue;
            if (w == 4) { if (nE < 4096) E[nE++] = v; }
            else { if (nW < MAXW) W[nW++] = v; }
        }
        for (int i = 0; i < nW; i++) {
            memset(adjW[i], 0, sizeof(u64)*NWW);
            for (int j2 = i+1; j2 < nW; j2++)
                if (pc(W[i] & W[j2]) <= 2) {
                    adjW[i][j2/64] |= 1ULL << (j2%64);
                    adjW[j2][i/64] |= 1ULL << (i%64);
                }
        }
        for (int i = 0; i < nE; i++) {
            memset(adjE[i], 0, sizeof(u64)*NWW);
            for (int j2 = i+1; j2 < nE; j2++)
                if (pc(E[i] & E[j2]) <= 1) {
                    adjE[i][j2/64] |= 1ULL << (j2%64);
                    adjE[j2][i/64] |= 1ULL << (i%64);
                }
        }
        Kx = 0;
        for (int p = 0; p < 16; p++) {
            int lam = (p != 15);
            for (int a = 0; a < 15; a++) lam += (A[a] >> p) & 1;
            if (lam < 5) Kx++;
        }
        { u64 av[NWW]; memset(av,0,sizeof av);
          for (int i = 0; i < nE; i++) av[i/64] |= 1ULL << (i%64);
          g_adj = adjE; g_n = nE; g_rep = slink_report;
          int gp[80]; gdfs(av, 15, 0, gp); }
        printf("%d %d %d %d %lld %lld %lld %lld %lld %lld %.2f\n",
               t, j, y, Kx, second_cnt, kept_cnt, third_cnt, chosen_cnt,
               rest_sum, node_sum, (double)(clock()-st)/CLOCKS_PER_SEC);
        fflush(stdout);
    }
    return 0;
}
