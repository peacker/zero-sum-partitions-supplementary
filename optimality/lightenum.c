/* Computation of kmax(g, 6), g <= TH, for the cells of two free layers (Proposition 3, Section 6.2, Appendix C).
   Generic: uses only the matrix L^-1 (file from make_inputs.py: line 64*r+z = L^-1 e_(r,z), 5 hex words at T).
   No per-word decomposition (Ascon) and no theta / E structure (Gaston) is used.

   For F (6 columns at X, 0 in F; rotation equivariance of L is checked in make_inputs.py), the overlap with G is
     k(G,F) = dim{ w in span F : colT(L^-1 w) subset of G }.
   A "light" vector is w != 0 in span F with |colT(L^-1 w)| <= TH.  Every w counted for some |G| <= TH is light.
   (1) ALL light vectors are found by a pigeonhole argument: split the 64 T-columns into 16 blocks of 4; a vector
       with <= 15 non-zero columns vanishes on at least one whole block.  For each block, the kernel of
       "L^-1 w is zero on the block" (20 linear conditions on 30 unknowns) is computed by elimination and ALL its
       non-zero elements are enumerated (Gray code); a light vector is recorded only from its FIRST zero block,
       so each is recorded exactly once.  (Requires TH <= 15.)
   (2) kmax over G for this F: max over |U| <= g of rank{light w : colT(w) subset of U}.  The optimum is attained at
       U = union of colT over the light vectors inside an optimal G, which is reachable by adding light vectors one at
       a time; all such unions (|U| <= TH) are visited (graph search with a hash set, every light vector tried at
       every union, so order does not matter).
   Modes:  lightenum Linv TH all [nthreads<=2]
           lightenum Linv TH one f1 f2 f3 f4 f5      (F = {0,f1..f5}; also brute force over all 2^30 - 1 w)
           lightenum Linv TH rand N seed             (N random F with 0 in F, each also by brute force) */
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <pthread.h>

static uint64_t LI[320][5];
static int TH;
#define MAXLIGHT 200000
#define HBITS 20
typedef struct {
  uint64_t b[30][5];
  uint32_t lw[MAXLIGHT]; uint64_t lc[MAXLIGHT]; int nl;
  long steps;
  uint64_t *hkey; uint64_t *stack; int hn;
  int best[65];
  /* stats */
  int glob[65]; int witF[65][6]; uint64_t witU[65];
  long hist[33]; long nFlight, nFtwo, totlight, nF; int maxnl; int witMaxnl[6];
  int tid, nthr; FILE *out;
} ctx_t;

static void die(const char *s){ fprintf(stderr,"FATAL: %s\n",s); exit(2); }

static void build_basis(ctx_t *c, const int *pos){
  int k = 0;
  for(int r = 0; r < 5; r++) for(int t = 0; t < 6; t++){ memcpy(c->b[k], LI[64*r + pos[t]], 40); k++; }
}
static void record(ctx_t *c, uint32_t m, uint64_t col){
  if(c->nl >= MAXLIGHT) die("too many light vectors");
  c->lw[c->nl] = m; c->lc[c->nl] = col; c->nl++;
}
static void light_enum(ctx_t *c){
  c->nl = 0;
  for(int blk = 0; blk < 16; blk++){
    uint64_t pv[20]; int has[20]; memset(has, 0, sizeof(has));
    uint32_t km[30]; int d = 0;
    for(int k = 0; k < 30; k++){
      uint64_t r = 0;
      for(int i = 0; i < 5; i++) r |= ((c->b[k][i] >> (4*blk)) & 0xFULL) << (4*i);
      uint64_t y = (r << 32) | (1ULL << k);
      while(y >> 32){
        int h = 63 - __builtin_clzll(y) - 32;
        if(has[h]) y ^= pv[h]; else { has[h] = 1; pv[h] = y; break; }
      }
      if(!(y >> 32)) km[d++] = (uint32_t)y;
    }
    uint64_t kv[30][5];
    for(int j = 0; j < d; j++){
      uint64_t a[5] = {0,0,0,0,0}; uint32_t m = km[j];
      if(!m) die("zero kernel mask");
      while(m){ int k = __builtin_ctz(m); m &= m - 1; for(int i = 0; i < 5; i++) a[i] ^= c->b[k][i]; }
      uint64_t col = a[0]|a[1]|a[2]|a[3]|a[4];
      if((col >> (4*blk)) & 0xF) die("kernel vector not zero on its block");
      if(!col) die("nonzero w with L^-1 w = 0");
      memcpy(kv[j], a, 40);
    }
    uint64_t a0=0,a1=0,a2=0,a3=0,a4=0, N = 1ULL << d;
    for(uint64_t i = 1; i < N; i++){
      int j = __builtin_ctzll(i);
      a0 ^= kv[j][0]; a1 ^= kv[j][1]; a2 ^= kv[j][2]; a3 ^= kv[j][3]; a4 ^= kv[j][4];
      uint64_t col = a0|a1|a2|a3|a4;
      if(__builtin_popcountll(col) <= TH){
        uint64_t z = col | (col >> 1) | (col >> 2) | (col >> 3);
        uint64_t zb = ~z & 0x1111111111111111ULL;
        if(!zb) die("light vector without zero block");
        if(__builtin_ctzll(zb) / 4 == blk){
          uint64_t g = i ^ (i >> 1); uint32_t m = 0;
          while(g){ int t = __builtin_ctzll(g); g &= g - 1; m ^= km[t]; }
          record(c, m, col);
        }
      }
    }
    c->steps += (long)(N - 1);
  }
}
static int hins(ctx_t *c, uint64_t key, long *slots){    /* returns 1 if newly inserted; records the slot */
  uint64_t h = (key * 0x9E3779B97F4A7C15ULL) >> (64 - HBITS);
  while(c->hkey[h] != ~0ULL){ if(c->hkey[h] == key) return 0; h = (h + 1) & ((1ULL << HBITS) - 1); }
  if(c->hn >= (1 << (HBITS - 1))) die("hash table full");
  c->hkey[h] = key; slots[c->hn++] = (long)h;
  return 1;
}
static void kmax_of_F(ctx_t *c){
  for(int u = 0; u <= 64; u++) c->best[u] = 0;
  if(!c->nl) return;
  long *slots = (long *)(c->stack + (1 << HBITS));   /* second half of the stack buffer */
  int sp = 0; c->hn = 0;
  hins(c, 0, slots); c->stack[sp++] = 0;
  while(sp){
    uint64_t U = c->stack[--sp];
    uint32_t piv[32]; memset(piv, 0, sizeof(piv)); int r = 0;
    for(int t = 0; t < c->nl; t++) if(!(c->lc[t] & ~U)){ uint32_t x = c->lw[t];
      while(x){ int h = 31 - __builtin_clz(x); if(piv[h]) x ^= piv[h]; else { piv[h] = x; r++; break; } } }
    int u = __builtin_popcountll(U);
    if(r > c->best[u]) c->best[u] = r;
    for(int t = 0; t < c->nl; t++){
      uint64_t nu = U | c->lc[t];
      if(nu == U || __builtin_popcountll(nu) > TH) continue;
      if(hins(c, nu, slots)){ if(sp >= (1 << HBITS)) die("stack full"); c->stack[sp++] = nu; }
    }
  }
  for(int i = 0; i < c->hn; i++) c->hkey[slots[i]] = ~0ULL;   /* table empty again */
}
static void ctx_init(ctx_t *c){
  memset(c, 0, sizeof(*c));
  c->hkey = malloc(sizeof(uint64_t) << HBITS); for(long i = 0; i < (1L << HBITS); i++) c->hkey[i] = ~0ULL;
  c->stack = malloc(sizeof(uint64_t) << (HBITS + 1));
  for(int g = 0; g <= 64; g++) c->glob[g] = -1;
}
static void process_F(ctx_t *c, const int *pos){
  build_basis(c, pos); light_enum(c); kmax_of_F(c);
  c->nF++;
  int run = 0;
  for(int g = 0; g <= TH; g++){
    if(c->best[g] > run) run = c->best[g];
    if(run > c->glob[g]){ c->glob[g] = run; memcpy(c->witF[g], pos, sizeof(int)*6); }
  }
  c->hist[run]++;
  if(c->nl){ c->nFlight++; c->totlight += c->nl; }
  if(c->nl >= 2) c->nFtwo++;
  if(c->nl > c->maxnl){ c->maxnl = c->nl; memcpy(c->witMaxnl, pos, sizeof(int)*6); }
  if(c->out && c->nl){
    fprintf(c->out, "F=%d,%d,%d,%d,%d,%d nlight=%d kmax15=%d colT:", pos[0],pos[1],pos[2],pos[3],pos[4],pos[5], c->nl, run);
    for(int t = 0; t < c->nl && t < 40; t++) fprintf(c->out, " %d", __builtin_popcountll(c->lc[t]));
    fprintf(c->out, "\n");
  }
}
static void *worker(void *arg){
  ctx_t *c = arg; int cc[5]; for(int t = 0; t < 5; t++) cc[t] = t + 1; long idx = 0;
  while(1){
    if(idx % c->nthr == c->tid){ int pos[6]; pos[0] = 0; for(int t = 0; t < 5; t++) pos[t+1] = cc[t]; process_F(c, pos); }
    idx++;
    int t = 4; while(t >= 0 && cc[t] == 63 - (4 - t)) t--; if(t < 0) break; cc[t]++; for(int u = t + 1; u < 5; u++) cc[u] = cc[u-1] + 1;
  }
  return 0;
}
/* brute force: all 2^30 - 1 w; returns number of light ones and checks each is in the method's list */
static void brute(ctx_t *c, long *nbf, long *missed, int *mincol){
  uint64_t a[5] = {0,0,0,0,0}; *nbf = 0; *missed = 0; *mincol = 99;
  for(uint32_t i = 1; i < (1u << 30); i++){
    int j = __builtin_ctz(i); for(int q = 0; q < 5; q++) a[q] ^= c->b[j][q];
    uint64_t col = a[0]|a[1]|a[2]|a[3]|a[4]; int pc = __builtin_popcountll(col);
    if(pc < *mincol) *mincol = pc;
    if(pc <= TH){ (*nbf)++; uint32_t m = i ^ (i >> 1); int found = 0;
      for(int t = 0; t < c->nl; t++) if(c->lw[t] == m){ found = 1; if(c->lc[t] != col) die("colT mismatch"); }
      if(!found) (*missed)++; }
  }
}
static void one(ctx_t *c, const int *pos){
  build_basis(c, pos); light_enum(c); kmax_of_F(c);
  int run = 0, km[65]; for(int g = 0; g <= TH; g++){ if(c->best[g] > run) run = c->best[g]; km[g] = run; }
  long nbf, missed; int mincol; brute(c, &nbf, &missed, &mincol);
  /* duplicates in the method's list? */
  int dup = 0; for(int s = 0; s < c->nl; s++) for(int t = s + 1; t < c->nl; t++) if(c->lw[s] == c->lw[t]) dup++;
  printf("F={%d,%d,%d,%d,%d,%d} TH=%d: method %d light (dups %d), brute force %ld light, missed %ld, min colT %d; kmax(g) g=0..%d:",
         pos[0],pos[1],pos[2],pos[3],pos[4],pos[5], TH, c->nl, dup, nbf, missed, mincol, TH);
  for(int g = 0; g <= TH; g++) printf(" %d", km[g]);
  printf("  %s\n", (missed == 0 && nbf == c->nl && dup == 0) ? "OK" : "MISMATCH");
  fflush(stdout);
}
int main(int argc, char **argv){
  FILE *fp = fopen(argv[1], "r"); if(!fp) die("open");
  for(int t = 0; t < 320; t++) for(int q = 0; q < 5; q++) if(fscanf(fp, "%llx", (unsigned long long *)&LI[t][q]) != 1) die("read");
  fclose(fp);
  TH = atoi(argv[2]); if(TH > 15) die("TH must be <= 15 for the 16-block pigeonhole");
  static ctx_t C[2];
  if(!strcmp(argv[3], "one")){
    ctx_init(&C[0]); int pos[6]; pos[0] = 0; for(int t = 0; t < 5; t++) pos[t+1] = atoi(argv[4+t]); one(&C[0], pos); return 0;
  }
  if(!strcmp(argv[3], "rand")){
    ctx_init(&C[0]); int N = atoi(argv[4]); srand(atoi(argv[5]));
    for(int n = 0; n < N; n++){
      int pos[6]; pos[0] = 0; int k = 1;
      while(k < 6){ int z = 1 + rand() % 63; int dupz = 0; for(int t = 0; t < k; t++) if(pos[t] == z) dupz = 1; if(!dupz) pos[k++] = z; }
      one(&C[0], pos);
    }
    return 0;
  }
  int nthr = argc > 4 ? atoi(argv[4]) : 2; if(nthr < 1 || nthr > 2) die("nthreads 1 or 2");
  pthread_t th[2]; char fn[64];
  for(int t = 0; t < nthr; t++){ ctx_init(&C[t]); C[t].tid = t; C[t].nthr = nthr;
    sprintf(fn, "lightlist_t%d.txt", t); C[t].out = fopen(fn, "w"); pthread_create(&th[t], 0, worker, &C[t]); }
  for(int t = 0; t < nthr; t++) pthread_join(th[t], 0);
  long nF = 0, nFlight = 0, nFtwo = 0, totlight = 0, steps = 0, hist[33] = {0}; int glob[65], maxnl = 0, wm = 0;
  for(int g = 0; g <= TH; g++) glob[g] = -1;
  for(int t = 0; t < nthr; t++){ fclose(C[t].out);
    nF += C[t].nF; nFlight += C[t].nFlight; nFtwo += C[t].nFtwo; totlight += C[t].totlight; steps += C[t].steps;
    for(int k = 0; k <= 32; k++) hist[k] += C[t].hist[k];
    if(C[t].maxnl > maxnl){ maxnl = C[t].maxnl; wm = t; }
    for(int g = 0; g <= TH; g++) if(C[t].glob[g] > glob[g]) glob[g] = C[t].glob[g]; }
  printf("TH=%d: %ld sets F (0 in F, |F| = 6); Gray steps %ld\n", TH, nF, steps);
  printf("F with >= 1 light vector: %ld; with >= 2: %ld; total light vectors %ld; max per F %d at F={%d,%d,%d,%d,%d,%d}\n",
         nFlight, nFtwo, totlight, maxnl, C[wm].witMaxnl[0],C[wm].witMaxnl[1],C[wm].witMaxnl[2],C[wm].witMaxnl[3],C[wm].witMaxnl[4],C[wm].witMaxnl[5]);
  for(int g = 0; g <= TH; g++){
    int w = 0; for(int t = 0; t < nthr; t++) if(C[t].glob[g] == glob[g]){ w = t; break; }
    printf("kmax(g=%d, f=6) = %d   witness F={%d,%d,%d,%d,%d,%d}\n", g, glob[g], C[w].witF[g][0],C[w].witF[g][1],C[w].witF[g][2],C[w].witF[g][3],C[w].witF[g][4],C[w].witF[g][5]);
  }
  printf("histogram of max_G k(G,F) at |G| <= %d over F:", TH); for(int k = 0; k <= 32; k++) if(hist[k]) printf("  k=%d: %ld", k, hist[k]); printf("\n");
  return 0;
}
