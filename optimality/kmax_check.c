/* Exhaustive computation of kmax(g, f) for Ascon-p: the largest overlap of g and f columns in the cells of two free
   layers (Proposition 3, Section 6.2, Appendix C).
   F: every 64-bit mask with popcount f and bit 0 set (Gosper's hack on bits 1..63).
   Codewords t_i h for every nonzero submask h of F, computed directly as XOR of rotations of t_i (no Gray code).
   Only codewords of weight <= g can lie in V_G.  Filter: if sum_i rank(low-weight codewords of word i) < thr,
   then k(G,F) < thr for every |G| <= g.  Otherwise: DFS over ALL subsets of the low-weight codewords with union <= g,
   G = union, k(G,F) computed from scratch as sum_i (|G| - rank{(s_i x^j) & ~F : j in G}) (Gaussian elimination).
   k only depends on G, and every K_i(G) is spanned by low-weight codewords inside G, so the max over unions is the
   max over |G| <= g.  Usage: kmax_check f g thr t0..t4.  Prints the max k found and how many F needed the DFS. */
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
static const int A[5]={19,61,1,10,7}, B[5]={28,39,6,17,41};
static uint64_t TI[5], COL[5][64];
static inline uint64_t rr(uint64_t v,int r){r&=63; return r? (v>>r)|(v<<(64-r)) : v;}
static uint64_t tmul(int i,uint64_t h){ uint64_t o=0; for(int j=0;j<64;j++) if(h>>j&1) o^=rr(TI[i],(64-j)&63); return o; }
static int rank64(uint64_t *v,int n){
  int r=0;
  for(int bit=63;bit>=0 && r<n;bit--){
    int p=-1; for(int t=r;t<n;t++) if(v[t]>>bit&1){p=t;break;}
    if(p<0) continue;
    uint64_t tmp=v[p]; v[p]=v[r]; v[r]=tmp;
    for(int t=0;t<n;t++) if(t!=r && (v[t]>>bit&1)) v[t]^=v[r];
    r++;
  }
  return r;
}
static int kval(uint64_t G,uint64_t F){
  uint64_t v[64]; int k=0, g=__builtin_popcountll(G);
  for(int i=0;i<5;i++){ int n=0; uint64_t x=G; while(x){int j=__builtin_ctzll(x); x&=x-1; v[n++]=COL[i][j]&~F;} k+=g-rank64(v,n); }
  return k;
}
static int gmax; static uint64_t Fm; static uint64_t L[4096]; static int nL; static int best; static uint64_t bestG;
static void dfs(int start,uint64_t uni){
  int kk=kval(uni,Fm); if(kk>best){best=kk;bestG=uni;}
  for(int t=start;t<nL;t++){
    if((L[t]&~uni)==0) continue;
    uint64_t nu=uni|L[t]; if(__builtin_popcountll(nu)>gmax) continue;
    dfs(t+1,nu);
  }
}
int main(int argc,char**argv){
  int f=atoi(argv[1]); gmax=atoi(argv[2]); int thr=atoi(argv[3]);
  for(int i=0;i<5;i++) TI[i]=strtoull(argv[4+i],0,16);
  for(int i=0;i<5;i++) for(int j=0;j<64;j++){ uint64_t e=1ULL<<j; COL[i][j]=e^rr(e,A[i])^rr(e,B[i]); }
  for(int i=0;i<5;i++){ uint64_t s=TI[i]^rr(TI[i],A[i])^rr(TI[i],B[i]); if(s!=1ULL){printf("bad t_%d\n",i);return 1;} }
  uint64_t TR[5][64]; for(int i=0;i<5;i++) for(int p=0;p<64;p++) TR[i][p]=tmul(i,1ULL<<p);
  long nF=0, ndfs=0; int glob=-1; uint64_t gG=0,gF=0;
  uint64_t lim=1ULL<<63; uint64_t c=(1ULL<<(f-1))-1;   /* (f-1)-subsets of bits 0..62, shifted to 1..63 */
  while(c < lim){
    Fm=(c<<1)|1ULL; nF++;
    int ub=0; nL=0;
    for(int i=0;i<5;i++){
      uint64_t vv[64]; int nv=0;
      for(uint64_t h=Fm; h; h=(h-1)&Fm){
        uint64_t cwd=0; for(uint64_t x=h;x;x&=x-1) cwd^=TR[i][__builtin_ctzll(x)];
        if(__builtin_popcountll(cwd)<=gmax){ L[nL++]=cwd; if(nv<64) vv[nv++]=cwd; }
      }
      ub+=rank64(vv,nv);
    }
    if(ub>=thr){ ndfs++; best=0; bestG=0; dfs(0,0); if(best>glob){glob=best;gG=bestG;gF=Fm;} }
    else if(ub>glob){ /* ub is an upper bound only */ }
    /* Gosper */
    uint64_t u=c&-c, v=c+u; c=v+(((v^c)/u)>>2);
  }
  printf("f=%d g<=%d thr=%d: %ld sets F, %ld needed the exact DFS; max k found among them = %d",f,gmax,thr,nF,ndfs,glob);
  printf("  G=["); for(int j=0;j<64;j++) if(gG>>j&1) printf("%d,",j); printf("] F=["); for(int j=0;j<64;j++) if(gF>>j&1) printf("%d,",j); printf("]\n");
  printf("=> kmax(%d,%d) %s %d\n", gmax, f, glob>=thr? "=":"<", glob>=thr? glob: thr);
  return 0;
}
