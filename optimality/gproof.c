/* Gaston, two free layers (Proposition 3) at f = |F| = 6: find EVERY nonzero w in span F (F = 6 columns at X, 0 in F by
   rotation invariance) whose preimage v = L^-1 w touches at most TH columns at T ("light" vectors), for every F.
   kmax(15,6) >= 2 iff some F has two light vectors a != b with |colT(a) u colT(b)| <= 15.
   Notation: o = w (rows o_j supported on F); A_j = x^EAST_j v_j; theta adds E to every row, so
     o_j = x^WEST_j (A_j + E),  v_j = x^-(EAST_j+WEST_j) o_j + x^-EAST_j E,  E = v_0 + o_0 (EAST_0 = WEST_0 = 0).
   Pruning (proved): if p is in supp E and p + WEST_j is not in F, then column p - EAST_j of v is nonzero (row j there
   equals E_p = 1, o_j being 0 off F). So colT(v) contains M(E) = U_{p in E} {p - EAST_j : p + WEST_j not in F}.
   With U = U_j (F - WEST_j) and S' = supp E minus U: colT contains S' + {-EAST_j}, so |S' + {-EAST_j}| <= TH.
   Method: E ranges over the image of o -> E (linear); its elements with a given restriction S' to the complement of
   U are found from a row-reduced basis (pivots on the complement of U first), S' by DFS with the sumset pruning.
   Every candidate E with |M(E)| <= TH is completed to all o with that E (kernel of o -> E added), and colT(v) is
   computed exactly. E = 0 (theta kernel) is handled by enumerating the kernel.
   Usage: gproof Linvfile TH            (all F)
          gproof Linvfile TH f1 .. f5   (one F = {0,f1..f5}, also brute force over all 2^30 w as a cross-check) */
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
static const int EA[5]={0,60,22,27,4}, WE[5]={0,56,31,46,43};
static uint64_t LI[320][5];
static inline uint64_t rl(uint64_t v,int r){r&=63; return r? (v<<r)|(v>>(64-r)) : v;}
static inline uint64_t rr(uint64_t v,int r){return rl(v,64-(r&63));}
static int TH;
/* per-F data */
static uint64_t V[30][5]; static uint64_t Eb[30];
static uint64_t Fm, Um, Ucm;
static uint64_t Mp[64], PeM[64];
static uint64_t bE[30]; static uint32_t bO[30]; static int bpiv[30]; static int nb;   /* reduced basis of image */
static uint32_t kerO[30]; static int nk;
static uint64_t uE[30]; static uint32_t uO[30]; static int nu;                      /* basis of image inside U */
static uint64_t delta[64], liftE[64]; static uint32_t liftO[64]; static int ispiv[64];
static int ucpos[64], nuc;
#define MAXL 4096
static uint32_t lightO[MAXL]; static uint64_t lightT[MAXL]; static int nlight;
static long stat_members, stat_cands, stat_nodes;
static inline uint64_t colT_of(uint32_t o){
  uint64_t a[5]={0,0,0,0,0};
  while(o){ int b=__builtin_ctz(o); o&=o-1; for(int q=0;q<5;q++) a[q]^=V[b][q]; }
  return a[0]|a[1]|a[2]|a[3]|a[4];
}
static void add_light(uint32_t o){
  for(int i=0;i<nlight;i++) if(lightO[i]==o) return;
  uint64_t t=colT_of(o);
  if(__builtin_popcountll(t)<=TH && nlight<MAXL){ lightO[nlight]=o; lightT[nlight]=t; nlight++; }
}
static void process_E(uint64_t E, uint32_t o0){
  /* all E' = E + (element of image inside U) */
  for(uint32_t s=0; s < (1u<<nu); s++){
    uint64_t e=E; uint32_t o=o0;
    for(int t=0;t<nu;t++) if(s>>t&1){ e^=uE[t]; o^=uO[t]; }
    if(!e) continue;                       /* E = 0 handled by the kernel enumeration */
    uint64_t m=0; for(uint64_t x=e;x;x&=x-1) m|=Mp[__builtin_ctzll(x)];
    if(__builtin_popcountll(m)>TH) continue;
    stat_cands++;
    for(uint32_t ks=0; ks < (1u<<nk); ks++){
      uint32_t oo=o; for(int t=0;t<nk;t++) if(ks>>t&1) oo^=kerO[t];
      add_light(oo);
    }
  }
}
static void dfs(int idx, uint64_t acc, uint64_t sum, uint64_t E, uint32_t o){
  stat_nodes++;
  if(acc==0){ stat_members++; process_E(E,o); }
  for(int t=idx;t<nuc;t++){
    int p=ucpos[t]; uint64_t ns=sum|PeM[p];
    if(__builtin_popcountll(ns)>TH) continue;
    dfs(t+1, acc^delta[p], ns, E^liftE[p], o^liftO[p]);
  }
}
static void doF(int *pos){
  Fm=0; for(int t=0;t<6;t++) Fm|=1ULL<<pos[t];
  Um=0; for(int j=0;j<5;j++) Um|=rr(Fm,WE[j]); Ucm=~Um;
  for(int p=0;p<64;p++){ uint64_t m=0,pm=0; for(int j=0;j<5;j++){ uint64_t bit=1ULL<<((p-EA[j]+64)&63); pm|=bit; if(!((Fm>>((p+WE[j])&63))&1)) m|=bit; } Mp[p]=m; PeM[p]=pm; }
  int b=0;
  for(int t=0;t<6;t++) for(int j=0;j<5;j++){ for(int q=0;q<5;q++) V[b][q]=LI[64*j+pos[t]][q]; Eb[b]=V[b][0]^(j==0? (1ULL<<pos[t]):0); b++; }
  /* elimination with priority to positions outside U: compare keys (Ucm part first) */
  uint64_t E[30]; uint32_t O[30]; for(int i=0;i<30;i++){E[i]=Eb[i]; O[i]=1u<<i;}
  nb=0; nk=0; nu=0;
  int used[30]; memset(used,0,sizeof(used));
  /* pivot search: positions in Ucm (high priority), then Um */
  int order[64], no=0; for(int p=63;p>=0;p--) if(Ucm>>p&1) order[no++]=p; for(int p=63;p>=0;p--) if(Um>>p&1) order[no++]=p;
  int rowpiv[30]; int nr=0; int rows[30];
  for(int oi=0;oi<64;oi++){
    int p=order[oi]; int r=-1;
    for(int i=0;i<30;i++) if(!used[i] && (E[i]>>p&1)){ r=i; break; }
    if(r<0) continue;
    used[r]=1; rows[nr]=r; rowpiv[nr]=p; nr++;
    for(int i=0;i<30;i++) if(i!=r && (E[i]>>p&1)){ E[i]^=E[r]; O[i]^=O[r]; }
  }
  for(int i=0;i<30;i++) if(!used[i]){ if(E[i]){ fprintf(stderr,"elim error\n"); exit(1);} kerO[nk++]=O[i]; }
  memset(ispiv,0,sizeof(ispiv));
  for(int t=0;t<64;t++){ delta[t]=1ULL<<t; liftE[t]=0; liftO[t]=0; }
  for(int t=0;t<nr;t++){ int r=rows[t], p=rowpiv[t];
    if(Ucm>>p&1){ ispiv[p]=1; liftE[p]=E[r]; liftO[p]=O[r]; delta[p]=(E[r]&Ucm)^(1ULL<<p); }
    else { if(E[r]&Ucm){ fprintf(stderr,"U-basis vector leaves U\n"); exit(1);} uE[nu]=E[r]; uO[nu]=O[r]; nu++; } }
  nuc=0; for(int p=0;p<64;p++) if(Ucm>>p&1) ucpos[nuc++]=p;
  nlight=0;
  for(uint32_t ks=1; ks < (1u<<nk); ks++){ uint32_t oo=0; for(int t=0;t<nk;t++) if(ks>>t&1) oo^=kerO[t]; add_light(oo); }
  dfs(0,0,0,0,0);
}
static void selftest_identity(int *pos){
  /* E consistency: x^EAST_j v_j + x^-WEST_j o_j = E for every row j and every basis vector */
  int b=0;
  for(int t=0;t<6;t++) for(int j=0;j<5;j++){
    for(int r=0;r<5;r++){ uint64_t oj = (r==j)? (1ULL<<pos[t]) : 0; uint64_t e=rl(V[b][r],EA[r]) ^ rr(oj,WE[r]);
      if(e!=Eb[b]){ printf("IDENTITY FAILS b=%d row %d\n",b,r); exit(1);} }
    b++; }
}
int main(int argc,char**argv){
  FILE *fp=fopen(argv[1],"r"); TH=atoi(argv[2]);
  for(int t=0;t<320;t++) for(int q=0;q<5;q++) if(fscanf(fp,"%llx",&LI[t][q])!=1){printf("read error\n");return 1;}
  if(argc>3){
    int pos[6]; pos[0]=0; for(int t=1;t<6;t++) pos[t]=atoi(argv[2+t]);
    doF(pos); selftest_identity(pos);
    printf("F={%d,%d,%d,%d,%d,%d}: kernel dim %d, image dim %d (inside U: %d), |U| = %d; DFS nodes %ld members %ld cands %ld; light (colT <= %d): %d\n",
      pos[0],pos[1],pos[2],pos[3],pos[4],pos[5],nk,30-nk,nu,__builtin_popcountll(Um),stat_nodes,stat_members,stat_cands,TH,nlight);
    /* brute force */
    long nbf=0; uint64_t a[5]={0,0,0,0,0}; int mism=0; int bfmin=99;
    for(uint32_t g=1; g < (1u<<30); g++){
      int bt=__builtin_ctz(g); for(int q=0;q<5;q++) a[q]^=V[bt][q];
      uint64_t t=a[0]|a[1]|a[2]|a[3]|a[4];
      if(__builtin_popcountll(t)<bfmin) bfmin=__builtin_popcountll(t);
      if(__builtin_popcountll(t)<=TH){ nbf++; uint32_t o=g^(g>>1); int found=0; for(int i=0;i<nlight;i++) if(lightO[i]==o) found=1; if(!found) mism++; }
    }
    printf("brute force over all 2^30 - 1 w: %ld light, %d missed by the method (must be 0), method found %d; min colT over all w = %d\n",nbf,mism,nlight,bfmin);
    return 0;
  }
  int maxnu=0, nuF[6]={0}, maxnk=0, nkF[6]={0};
  long nF=0, withlight=0, pairs=0; int maxlight=0; int minT=99; int c[5];
  for(int t=0;t<5;t++) c[t]=t+1;
  while(1){
    int pos[6]; pos[0]=0; for(int t=0;t<5;t++) pos[t+1]=c[t];
    doF(pos); nF++;
    if(nu>maxnu){ maxnu=nu; for(int t=0;t<6;t++) nuF[t]=pos[t]; }
    if(nk>maxnk){ maxnk=nk; for(int t=0;t<6;t++) nkF[t]=pos[t]; }
    if(nlight){ withlight++; if(nlight>maxlight) maxlight=nlight;
      for(int i=0;i<nlight;i++){ int pc=__builtin_popcountll(lightT[i]); if(pc<minT) minT=pc; }
      for(int i=0;i<nlight;i++) for(int j=i+1;j<nlight;j++) if(__builtin_popcountll(lightT[i]|lightT[j])<=15){ pairs++;
        if(pairs<=5) printf("PAIR with union <= 15 at F={%d,%d,%d,%d,%d,%d}\n",pos[0],pos[1],pos[2],pos[3],pos[4],pos[5]); }
      if(withlight<=12){ printf("F={%d,%d,%d,%d,%d,%d}: %d light vector(s), colT sizes:",pos[0],pos[1],pos[2],pos[3],pos[4],pos[5],nlight); for(int i=0;i<nlight;i++) printf(" %d",__builtin_popcountll(lightT[i])); printf("\n"); }
    }
    int t=4; while(t>=0 && c[t]==63-(4-t)) t--; if(t<0) break; c[t]++; for(int u=t+1;u<5;u++) c[u]=c[u-1]+1;
  }
  printf("TH=%d: %ld sets F; %ld with a light vector; max light vectors per F %d; min colT %d; light PAIRS with union <= 15: %ld\n",TH,nF,withlight,maxlight,minT,pairs);
  printf("DFS nodes %ld, members %ld, candidates %ld\n",stat_nodes,stat_members,stat_cands);
  printf("max dim(image inside U) = %d at F={%d,%d,%d,%d,%d,%d}; max kernel dim = %d at F={%d,%d,%d,%d,%d,%d}\n",maxnu,nuF[0],nuF[1],nuF[2],nuF[3],nuF[4],nuF[5],maxnk,nkF[0],nkF[1],nkF[2],nkF[3],nkF[4],nkF[5]);
  printf("=> kmax_Gaston(15,6) %s\n", pairs? ">= 2 possible (see pairs)" : "<= 1");
  return 0;
}
