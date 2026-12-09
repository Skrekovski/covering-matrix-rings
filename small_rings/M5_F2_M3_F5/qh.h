// qh.h -- generic tables for the slice normal form of coverings of M_n(F_q), q in {2,3,4,5}, slice size N = n-1 <= 4.
// A point of M_N(F_q) (N x N matrix) has index sum a_{ij} q^{iN+j}; packed form: nibble (iN+j) = a_{ij}.
// A vector of F_q^N (column or row) has index sum v_i q^i.
// Convention: Sing = singular N x N matrices; ball(p) = p + Sing = {Z : det(Z - p) = 0}.  Since -Sing = Sing, the set of
// points p covering Z is ball(Z) as well.
#ifndef QH_H
#define QH_H
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <sys/time.h>
#include "field.h"
typedef uint64_t u64;
static double now(void){struct timeval t;gettimeofday(&t,0);return t.tv_sec+1e-6*t.tv_usec;}
static int q,N,NN,NP,W,NV; // NV = q^N vectors
static int FINV[8];
static int pwq[32];
static u64 *PK;               // PK[idx] packed
static int B2I[8][256];       // byte -> partial index
static u64 ONES;              // 0x1111... over NN nibbles
static u64 *SING;             // bitset of singular matrices (W words)
static u64 *BALLT=0;          // table NP x W (if small), else XOR trick (q=2)
static u64 *SLX=0;            // q=2: SLX[l*W+w] = Sing XOR-permuted by l within words
static u64 *FULL;             // all-ones bitset (W words)
static u64 *OUTP;             // OUTP[a*NV+b] = packed outer product (column a)(row b)
static inline u64 pk_red(u64 s){u64 k=(u64)(8-q)*ONES;u64 msk=((s+k)>>3)&ONES;return s-msk*(u64)q;}
static inline u64 pk_add(u64 a,u64 b){return q==4?(a^b):pk_red(a+b);}
static inline u64 pk_neg(u64 a){return q==4?a:pk_red((u64)q*ONES-a);}
static inline u64 pk_sub(u64 a,u64 b){return pk_add(a,pk_neg(b));}
static int SCB[8][256];
static inline u64 pk_scal(int s,u64 a){u64 r=0;for(int b=0;b<8;b++)r|=(u64)SCB[s][(a>>(8*b))&255]<<(8*b);return r;}
static inline int pk2idx(u64 p){int s=0;for(int b=0;b<(NN+1)/2;b++)s+=B2I[b][(p>>(8*b))&255];return s;}
static inline int vdig(int v,int i){return (v/pwq[i])%q;}
static int detn(int n,const int*a0){return g_det(n,a0);}
static int rankn(int r,int c,const int*a0){return g_rank(r,c,a0);}
static void idx2dig(int x,int*a){for(int i=0;i<NN;i++)a[i]=(x/pwq[i])%q;}
static inline u64 xorperm(u64 x,int l){ // bit i -> bit i^l
  static const u64 M[6]={0x5555555555555555ULL,0x3333333333333333ULL,0x0F0F0F0F0F0F0F0FULL,0x00FF00FF00FF00FFULL,0x0000FFFF0000FFFFULL,0x00000000FFFFFFFFULL};
  for(int k=0;k<6;k++)if(l>>k&1){int s=1<<k;x=((x&M[k])<<s)|((x>>s)&M[k]);}return x;}
static inline void ball_or(u64*dst,int p){
  if(BALLT){const u64*b=BALLT+(size_t)p*W;for(int w=0;w<W;w++)dst[w]|=b[w];}
  else{int l=p&63,h=p>>6;const u64*s=SLX+(size_t)l*W;for(int w=0;w<W;w++)dst[w]|=s[w^h];}}
static inline int ball_has(int p,int z){ // z in ball(p)?
  if(q==2){int y=z^p;return (SING[y>>6]>>(y&63))&1;}
  int y=pk2idx(pk_sub(PK[z],PK[p]));return (SING[y>>6]>>(y&63))&1;}
static inline int ball_or_chk(u64*dst,const u64*src,int p){ // dst = src | ball(p); return 1 if full
  u64 acc=~0ULL;
  if(BALLT){const u64*b=BALLT+(size_t)p*W;for(int w=0;w<W;w++){dst[w]=src[w]|b[w];acc&=dst[w]|~FULL[w];}}
  else{int l=p&63,h=p>>6;const u64*s=SLX+(size_t)l*W;for(int w=0;w<W;w++){dst[w]=src[w]|s[w^h];acc&=dst[w]|~FULL[w];}}
  return acc==~0ULL;}
static void qh_init(int qq,int NNdim){
  q=qq;N=NNdim;NN=N*N;NP=1;for(int i=0;i<NN;i++){pwq[i]=NP;NP*=q;}for(int i=NN;i<32;i++)pwq[i]=0;
  NV=1;for(int i=0;i<N;i++)NV*=q;
  W=(NP+63)/64;
  field_tables(q);for(int a=1;a<q;a++)FINV[a]=GI[a];
  for(int sc=0;sc<q;sc++)for(int v=0;v<256;v++){int lo=v&15,hi=v>>4;SCB[sc][v]=(lo<q?GM[sc][lo]:0)|((hi<q?GM[sc][hi]:0)<<4);}
  ONES=0;for(int i=0;i<NN;i++)ONES|=1ULL<<(4*i);
  PK=malloc((size_t)NP*8);
  for(int x=0;x<NP;x++){u64 p=0;for(int i=0;i<NN;i++)p|=(u64)((x/pwq[i])%q)<<(4*i);PK[x]=p;}
  for(int b=0;b<8;b++)for(int v=0;v<256;v++){int lo=v&15,hi=v>>4;int i0=2*b,i1=2*b+1;
    B2I[b][v]=(i0<NN&&lo<q?lo*pwq[i0]:0)+(i1<NN&&hi<q?hi*pwq[i1]:0);}
  for(int x=0;x<NP;x+=97)if(pk2idx(PK[x])!=x){fprintf(stderr,"pk2idx bug\n");exit(1);}
  SING=calloc(W,8);FULL=calloc(W,8);
  for(int x=0;x<NP;x++){int a[16];idx2dig(x,a);FULL[x>>6]|=1ULL<<(x&63);if(detn(N,a)==0)SING[x>>6]|=1ULL<<(x&63);}
  if((size_t)NP*W*8<=(size_t)120<<20){BALLT=calloc((size_t)NP*W,8);
    for(int p=0;p<NP;p++){u64*b=BALLT+(size_t)p*W;for(int z=0;z<NP;z++)if(ball_has(p,z))b[z>>6]|=1ULL<<(z&63);}}
  else{if(q!=2){fprintf(stderr,"ball table too large\n");exit(1);}
    SLX=calloc((size_t)64*W,8);for(int l=0;l<64;l++)for(int w=0;w<W;w++)SLX[(size_t)l*W+w]=xorperm(SING[w],l);}
  OUTP=malloc((size_t)NV*NV*8);
  for(int a=0;a<NV;a++)for(int b=0;b<NV;b++){u64 p=0;for(int i=0;i<N;i++)for(int j=0;j<N;j++)p|=(u64)(GM[vdig(a,i)][vdig(b,j)])<<(4*(i*N+j));OUTP[a*NV+b]=p;}
}
// vectors
static inline int vadd(int a,int b){int s=0;for(int i=0;i<N;i++)s+=GA[vdig(a,i)][vdig(b,i)]*pwq[i];return s;}
static inline int vscal(int c,int a){int s=0;for(int i=0;i<N;i++)s+=GM[vdig(a,i)][c]*pwq[i];return s;}
#endif
