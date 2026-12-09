// classify.c -- orbit classification of k-sets of n x n matrices over F_q under translations, (P,Q) and transpose.
// usage: classify q n infile > reps      (infile lines "k i_1 ... i_k", index = sum a_ij q^(i n + j))
// output lines: "k s_1 ... s_k  # count=c" with the canonical representative {0, E_r, rep, ...}; stderr: summary.
// env SELFTEST=t: test canonical-form invariance on t random group images of every representative.
#include "canon.h"
#include <sys/time.h>
static double now2(void){struct timeval t;gettimeofday(&t,0);return t.tv_sec+1e-6*t.tv_usec;}
typedef struct{int cf[16];int len;long cnt;int first[16];}Ent;
static Ent*TAB;static size_t CAP=1<<16,NE=0;static int K;
static u64 hh(const int*c,int l){u64 h=1469598103934665603ULL;for(int i=0;i<l;i++){h^=(u64)c[i]+0x9e37;h*=1099511628211ULL;}return h;}
static void ins(const int*cf,int l,const int*S){
  if(NE*2>CAP){Ent*o=TAB;size_t oc=CAP;CAP*=2;TAB=calloc(CAP,sizeof(Ent));NE=0;for(size_t i=0;i<oc;i++)if(o[i].len){size_t h=hh(o[i].cf,o[i].len)&(CAP-1);while(TAB[h].len)h=(h+1)&(CAP-1);TAB[h]=o[i];NE++;}free(o);}
  size_t h=hh(cf,l)&(CAP-1);while(TAB[h].len){if(TAB[h].len==l&&!memcmp(TAB[h].cf,cf,l*sizeof(int))){TAB[h].cnt++;return;}h=(h+1)&(CAP-1);}
  TAB[h].len=l;memcpy(TAB[h].cf,cf,l*sizeof(int));TAB[h].cnt=1;memcpy(TAB[h].first,S,K*sizeof(int));NE++;}
int main(int argc,char**argv){int qq=atoi(argv[1]),nn=atoi(argv[2]);double t0=now2();
  canon_init(qq,nn);fprintf(stderr,"init %.1fs\n",now2()-t0);
  FILE*f=fopen(argv[3],"r");TAB=calloc(CAP,sizeof(Ent));long nin=0;int k;
  while(fscanf(f,"%d",&k)==1){int S[16];for(int i=0;i<k;i++)if(fscanf(f,"%d",&S[i])!=1)return 1;K=k;
    // distinctness
    for(int i=0;i<k;i++)for(int j=0;j<i;j++)if(S[i]==S[j]){fprintf(stderr,"repeated member in input line %ld\n",nin);return 1;}
    int cf[16];int l=canon_set(S,k,cf);ins(cf,l,S);nin++;
    if(nin%100000==0)fprintf(stderr,"%ld sets, %zu classes, %.1fs\n",nin,NE,now2()-t0);}
  int st=getenv("SELFTEST")?atoi(getenv("SELFTEST")):0;int bad=0;
  for(size_t i=0;i<CAP;i++)if(TAB[i].len){int R[16];canon_rep(TAB[i].cf,K,R);int c2[16];int l=canon_set(R,K,c2);
      if(l!=TAB[i].len||memcmp(c2,TAB[i].cf,l*sizeof(int))){fprintf(stderr,"rep canon mismatch\n");bad++;}
      if(st&&!canon_selftest(TAB[i].first,K,st)){fprintf(stderr,"SELFTEST FAILED\n");bad++;}
      printf("%d",K);for(int j=0;j<K;j++)printf(" %d",R[j]);printf("  # count=%ld\n",TAB[i].cnt);}
  fprintf(stderr,"classify q=%d n=%d: %ld input sets, %zu orbits, errors %d, time %.1fs\n",qq,nn,nin,NE,bad,now2()-t0);
  return bad?3:0;}
