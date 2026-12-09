// canon.h -- exact canonical form of k-sets of n x n matrices over F_q (q prime, n <= 4) under the group
//   G = { X -> P X^tau Q + C : P,Q in GL_n, tau in {id, transpose}, C in M_n },
// which preserves the covering problem (D covers iff g(D) covers).
// Method (stabiliser chain):
//  1. r = minimal rank of a difference; for every ordered pair (o,t) with rank(t-o) = r, translate by -o and map t-o to
//     E_r = diag(I_r,0) by a fixed element h(t-o).
//  2. H_r = Stab_G0(E_r) (G0 = linear part) acts on the remaining points; for every third point w its image M is mapped to
//     the H_r-orbit representative rep(M) by a precomputed element tau(M).  Only triples (o,t,w) minimising
//     (pair key, rep) are kept.
//  3. For each kept triple apply every element of Stab_{H_r}(rep) and take the lexicographically minimal sorted image of
//     the other k-3 points.  Canonical form = (r, rep, sorted image).
// Correctness: every step is a minimum over a G-invariant family of choices of a G-invariant quantity, hence canonical.
// Validation: canon_selftest() applies random group elements and checks invariance.
#ifndef CANON_H
#define CANON_H
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include "field.h"
typedef uint64_t u64;
static int cq,cn,cnn,CNP; static int CINV[8]; static int cpw[20];
typedef struct{unsigned char G[16],H[16];unsigned char tr;}GE;
static void cm_mul(const unsigned char*a,const unsigned char*b,unsigned char*c){for(int i=0;i<cn;i++)for(int j=0;j<cn;j++){int s=0;for(int k=0;k<cn;k++)s=GA[s][GM[a[i*cn+k]][b[k*cn+j]]];c[i*cn+j]=s;}}
static void cm_T(const unsigned char*a,unsigned char*b){for(int i=0;i<cn;i++)for(int j=0;j<cn;j++)b[j*cn+i]=a[i*cn+j];}
static int cm_idx(const unsigned char*a){int s=0;for(int i=0;i<cnn;i++)s+=a[i]*cpw[i];return s;}
static void cm_dig(int x,unsigned char*a){for(int i=0;i<cnn;i++){a[i]=x%cq;x/=cq;}}
static int cm_rank(const unsigned char*a0){int a[16];for(int i=0;i<cnn;i++)a[i]=a0[i];return g_rank(cn,cn,a);}
static int cm_inv(const unsigned char*a0,unsigned char*out){int a[4][8];for(int i=0;i<cn;i++)for(int j=0;j<cn;j++){a[i][j]=a0[i*cn+j];a[i][cn+j]=(i==j);}
  for(int c=0;c<cn;c++){int p=-1;for(int i=c;i<cn;i++)if(a[i][c]){p=i;break;}if(p<0)return 0;for(int j=0;j<2*cn;j++){int t=a[c][j];a[c][j]=a[p][j];a[p][j]=t;}
    int iv=GI[a[c][c]];for(int j=0;j<2*cn;j++)a[c][j]=GM[a[c][j]][iv];
    for(int i=0;i<cn;i++)if(i!=c&&a[i][c]){int f=a[i][c];for(int j=0;j<2*cn;j++)a[i][j]=FSUBT(a[i][j],GM[f][a[c][j]]);}}
  for(int i=0;i<cn;i++)for(int j=0;j<cn;j++)out[i*cn+j]=a[i][cn+j];return 1;}
// apply g to matrix index x
static int ge_apply(const GE*g,int x){unsigned char a[16],b[16],c[16];cm_dig(x,a);if(g->tr){cm_T(a,b);memcpy(a,b,cnn);}cm_mul(g->G,a,b);cm_mul(b,g->H,c);return cm_idx(c);}
// composition g1 o g2
static void ge_comp(const GE*g1,const GE*g2,GE*o){unsigned char t[16],u[16];
  if(!g1->tr){cm_mul(g1->G,g2->G,o->G);cm_mul(g2->H,g1->H,o->H);o->tr=g2->tr;}
  else{cm_T(g2->H,t);cm_mul(g1->G,t,o->G);cm_T(g2->G,u);cm_mul(u,g1->H,o->H);o->tr=!g2->tr;}}
static void ge_invert(const GE*g,GE*o){unsigned char Gi[16],Hi[16];cm_inv(g->G,Gi);cm_inv(g->H,Hi);
  if(!g->tr){memcpy(o->G,Gi,cnn);memcpy(o->H,Hi,cnn);o->tr=0;}else{cm_T(Hi,o->G);cm_T(Gi,o->H);o->tr=1;}}
// ----- GL_n list -----
static int NGL; static unsigned char *GL;
static int Erep[5]; // index of E_r
static GE *HR[5]; static int NHR[5];
static int *ORBREP[5]; static GE *TAU[5]; // per matrix: rep index and tau with tau(M)=rep
static int *STOFF[5],*STCNT[5]; static GE *STL[5]; // per rep: stabiliser list (offset into STL, count) indexed by rep index
static int RLEN[5];
static void enum_gl(void){NGL=0;GL=malloc((size_t)CNP*cnn);unsigned char a[16];for(int x=0;x<CNP;x++){cm_dig(x,a);if(cm_rank(a)==cn){memcpy(GL+(size_t)NGL*cnn,a,cnn);NGL++;}}}
// element h with h(t) = E_r (t of rank r)
static void map_to_E(int t,GE*h){unsigned char a[16];cm_dig(t,a);
  // row reduce: P a = R (reduced row echelon), then column ops: R Q = E_r. Brute force small: search P from GL? use elimination.
  int A[4][4],P[4][4];for(int i=0;i<cn;i++)for(int j=0;j<cn;j++){A[i][j]=a[i*cn+j];P[i][j]=(i==j);}
  int r=0,piv[4];
  for(int c=0;c<cn&&r<cn;c++){int p=-1;for(int i=r;i<cn;i++)if(A[i][c]){p=i;break;}if(p<0)continue;
    for(int j=0;j<cn;j++){int t2=A[r][j];A[r][j]=A[p][j];A[p][j]=t2;t2=P[r][j];P[r][j]=P[p][j];P[p][j]=t2;}
    int iv=GI[A[r][c]];for(int j=0;j<cn;j++){A[r][j]=GM[A[r][j]][iv];P[r][j]=GM[P[r][j]][iv];}
    for(int i=0;i<cn;i++)if(i!=r&&A[i][c]){int f=A[i][c];for(int j=0;j<cn;j++){A[i][j]=FSUBT(A[i][j],GM[f][A[r][j]]);P[i][j]=FSUBT(P[i][j],GM[f][P[r][j]]);}}
    piv[r]=c;r++;}
  // now A = RREF with pivots piv[0..r-1]; find Q with A Q = E_r: Q maps e_{piv[i]} ... construct Q^{-1} rows:
  // A Q = E_r  <=>  A = E_r Q^{-1}: first r rows of Q^{-1} equal first r rows of A; complete with unit rows e_j, j not pivot.
  unsigned char Qi[16];memset(Qi,0,16);for(int i=0;i<r;i++)for(int j=0;j<cn;j++)Qi[i*cn+j]=A[i][j];
  int row=r;for(int j=0;j<cn;j++){int isp=0;for(int i=0;i<r;i++)if(piv[i]==j)isp=1;if(!isp){Qi[row*cn+j]=1;row++;}}
  unsigned char Q[16];if(!cm_inv(Qi,Q)){fprintf(stderr,"map_to_E bug\n");exit(1);}
  for(int i=0;i<cn;i++)for(int j=0;j<cn;j++)h->G[i*cn+j]=P[i][j];memcpy(h->H,Q,cnn);h->tr=0;
  if(ge_apply(h,t)!=Erep[r]){fprintf(stderr,"map_to_E check failed\n");exit(1);}}
static unsigned int rngs=12345;static unsigned int rnd(void){rngs=rngs*1103515245u+12345u;return rngs>>8;}
// ----- orbit structure of an explicit group K (list of elements) on all matrices -----
typedef struct{int nK;GE*K;int*rep;GE*tau;int*osz;int*stoff;int*stcnt;GE*stl;int norb;}Level;
static GE IDE;
static void build_level(Level*L,GE*K,int nK){
  L->nK=nK;L->K=K;L->rep=malloc(sizeof(int)*CNP);L->tau=malloc(sizeof(GE)*CNP);L->osz=malloc(sizeof(int)*CNP);
  L->stoff=malloc(sizeof(int)*CNP);L->stcnt=calloc(CNP,sizeof(int));
  int NGEN=nK<24?nK:24;
  GE *emap=malloc(sizeof(GE)*CNP);int*queue=malloc(sizeof(int)*CNP);
  for(int attempt=0;;attempt++){
    GE gens[96];for(int i=0;i<NGEN;i++)gens[i]=(nK<=24)?K[i]:K[rnd()%nK];
    for(int x=0;x<CNP;x++)L->rep[x]=-1;
    int stcap=1<<12,stn=0;L->stl=malloc(sizeof(GE)*stcap);L->norb=0;int fail=0;
    for(int x=0;x<CNP&&!fail;x++){if(L->rep[x]>=0)continue;
      int qh=0,qt=0;queue[qt++]=x;L->rep[x]=x;emap[x]=IDE;
      while(qh<qt){int y=queue[qh++];for(int gi=0;gi<NGEN;gi++){int z=ge_apply(&gens[gi],y);if(L->rep[z]<0){L->rep[z]=x;ge_comp(&gens[gi],&emap[y],&emap[z]);queue[qt++]=z;}}}
      int sc=0;L->stoff[x]=stn;
      for(int t=0;t<nK;t++)if(ge_apply(&K[t],x)==x){if(stn+1>stcap){stcap*=2;L->stl=realloc(L->stl,sizeof(GE)*stcap);}L->stl[stn++]=K[t];sc++;}
      L->stcnt[x]=sc;
      if((long long)qt*sc!=nK){fail=1;break;}
      for(int i=0;i<qt;i++){int y=queue[i];ge_invert(&emap[y],&L->tau[y]);L->osz[y]=qt;}
      L->norb++;}
    if(!fail)break;
    free(L->stl);NGEN=NGEN*2>96?96:NGEN*2;if(attempt>6){fprintf(stderr,"build_level: cannot generate\n");exit(1);}}
  free(emap);free(queue);}
static Level LV0[5]; static Level **LV1; // LV1[r][R1] lazily
static Level*get_lv1(int r,int R1){Level**slot=&LV1[r*CNP+R1];if(!*slot){*slot=malloc(sizeof(Level));
    build_level(*slot,LV0[r].stl+LV0[r].stoff[R1],LV0[r].stcnt[R1]);}
  return *slot;}
static void build_rank(int r){
  int cap=1024;HR[r]=malloc(sizeof(GE)*cap);NHR[r]=0;
  int rowsz=r*cn;int nb=1;for(int i=0;i<rowsz;i++)nb*=cq;
  int *bcnt=calloc(nb+1,sizeof(int));int *bidx=malloc(sizeof(int)*NGL);
  for(int g=0;g<NGL;g++){int key=0;for(int i=0;i<rowsz;i++)key=key*cq+GL[(size_t)g*cnn+i];bcnt[key+1]++;}
  for(int b=0;b<nb;b++)bcnt[b+1]+=bcnt[b];int *fill=malloc(sizeof(int)*(nb+1));memcpy(fill,bcnt,sizeof(int)*(nb+1));
  for(int g=0;g<NGL;g++){int key=0;for(int i=0;i<rowsz;i++)key=key*cq+GL[(size_t)g*cnn+i];bidx[fill[key]++]=g;}
  for(int g=0;g<NGL;g++){unsigned char*G=GL+(size_t)g*cnn;unsigned char Gi[16];cm_inv(G,Gi);
    int ok=1;for(int i=r;i<cn&&ok;i++)for(int j=0;j<r;j++)if(Gi[i*cn+j]){ok=0;break;}if(!ok)continue;
    unsigned char want[16];memset(want,0,16);for(int i=0;i<r;i++)for(int j=0;j<r;j++)want[i*cn+j]=Gi[i*cn+j];
    int key=0;for(int i=0;i<rowsz;i++)key=key*cq+want[i];
    for(int t=bcnt[key];t<bcnt[key+1];t++){unsigned char*H=GL+(size_t)bidx[t]*cnn;
      for(int tr=0;tr<2;tr++){if(NHR[r]+1>cap){cap*=2;HR[r]=realloc(HR[r],sizeof(GE)*cap);}GE*e=&HR[r][NHR[r]++];memcpy(e->G,G,cnn);memcpy(e->H,H,cnn);e->tr=tr;}}}
  free(bcnt);free(bidx);free(fill);
  for(int t=0;t<NHR[r];t+=1+NHR[r]/50)if(ge_apply(&HR[r][t],Erep[r])!=Erep[r]){fprintf(stderr,"stab bug\n");exit(1);}
  build_level(&LV0[r],HR[r],NHR[r]);
  fprintf(stderr,"canon: rank %d: |H_r|=%d, %d orbits on M_n\n",r,NHR[r],LV0[r].norb);}
static void canon_init(int qq,int nn){cq=qq;cn=nn;cnn=nn*nn;CNP=1;for(int i=0;i<cnn;i++){cpw[i]=CNP;CNP*=cq;}
  field_tables(cq);for(int a=1;a<cq;a++)CINV[a]=GI[a];
  memset(&IDE,0,sizeof IDE);for(int i=0;i<cn;i++){IDE.G[i*cn+i]=1;IDE.H[i*cn+i]=1;}
  enum_gl();
  for(int r=0;r<=cn;r++){unsigned char e[16];memset(e,0,16);for(int i=0;i<r;i++)e[i*cn+i]=1;Erep[r]=cm_idx(e);}
  LV1=calloc((size_t)5*CNP,sizeof(Level*));
  for(int r=1;r<=cn;r++)build_rank(r);}
static int csub(int a,int b){unsigned char x[16],y[16];cm_dig(a,x);cm_dig(b,y);for(int i=0;i<cnn;i++)x[i]=FSUBT(x[i],y[i]);return cm_idx(x);}
static int crank(int x){unsigned char a[16];cm_dig(x,a);return cm_rank(a);}
static int cmpint(const void*a,const void*b){int x=*(const int*)a,y=*(const int*)b;return (x>y)-(x<y);}
static int lexlt(const int*a,const int*b,int l){for(int i=0;i<l;i++)if(a[i]!=b[i])return a[i]<b[i];return 0;}
// canonical form of a k-set S (distinct, k>=4): out = (r, R1, R2, sorted images of the other k-4 points); length k-1.
// Choices: (o,t) of minimal rank r with minimal pair key; w maximising the H_r-orbit size of T[w], then minimal R1;
// x maximising the K1-orbit size (K1 = Stab_{H_r}(R1)), then minimal R2; final minimum over K2 = Stab_{K1}(R2).
static int canon_set(const int*S,int k,int*out){
  int rk[16][16];int rmin=99;
  for(int i=0;i<k;i++)for(int j=0;j<k;j++){rk[i][j]=(i==j)?0:crank(csub(S[j],S[i]));if(i!=j&&rk[i][j]<rmin)rmin=rk[i][j];}
  long vkey[16];for(int i=0;i<k;i++){int c[5]={0};for(int j=0;j<k;j++)if(j!=i)c[rk[i][j]]++;long v=0;for(int r=0;r<=4;r++)v=v*17+c[r];vkey[i]=v;}
  long pkey[16][16];long best=-1;
  for(int i=0;i<k;i++)for(int j=0;j<k;j++){if(i==j||rk[i][j]!=rmin){pkey[i][j]=-1;continue;}pkey[i][j]=vkey[i]*100000+vkey[j];if(best<0||pkey[i][j]<best)best=pkey[i][j];}
  Level*L0=&LV0[rmin];
  // pass A: best (w-key) ; pass B: best (x-key) ; pass C: final
  long bw=-1,bx=-1;int have=0;int bestimg[16];int R1b=-1,R2b=-1;
  for(int pass=0;pass<3;pass++)
  for(int i=0;i<k;i++)for(int j=0;j<k;j++){if(pkey[i][j]!=best)continue;
    GE h;map_to_E(csub(S[j],S[i]),&h);
    int T[16];for(int l=0;l<k;l++)T[l]=ge_apply(&h,csub(S[l],S[i]));
    for(int w=0;w<k;w++){if(w==i||w==j)continue;
      int R1=L0->rep[T[w]];long wk=(long)(CNP-L0->osz[T[w]])*CNP+R1;
      if(pass==0){if(bw<0||wk<bw)bw=wk;continue;}
      if(wk!=bw)continue;
      Level*L1=get_lv1(rmin,R1);
      int U[16];for(int l=0;l<k;l++)U[l]=ge_apply(&L0->tau[T[w]],T[l]);
      for(int x=0;x<k;x++){if(x==i||x==j||x==w)continue;
        int R2=L1->rep[U[x]];long xk=(long)(CNP-L1->osz[U[x]])*CNP+R2;
        if(pass==1){if(bx<0||xk<bx)bx=xk;continue;}
        if(xk!=bx)continue;
        int V[16],nv=0;GE*t2=&L1->tau[U[x]];for(int l=0;l<k;l++)if(l!=i&&l!=j&&l!=w&&l!=x)V[nv++]=ge_apply(t2,U[l]);
        GE*st=L1->stl+L1->stoff[R2];int sc=L1->stcnt[R2];int cur[16];
        for(int s=0;s<sc;s++){for(int l=0;l<nv;l++)cur[l]=ge_apply(&st[s],V[l]);qsort(cur,nv,sizeof(int),cmpint);
          if(!have||lexlt(cur,bestimg,nv)){memcpy(bestimg,cur,nv*sizeof(int));have=1;R1b=R1;R2b=R2;}}}}}
  out[0]=rmin;out[1]=R1b;out[2]=R2b;for(int l=0;l<k-4;l++)out[3+l]=bestimg[l];return k-1;}
static void canon_rep(const int*cf,int k,int*S){S[0]=0;S[1]=Erep[cf[0]];S[2]=cf[1];
  // R2 lives in the frame after tau of w: the representative set is {0, E_r, R1, R2, images}
  S[3]=cf[2];for(int l=0;l<k-4;l++)S[4+l]=cf[3+l];}
static GE random_G(void){GE g;for(;;){int a=rnd()%NGL,b=rnd()%NGL;memcpy(g.G,GL+(size_t)a*cnn,cnn);memcpy(g.H,GL+(size_t)b*cnn,cnn);g.tr=rnd()&1;return g;}}
static int canon_selftest(const int*S,int k,int trials){int c0[16],c1[16];int L=canon_set(S,k,c0);
  for(int t=0;t<trials;t++){GE g=random_G();int C=rnd()%CNP;int S2[16];for(int i=0;i<k;i++){unsigned char a[16],b[16];int y=ge_apply(&g,S[i]);cm_dig(y,a);cm_dig(C,b);for(int l=0;l<cnn;l++)a[l]=GA[a[l]][b[l]];S2[i]=cm_idx(a);}
    // shuffle
    for(int i=k-1;i>0;i--){int j=rnd()%(i+1);int x=S2[i];S2[i]=S2[j];S2[j]=x;}
    canon_set(S2,k,c1);if(memcmp(c0,c1,L*sizeof(int))){return 0;}}
  return 1;}
#endif
