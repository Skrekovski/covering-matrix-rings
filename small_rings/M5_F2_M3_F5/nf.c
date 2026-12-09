// nf.c -- exhaustive search for coverings of M_n(F_q) (q prime, n = N+1 <= 5) with m <= n(q-1) members in the slice normal
// form (generalisation of ../M3_F4/obnf.c from n = 3 to general n; written independently).
//
// Normal form.  D covers M_n iff for all X some d in D has det(X+d) = 0.  If m <= n(q-1), the m points D e_n miss an
// affine hyperplane (Jamison / Brouwer-Schrijver), so after X -> PXQ + C every member has corner t = d_nn != 0.
// Write d = [[A, c],[r, t]], u = 1/t, gamma = c/t, rho = r/t, sigma = c r/t - A.  For X = [[Z, x],[y, 0]]:
//      det(X+d) = t det(Z - P_d(x,y)),   P_d(x,y) = sigma + gamma y + x rho + u x y   (Schur complement).
// So in every coset (x,y) of the hyperplane X_nn = 0 the multiset {P_d(x,y)} covers M_N (N = n-1).
// Base coset (0,0): {sigma_d} is an m-multiset covering M_N, taken up to the symmetry group of M_N (cfg file).
// Member 0 is normalised to (rho,gamma,u) = (0,0,1) (shifts/scalings X -> [[I,a],[0,p]] X [[I,0],[b,p']]).
// Merge budget: a covering multiset of M_N has >= kappa_N distinct points, so in every nondegenerate coset at most
// MB = m - kappa_N points coincide (MAXMERGE overrides, e.g. for the "max merge class" split).
// Stage R: rho-lists from cosets (x,0); Stage G: gamma-lists from cosets (0,y); Stage J: joint DFS with mixed cosets.
// Leaf: all cosets of the hyperplanes X_nn = s (s != 0) are checked (members with t+s = 0 handled exactly), and every
// surviving set is verified by brute force over all q^(n^2) matrices with determinants.
// usage: nf q n m cfgfile kappaN [first last]
// env: MAXMERGE=k, STOP=1 (stop at first covering), OUT=file (append coverings: "m idx_1 .. idx_m" of n x n matrices,
//      index = sum d_ij q^(i n + j), convention det(X + d)).
#include "qh.h"
#include "canon.h"
#define MAXM 13
static int n,m,KN,MB;
static int SIG[MAXM]; static u64 SIGP[MAXM];
static int *VADD,*VSCAL; // VADD[a*NV+b], VSCAL[c*NV+a]
static u64 **COVL; // [(m+1)*NV] -> W words
static u64 **SUFL;
static int PTL[MAXM][32][32];
static int PTS[32][MAXM];
static long long nodesL; static int LBOUND=0;
typedef struct{int n,cap;unsigned char*v;}List;
static void ladd(List*L,const int*a){if(L->n==L->cap){L->cap=L->cap?2*L->cap:1024;L->v=realloc(L->v,(size_t)L->cap*m);}for(int i=0;i<m;i++)L->v[(size_t)L->n*m+i]=(unsigned char)a[i];L->n++;}
static List *LOUT; static int curv[MAXM];
static u64 *TMPW;
static void dfsL(int j){
  nodesL++;
  if(j==m){ladd(LOUT,curv);return;}
  for(int v=0;v<NV;v++){
    if(j==0&&v)break;
    int ok=1;
    for(int x=1;x<NV&&ok;x++){int p=PTL[j][x][v];
      int dist=0;for(int i=0;i<=j;i++){int pi=(i==j)?p:PTS[x][i];int seen=0;for(int l=0;l<i;l++)if(PTS[x][l]==pi){seen=1;break;}if(!seen)dist++;}
      if(j+1-dist>MB){ok=0;break;}
      u64*dst=COVL[(j+1)*NV+x];const u64*src=COVL[j*NV+x];const u64*suf=SUFL[(j+1)*NV+x];
      memcpy(dst,src,W*8);ball_or(dst,p);
      for(int w=0;w<W;w++)if((dst[w]|suf[w])!=FULL[w]){ok=0;break;}}
    if(!ok)continue;
    if(LBOUND&&m-(j+1)>=2){ // counting bound: sum over remaining members of max |U_x & ball| >= |U_x|
      for(int x=1;x<NV&&ok;x++){const u64*cv=COVL[(j+1)*NV+x];int nu=0;for(int w=0;w<W;w++)nu+=__builtin_popcountll(FULL[w]&~cv[w]);
        int tot=0;for(int i=j+1;i<m&&tot<nu;i++){int best=0;for(int vv=0;vv<NV;vv++){int p=PTL[i][x][vv];int c=0;
              if(BALLT){const u64*b=BALLT+(size_t)p*W;for(int w=0;w<W;w++)c+=__builtin_popcountll(b[w]&~cv[w]&FULL[w]);}
              else{int l=p&63,h=p>>6;const u64*sl=SLX+(size_t)l*W;for(int w=0;w<W;w++)c+=__builtin_popcountll(sl[w^h]&~cv[w]&FULL[w]);}
              if(c>best)best=c;}tot+=best;}
        if(tot<nu)ok=0;}
      if(!ok)continue;}
    for(int x=1;x<NV;x++)PTS[x][j]=PTL[j][x][v];
    curv[j]=v;dfsL(j+1);}}
static void stageL(int transposed,List*out){
  for(int i=0;i<m;i++)for(int x=0;x<NV;x++)for(int v=0;v<NV;v++)PTL[i][x][v]=pk2idx(pk_add(SIGP[i],transposed?OUTP[v*NV+x]:OUTP[x*NV+v]));
  for(int x=0;x<NV;x++)memset(SUFL[m*NV+x],0,W*8);
  for(int j=m-1;j>=0;j--)for(int x=0;x<NV;x++){memcpy(SUFL[j*NV+x],SUFL[(j+1)*NV+x],W*8);for(int v=0;v<NV;v++){if(j==0&&v)break;ball_or(SUFL[j*NV+x],PTL[j][x][v]);}}
  for(int x=0;x<NV;x++)memset(COVL[x],0,W*8);
  out->n=0;LOUT=out;nodesL=0;dfsL(0);}
static int cmpm(const void*a,const void*b){return memcmp(a,b,m);}
// ---------------- stage J ----------------
static List LR,LG;
static int NXY,*XS,*YS,*CORD; static u64 *XYU; // XYU[u*NXY+c] packed u x y
static u64 **COVJ; // [(m+1)*NXY]
static int *PTJ;   // PTJ[c*MAXM+j]
static int rhoA[MAXM],gamA[MAXM],uA[MAXM];
static long long nodesJ,hyp0,fullsols,totcov=0;
static int stopfirst=0; static FILE*OUTF=0;
// leaf data
static int NFC; static int *FCS,*FCX,*FCY,*FORD; static u64 *TABQ2=0; // q=2: TABQ2[(a*NV+b)*W] = {M : b adj(M) a = 0}
static long long leafrej=0;
static int DOCANON=0; static int *CH; static size_t CHCAP=1<<16,CHN=0; static int CFL; static long long newcls=0;
static u64 chh(const int*c){u64 h=1469598103934665603ULL;for(int i=0;i<CFL;i++){h^=(u64)c[i]+0x9e37;h*=1099511628211ULL;}return h;}
static int chins(const int*cf){ // 1 if new
  if(CHN*2>CHCAP){int*o=CH;size_t oc=CHCAP;CHCAP*=2;CH=calloc(CHCAP*(CFL+1),sizeof(int));CHN=0;
    for(size_t i=0;i<oc;i++)if(o[i*(CFL+1)]){size_t h=chh(o+i*(CFL+1)+1)&(CHCAP-1);while(CH[h*(CFL+1)])h=(h+1)&(CHCAP-1);memcpy(CH+h*(CFL+1),o+i*(CFL+1),(CFL+1)*sizeof(int));CHN++;}free(o);}
  size_t h=chh(cf)&(CHCAP-1);while(CH[h*(CFL+1)]){if(!memcmp(CH+h*(CFL+1)+1,cf,CFL*sizeof(int)))return 0;h=(h+1)&(CHCAP-1);}
  CH[h*(CFL+1)]=1;memcpy(CH+h*(CFL+1)+1,cf,CFL*sizeof(int));CHN++;return 1;}

static void member_mat(int i,int*t,u64*A,int*c,int*r){int tt=FINV[uA[i]];*t=tt;*c=VSCAL[tt*NV+gamA[i]];*r=VSCAL[tt*NV+rhoA[i]];
  *A=pk_sub(pk_scal(tt,OUTP[gamA[i]*NV+rhoA[i]]),SIGP[i]);}
static long long pwn[32];
static void nmat_digits(int t,u64 A,int c,int r,int*a){
  for(int i=0;i<N;i++)for(int j=0;j<N;j++)a[i*n+j]=(A>>(4*(i*N+j)))&15;
  for(int i=0;i<N;i++){a[i*n+N]=vdig(c,i);a[N*n+i]=vdig(r,i);}a[N*n+N]=t;}
static int degen_cov(u64 A,int a,int b,int z){ // det [[Z+A, a],[b,0]] == 0 ?
  u64 M=pk_add(PK[z],A);int mm[64];
  for(int i=0;i<N;i++)for(int j=0;j<N;j++)mm[i*n+j]=(M>>(4*(i*N+j)))&15;
  for(int i=0;i<N;i++){mm[i*n+N]=vdig(a,i);mm[N*n+i]=vdig(b,i);}mm[N*n+N]=0;
  return detn(n,mm)==0;}
static int full_leaf(void){
  int T[MAXM],C[MAXM],R[MAXM];u64 A[MAXM];int Aidx[MAXM];
  for(int i=0;i<m;i++){member_mat(i,&T[i],&A[i],&C[i],&R[i]);Aidx[i]=pk2idx(A[i]);}
  u64*U=TMPW;
  for(int k=0;k<NFC;k++){int f=FORD[k];int s=FCS[f],x=FCX[f],y=FCY[f];
    for(int w=0;w<W;w++)U[w]=FULL[w];
    int degl[MAXM],nd=0,allcov=0;
    for(int i=0;i<m&&!allcov;i++){int ts=GA[T[i]][s];int a=VADD[x*NV+C[i]],b=VADD[y*NV+R[i]];
      if(ts){u64 cen=pk_sub(pk_scal(FINV[ts],OUTP[a*NV+b]),A[i]);int p=pk2idx(cen);
        // U &= ~ball(p)
        if(BALLT){const u64*bb=BALLT+(size_t)p*W;for(int w=0;w<W;w++)U[w]&=~bb[w];}
        else{int l=p&63,h=p>>6;const u64*sl=SLX+(size_t)l*W;for(int w=0;w<W;w++)U[w]&=~sl[w^h];}}
      else{if(a==0||b==0)allcov=1;else degl[nd++]=i;}}
    if(allcov)continue;
    if(TABQ2){for(int d=0;d<nd;d++){int i=degl[d];int a=VADD[x*NV+C[i]],b=VADD[y*NV+R[i]];const u64*tb=TABQ2+(size_t)(a*NV+b)*W;
        int l=Aidx[i]&63,h=Aidx[i]>>6;for(int w=0;w<W;w++)U[w]&=~xorperm(tb[w^h],l);}
      nd=0;}
    int bad=0;
    for(int w=0;w<W&&!bad;w++){u64 u=U[w];while(u){int z=w*64+__builtin_ctzll(u);u&=u-1;int cov=0;
        for(int d=0;d<nd&&!cov;d++){int i=degl[d];cov=degen_cov(A[i],VADD[x*NV+C[i]],VADD[y*NV+R[i]],z);}
        if(!cov){bad=1;break;}}}
    if(bad){if(k){int t=FORD[k];memmove(FORD+1,FORD,k*sizeof(int));FORD[0]=t;}leafrej++;return 0;}}
  return 1;}
static int brute_verify(void){ // all q^(n^2) matrices, det(X + d) = 0 for some d
  int T[MAXM],C[MAXM],R[MAXM];u64 A[MAXM];int dm[MAXM][64];
  for(int i=0;i<m;i++){member_mat(i,&T[i],&A[i],&C[i],&R[i]);nmat_digits(T[i],A[i],C[i],R[i],dm[i]);}
  int n2=n*n;int x[64];memset(x,0,sizeof x);long long tot=1;for(int i=0;i<n2;i++)tot*=q;
  for(long long it=0;it<tot;it++){
    int ok=0;for(int i=0;i<m&&!ok;i++){int a[64];for(int k=0;k<n2;k++)a[k]=GA[x[k]][dm[i][k]];if(detn(n,a)==0)ok=1;}
    if(!ok)return 0;
    for(int k=0;k<n2;k++){if(++x[k]<q)break;x[k]=0;}}
  return 1;}
static void report(void){
  int T[MAXM],C[MAXM],R[MAXM];u64 A[MAXM];int dm[64];
  if(DOCANON){int S[MAXM];for(int i=0;i<m;i++){member_mat(i,&T[i],&A[i],&C[i],&R[i]);nmat_digits(T[i],A[i],C[i],R[i],dm);long long s=0;for(int k=0;k<n*n;k++)s+=dm[k]*pwn[k];S[i]=(int)s;}
    int cf[16];canon_set(S,m,cf);if(!chins(cf))return;newcls++;}
  int v=brute_verify();
  printf("COVERING verify=%d:",v);
  long long idx[MAXM];
  for(int i=0;i<m;i++){member_mat(i,&T[i],&A[i],&C[i],&R[i]);nmat_digits(T[i],A[i],C[i],R[i],dm);long long s=0;for(int k=0;k<n*n;k++)s+=dm[k]*pwn[k];idx[i]=s;printf(" %lld",s);}
  printf("  [sig rho gam u:");for(int i=0;i<m;i++)printf(" (%d,%d,%d,%d)",SIG[i],rhoA[i],gamA[i],uA[i]);printf("]\n");fflush(stdout);
  if(OUTF){fprintf(OUTF,"%d",m);for(int i=0;i<m;i++)fprintf(OUTF," %lld",idx[i]);fprintf(OUTF,"\n");fflush(OUTF);}
  if(!v){printf("ERROR: leaf passed but brute verification failed\n");exit(2);}
}
static int NU; static int UQ[8];

static void dfsJ(int j,int rlo,int rhi,int glo,int ghi){
  nodesJ++;
  if(j==m){hyp0++;if(full_leaf()){fullsols++;report();if(stopfirst){printf("STOP\n");exit(0);}}return;}
  for(int a=rlo;a<rhi;){int rv=LR.v[(size_t)a*m+j];int a2=a;while(a2<rhi&&LR.v[(size_t)a2*m+j]==rv)a2++;
    for(int b=glo;b<ghi;){int gv=LG.v[(size_t)b*m+j];int b2=b;while(b2<ghi&&LG.v[(size_t)b2*m+j]==gv)b2++;
      for(int ui=0;ui<NU;ui++){
        if(j==0&&ui)break;
        int u=UQ[ui];
        int bad=0;for(int i=0;i<j&&!bad;i++)if(SIG[i]==SIG[j]){int ki=(rhoA[i]*NV+gamA[i])*8+uA[i],kj=(rv*NV+gv)*8+u;if(ki==kj)bad=1;else if(i>0&&kj<ki)bad=1;}
        if(bad)continue;
        int ok=1,last=(j==m-1);
        u64 base=SIGP[j];
        for(int ci=0;ci<NXY&&ok;ci++){int c=CORD[ci];int x=XS[c],y=YS[c];
          int p=pk2idx(pk_add(pk_add(base,OUTP[gv*NV+y]),pk_add(OUTP[x*NV+rv],XYU[u*NXY+c])));
          int dup=0;for(int i=0;i<j;i++)if(PTJ[c*MAXM+i]==p)dup++;
          int bad2=0;
          if(dup){int mc=0;for(int i=0;i<j;i++){int pi=PTJ[c*MAXM+i];for(int l=0;l<i;l++)if(PTJ[c*MAXM+l]==pi){mc++;break;}}mc++;if(mc>MB)bad2=1;}
          if(!bad2){PTJ[c*MAXM+j]=p;int full=ball_or_chk(COVJ[(j+1)*NXY+c],COVJ[j*NXY+c],p);if(last&&!full)bad2=1;}
          if(bad2){ok=0;if(ci){int t=CORD[ci];memmove(CORD+1,CORD,ci*sizeof(int));CORD[0]=t;}break;}}
        if(!ok)continue;
        rhoA[j]=rv;gamA[j]=gv;uA[j]=u;
        dfsJ(j+1,a,a2,b,b2);}
      b=b2;}
    a=a2;}}
int main(int argc,char**argv){
  if(argc<6){fprintf(stderr,"usage: nf q n m cfgfile kappaN [first last]\n");return 1;}
  int qq=atoi(argv[1]);n=atoi(argv[2]);m=atoi(argv[3]);const char*cf=argv[4];KN=atoi(argv[5]);
  int first=argc>6?atoi(argv[6]):0,last=argc>7?atoi(argv[7]):1<<30;
  qh_init(qq,n-1);
  pwn[0]=1;for(int k=1;k<32;k++)pwn[k]=pwn[k-1]*q;
  MB=m-KN;if(getenv("MAXMERGE"))MB=atoi(getenv("MAXMERGE"));stopfirst=getenv("STOP")!=0;LBOUND=getenv("LBOUND")!=0;
  if(getenv("OUT"))OUTF=fopen(getenv("OUT"),"a");
  if(getenv("CANON")){DOCANON=1;canon_init(q,n);CFL=m-1;CH=calloc(CHCAP*(CFL+1),sizeof(int));}
  VADD=malloc(NV*NV*sizeof(int));VSCAL=malloc(8*NV*sizeof(int));
  for(int a=0;a<NV;a++)for(int b=0;b<NV;b++)VADD[a*NV+b]=vadd(a,b);for(int c=0;c<q;c++)for(int a=0;a<NV;a++)VSCAL[c*NV+a]=vscal(c,a);
  COVL=malloc((size_t)(m+1)*NV*sizeof(u64*));SUFL=malloc((size_t)(m+1)*NV*sizeof(u64*));
  for(int i=0;i<(m+1)*NV;i++){COVL[i]=calloc(W,8);SUFL[i]=calloc(W,8);}
  TMPW=calloc(W,8);
  NU=0;for(int a=1;a<q;a++)UQ[NU++]=a;
  NXY=(NV-1)*(NV-1);XS=malloc(NXY*sizeof(int));YS=malloc(NXY*sizeof(int));CORD=malloc(NXY*sizeof(int));
  {int c=0;for(int x=1;x<NV;x++)for(int y=1;y<NV;y++){XS[c]=x;YS[c]=y;c++;}}
  XYU=malloc((size_t)8*NXY*8);for(int u=0;u<q;u++)for(int c=0;c<NXY;c++)XYU[u*NXY+c]=pk_scal(u,OUTP[XS[c]*NV+YS[c]]);
  COVJ=malloc((size_t)(m+1)*NXY*sizeof(u64*));for(int i=0;i<(m+1)*NXY;i++)COVJ[i]=calloc(W,8);
  PTJ=malloc((size_t)NXY*MAXM*sizeof(int));
  NFC=(q-1)*NV*NV;FCS=malloc(NFC*sizeof(int));FCX=malloc(NFC*sizeof(int));FCY=malloc(NFC*sizeof(int));FORD=malloc(NFC*sizeof(int));
  {int k=0;for(int s=1;s<q;s++)for(int x=0;x<NV;x++)for(int y=0;y<NV;y++){FCS[k]=s;FCX[k]=x;FCY[k]=y;FORD[k]=k;k++;}}
  if(q==2){TABQ2=calloc((size_t)NV*NV*W,8);
    for(int a=0;a<NV;a++)for(int b=0;b<NV;b++)for(int z=0;z<NP;z++)if(degen_cov(0,a,b,z))TABQ2[(size_t)(a*NV+b)*W+(z>>6)]|=1ULL<<(z&63);}
  printf("nf q=%d n=%d m=%d kappa_N=%d mergebudget=%d cfg=%s range %d..%d (NP=%d W=%d BALLT=%d)\n",q,n,m,KN,MB,cf,first,last,NP,W,BALLT!=0);fflush(stdout);
  FILE*f=fopen(cf,"r");if(!f){printf("no cfg\n");return 1;}
  int k,ci=-1;double T0=now();long long totJ=0,totH=0,totF=0;
  while(fscanf(f,"%d",&k)==1){int s[MAXM];for(int i=0;i<k;i++)if(fscanf(f,"%d",&s[i])!=1)return 1;ci++;if(k!=m){printf("cfg size mismatch\n");return 1;}
    if(ci<first||ci>last)continue;
    double t0=now();memcpy(SIG,s,sizeof s);for(int i=0;i<m;i++)SIGP[i]=PK[SIG[i]];
    {for(int w=0;w<W;w++)TMPW[w]=0;for(int i=0;i<m;i++)ball_or(TMPW,SIG[i]);for(int w=0;w<W;w++)if(TMPW[w]!=FULL[w]){printf("cfg %d not covering\n",ci);return 1;}}
    stageL(0,&LR);long long nR=nodesL;stageL(1,&LG);long long nG=nodesL;
    { int perm[MAXM],cnt[MAXM];perm[0]=0;cnt[0]=0;
      for(int j=1;j<m;j++){u64 mr=0,mg=0;for(int t=0;t<LR.n;t++)mr|=1ULL<<LR.v[(size_t)t*m+j];for(int t=0;t<LG.n;t++)mg|=1ULL<<LG.v[(size_t)t*m+j];
        cnt[j]=__builtin_popcountll(mr)*__builtin_popcountll(mg);perm[j]=j;}
      for(int i=1;i<m;i++)for(int j=i+1;j<m;j++)if(cnt[perm[j]]<cnt[perm[i]]){int t=perm[i];perm[i]=perm[j];perm[j]=t;}
      int s2[MAXM];for(int j=0;j<m;j++)s2[j]=SIG[perm[j]];memcpy(SIG,s2,sizeof s2);for(int i=0;i<m;i++)SIGP[i]=PK[SIG[i]];
      unsigned char tmp[MAXM];
      for(int t=0;t<LR.n;t++){for(int j=0;j<m;j++)tmp[j]=LR.v[(size_t)t*m+perm[j]];memcpy(LR.v+(size_t)t*m,tmp,m);}
      for(int t=0;t<LG.n;t++){for(int j=0;j<m;j++)tmp[j]=LG.v[(size_t)t*m+perm[j]];memcpy(LG.v+(size_t)t*m,tmp,m);}}
    qsort(LR.v,LR.n,m,cmpm);qsort(LG.v,LG.n,m,cmpm);
    double t1=now();
    for(int c=0;c<NXY;c++){CORD[c]=c;memset(COVJ[c],0,W*8);}
    nodesJ=0;hyp0=0;long long f0=fullsols;
    if(LR.n&&LG.n)dfsJ(0,0,LR.n,0,LG.n);
    totJ+=nodesJ;totH+=hyp0;totF+=fullsols-f0;
    printf("cfg %d [",ci);for(int i=0;i<m;i++)printf("%s%d",i?" ":"",SIG[i]);
    printf("] R:%d(%lld) G:%d(%lld) J:%lld nodes, hyp0-solutions %lld, coverings %lld newclasses-total %lld  time %.2f+%.2fs\n",LR.n,nR,LG.n,nG,nodesJ,hyp0,fullsols-f0,newcls,t1-t0,now()-t1);fflush(stdout);}
  printf("DONE q=%d n=%d m=%d cfgs %d..%d: J-nodes %lld hyp0-solutions %lld leaf-rejected %lld coverings %lld classes(CANON) %lld time %.1fs\n",q,n,m,first,ci<last?ci:last,totJ,totH,leafrej,totF,newcls,now()-T0);
  return 0;
}
