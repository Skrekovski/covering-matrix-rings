// menum.c -- orbit representatives of covering k-sets of M_N(F_q) (q prime), i.e. k-sets D with
//            every Z in M_N having some d in D with det(Z - d) = 0.
// Reduction (valid for every k-set, k >= 4): let r = minimal rank of a difference; translate/transform so that
// {0, E_r} is a pair at rank distance r; among the other points take one, w, with minimal H_r-orbit representative R1
// (H_r = Stab(E_r)) and move it to R1; among the remaining points take one, x, with minimal K1-orbit representative R2
// (K1 = Stab_{H_r}(R1)) and move it to R2.  Then D = {0, E_r, R1, R2} + (k-4) points y with
//    rank of all differences >= r,  rep_{H_r}(y) >= R1,  rep_{K1}(y) >= R2.
// The remaining points are found by DFS branching on an uncovered matrix (each covering set is found once per
// ordering, duplicates are removed by the exact canonical form of canon.h).
// usage: menum q N k [r_only] > reps     (output "k s_1..s_k" N x N indices)
// env: PROG=1 progress
#include "qh.h"
#include "canon.h"
static int K;static int S[16];static long long leaves=0,nodes=0;
static unsigned char *RK;
static int *CHT;static size_t CCAP=1<<16,CN_=0;static int CL;
static u64 hc(const int*c){u64 h=1469598103934665603ULL;for(int i=0;i<CL;i++){h^=(u64)c[i]+0x9e37;h*=1099511628211ULL;}return h;}
static int cins(const int*cf){if(CN_*2>CCAP){int*o=CHT;size_t oc=CCAP;CCAP*=2;CHT=calloc(CCAP*(CL+1),sizeof(int));CN_=0;
    for(size_t i=0;i<oc;i++)if(o[i*(CL+1)]){size_t h=hc(o+i*(CL+1)+1)&(CCAP-1);while(CHT[h*(CL+1)])h=(h+1)&(CCAP-1);memcpy(CHT+h*(CL+1),o+i*(CL+1),(CL+1)*sizeof(int));CN_++;}free(o);}
  size_t h=hc(cf)&(CCAP-1);while(CHT[h*(CL+1)]){if(!memcmp(CHT+h*(CL+1)+1,cf,CL*sizeof(int)))return 0;h=(h+1)&(CCAP-1);}
  CHT[h*(CL+1)]=1;memcpy(CHT+h*(CL+1)+1,cf,CL*sizeof(int));CN_++;return 1;}
static int dif(int a,int b){return pk2idx(pk_sub(PK[a],PK[b]));}
static int R;
static void leaf(void){leaves++;int cf[16];canon_set(S,K,cf);if(cins(cf)){printf("%d",K);for(int i=0;i<K;i++)printf(" %d",S[i]);printf("\n");fflush(stdout);}}
static u64 *UL[16],*AL[16];
// count |ball(p) & U| bound: sum of the largest `rem` values must reach |U|
static int popU(const u64*U){int c=0;for(int w=0;w<W;w++)c+=__builtin_popcountll(U[w]);return c;}
static void dfs(int d){
  nodes++;
  u64*U=UL[d],*A=AL[d];
  int nu=popU(U);
  if(nu==0){ // all covered: fill remaining with any allowed points (ordered, index increasing above S[d-1]? -> all subsets)
    // choose the remaining K-d points from A (as a set) -- rare for minimum k
    if(d==K){leaf();return;}
    int cand[1024],nc=0;for(int w=0;w<W;w++){u64 a=A[w];while(a){int p=w*64+__builtin_ctzll(a);a&=a-1;if(nc<1024)cand[nc++]=p;}}
    // recursive subset enumeration with rank constraints
    int idx[16];int t=K-d;
    // simple recursion
    int st[16];int lvl=0;st[0]=-1;
    while(lvl>=0){st[lvl]++;if(st[lvl]>=nc){lvl--;continue;}
      int p=cand[st[lvl]];int ok=1;for(int i=1;i<d+lvl;i++){int pi=(i<d)?S[i]:cand[idx[i-d]];if(RK[dif(p,pi)]<R){ok=0;break;}}
      if(!ok)continue;idx[lvl]=st[lvl];
      if(lvl==t-1){for(int i=0;i<t;i++)S[d+i]=cand[idx[i]];leaf();}
      else{lvl++;st[lvl]=st[lvl-1];}}
    return;}
  if(d==K)return;
  int rem=K-d;
  // choose uncovered z with fewest allowed coverers; compute coverage counts for bound
  int bz=-1,bc=1<<30;
  for(int w=0;w<W;w++){u64 u=U[w];while(u){int z=w*64+__builtin_ctzll(u);u&=u-1;
      const u64*b=BALLT+(size_t)z*W;int c=0;for(int v=0;v<W;v++)c+=__builtin_popcountll(A[v]&b[v]);if(c<bc){bc=c;bz=z;if(c==0)return;}}}
  if(rem<=3||nu>0){ // bound: top-rem coverage
    int top[16]={0};
    for(int w=0;w<W;w++){u64 a=A[w];while(a){int p=w*64+__builtin_ctzll(a);a&=a-1;const u64*b=BALLT+(size_t)p*W;int c=0;for(int v=0;v<W;v++)c+=__builtin_popcountll(U[v]&b[v]);
        if(c>top[rem-1]){int i=rem-1;while(i>0&&top[i-1]<c){top[i]=top[i-1];i--;}top[i]=c;}}}
    int s=0;for(int i=0;i<rem;i++)s+=top[i];if(s<nu)return;}
  u64*A2=AL[d+1];memcpy(A2,A,W*8);
  const u64*bz_b=BALLT+(size_t)bz*W;
  for(int w=0;w<W;w++){u64 c=A[w]&bz_b[w];while(c){int p=w*64+__builtin_ctzll(c);c&=c-1;
      A2[p>>6]&=~(1ULL<<(p&63)); // exclude p from later siblings and from the subtree
      // rank constraint for the subtree: remove points too close to p
      S[d]=p;
      u64*U2=UL[d+1];const u64*bp=BALLT+(size_t)p*W;for(int v=0;v<W;v++)U2[v]=U[v]&~bp[v];
      // child allowed set = A2 minus points at rank distance < R from p
      static u64 SAVE[16][1024];memcpy(SAVE[d],A2,W*8);
      if(R>1){for(int v=0;v<W;v++){u64 a=A2[v];while(a){int y=v*64+__builtin_ctzll(a);a&=a-1;if(RK[dif(y,p)]<R)A2[y>>6]&=~(1ULL<<(y&63));}}}
      // child uses AL[d+1] as its allowed set; it may modify AL[d+2]...
      dfs(d+1);
      memcpy(A2,SAVE[d],W*8);}}}
int main(int argc,char**argv){int qq=atoi(argv[1]),NNd=atoi(argv[2]);K=atoi(argv[3]);int ronly=argc>4?atoi(argv[4]):0;
  qh_init(qq,NNd);if(!BALLT){fprintf(stderr,"needs ball table\n");return 1;}
  canon_init(qq,NNd);CL=K-1;CHT=calloc(CCAP*(CL+1),sizeof(int));
  RK=malloc(NP);for(int x=0;x<NP;x++){int a[16];idx2dig(x,a);RK[x]=rankn(N,N,a);}
  for(int i=0;i<16;i++){UL[i]=calloc(W,8);AL[i]=calloc(W,8);}
  double t0=now();int prog=getenv("PROG")!=0;
  for(R=1;R<=N;R++){if(ronly&&R!=ronly)continue;int E=Erep[R];long long l0=leaves;
    Level*L0=&LV0[R];
    for(int R1=0;R1<NP;R1++){if(L0->rep[R1]!=R1)continue;if(R1==0||R1==E)continue;if(RK[R1]<R||RK[dif(R1,E)]<R)continue;
      Level*L1=get_lv1(R,R1);
      for(int R2=0;R2<NP;R2++){if(L1->rep[R2]!=R2)continue;if(R2==0||R2==E||R2==R1)continue;
        if(L0->rep[R2]<R1)continue;if(RK[R2]<R||RK[dif(R2,E)]<R||RK[dif(R2,R1)]<R)continue;
        S[0]=0;S[1]=E;S[2]=R1;S[3]=R2;
        u64*U=UL[4],*A=AL[4];for(int w=0;w<W;w++){U[w]=FULL[w];A[w]=0;}
        for(int i=0;i<4;i++){const u64*b=BALLT+(size_t)S[i]*W;for(int w=0;w<W;w++)U[w]&=~b[w];}
        for(int y=0;y<NP;y++){if(y==0||y==E||y==R1||y==R2)continue;if(L0->rep[y]<R1||L1->rep[y]<R2)continue;
          if(RK[y]<R||RK[dif(y,E)]<R||RK[dif(y,R1)]<R||RK[dif(y,R2)]<R)continue;A[y>>6]|=1ULL<<(y&63);}
        if(K==4){if(popU(U)==0)leaf();continue;}
        dfs(4);}
      if(prog)fprintf(stderr,"r=%d R1=%d done: nodes %lld leaves %lld classes %zu  %.1fs\n",R,R1,nodes,leaves,CN_,now()-t0);}
    fprintf(stderr,"menum q=%d N=%d k=%d r=%d: leaves %lld\n",q,N,K,R,leaves-l0);}
  fprintf(stderr,"menum q=%d N=%d k=%d: nodes %lld leaves %lld orbits %zu time %.1fs\n",q,N,K,nodes,leaves,CN_,now()-t0);}
