// field.h -- table-driven arithmetic of F_q, q in {2,3,4,5}; F_4 = {0,1,w,w^2} coded 0,1,2,3 with addition = XOR.
#ifndef FIELD_H
#define FIELD_H
static int GA[8][8],GM[8][8],GN[8],GI[8],GQ;
static void field_tables(int qq){GQ=qq;
  for(int a=0;a<qq;a++)for(int b=0;b<qq;b++){
    if(qq==4){static const int M4[4][4]={{0,0,0,0},{0,1,2,3},{0,2,3,1},{0,3,1,2}};GA[a][b]=a^b;GM[a][b]=M4[a][b];}
    else{GA[a][b]=(a+b)%qq;GM[a][b]=a*b%qq;}}
  for(int a=0;a<qq;a++)for(int b=0;b<qq;b++){if(GA[a][b]==0)GN[a]=b;if(GM[a][b]==1)GI[a]=b;}}
#define FSUBT(a,b) GA[a][GN[b]]
static int g_det(int n,const int*a0){int a[64];for(int i=0;i<n*n;i++)a[i]=a0[i];int d=1;
  for(int c=0;c<n;c++){int p=-1;for(int i=c;i<n;i++)if(a[i*n+c]){p=i;break;}if(p<0)return 0;
    if(p!=c){for(int j=0;j<n;j++){int t=a[c*n+j];a[c*n+j]=a[p*n+j];a[p*n+j]=t;}d=GN[d];}
    d=GM[d][a[c*n+c]];int iv=GI[a[c*n+c]];
    for(int i=c+1;i<n;i++)if(a[i*n+c]){int f=GM[a[i*n+c]][iv];for(int j=c;j<n;j++)a[i*n+j]=FSUBT(a[i*n+j],GM[f][a[c*n+j]]);}}
  return d;}
static int g_rank(int r,int c,const int*a0){int a[64];for(int i=0;i<r*c;i++)a[i]=a0[i];int rk=0;
  for(int col=0;col<c&&rk<r;col++){int p=-1;for(int i=rk;i<r;i++)if(a[i*c+col]){p=i;break;}if(p<0)continue;
    for(int j=0;j<c;j++){int t=a[rk*c+j];a[rk*c+j]=a[p*c+j];a[p*c+j]=t;}int iv=GI[a[rk*c+col]];
    for(int i=0;i<r;i++)if(i!=rk&&a[i*c+col]){int f=GM[a[i*c+col]][iv];for(int j=0;j<c;j++)a[i*c+j]=FSUBT(a[i*c+j],GM[f][a[rk*c+j]]);}rk++;}
  return rk;}
#endif
