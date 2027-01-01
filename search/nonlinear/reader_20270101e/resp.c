// Own flat responses on a torus of M^4 blocks (floating point). One component.
// usage: resp M kind  -> prints sums (all 16 reading-corner conventions)
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
static int M,L; static long NS;
static double Kinv[81][81]; // inverse of grounded Laplacian on the block (80 sites)
static long st[4];
#define IDX(a,b,c,d) ((((long)(a)*L+(b))*L+(c))*L+(d))
static int *co; // coords
static long *up,*dn;
static long site(int*x){return IDX(x[0],x[1],x[2],x[3]);}
static int off(int v){return v%3-1;}
static void curlTcurl(const double*w,double*r){ // w[4*s+mu]
  memset(r,0,sizeof(double)*4*NS);
  #pragma omp parallel for
  for(long s=0;s<NS;s++) for(int a=0;a<4;a++){ double t=0; 
    for(int c=0;c<4;c++) if(c!=a){
      long sc=up[4*s+c], sm=dn[4*s+c], sa=up[4*s+a], sma=up[4*sm+a];
      double c1=w[4*s+a]+w[4*sa+c]-w[4*sc+a]-w[4*s+c];
      double c2=w[4*sm+a]+w[4*sma+c]-w[4*s+a]-w[4*sm+c];
      t+=c1-c2; }
    r[4*s+a]=t; }
}
static long *blk; // blk[b*81+k] site list
static int NB;
static void proj(double*w){
  #pragma omp parallel for
  for(int b=0;b<NB;b++){
    double dv[81],ph[81];
    for(int k=0;k<81;k++){ long s=blk[81L*b+k]; double d=0;
      for(int a=0;a<4;a++){ if(off(co[4*s+a])<1) d+=w[4*s+a]; if(off(co[4*s+a])>-1) d-=w[4*dn[4*s+a]+a]; }
      dv[k]=d; }
    for(int k=0;k<81;k++){ double t=0; for(int j=0;j<81;j++) t+=Kinv[k][j]*dv[j]; ph[k]=t; }
    // gradient: (B ph)_l = ph_x - ph_y ; div of it = Laplacian ph
    for(int k=0;k<81;k++){ long s=blk[81L*b+k]; int pw[4]={27,9,3,1};
      for(int a=0;a<4;a++) if(off(co[4*s+a])<1) w[4*s+a]-=ph[k]-ph[k+pw[a]]; }
    for(int a=0;a<4;a++){ double t=0; for(int k=0;k<81;k++){ long s=blk[81L*b+k]; if(off(co[4*s+a])==1) t+=w[4*s+a]; }
      t/=27; for(int k=0;k<81;k++){ long s=blk[81L*b+k]; if(off(co[4*s+a])==1) w[4*s+a]-=t; } }
  }
}
static double dot(const double*a,const double*b){ double t=0;
  #pragma omp parallel for reduction(+:t)
  for(long i=0;i<4*NS;i++) t+=a[i]*b[i]; return t; }
static int lkind(long s,int a){ int n=0; for(int j=0;j<4;j++) if(j!=a&&off(co[4*s+j])!=0) n++; return n+(off(co[4*s+a])==1?4:0); }
static int skind(long s,int a,int c){ int n=0; for(int j=0;j<4;j++) if(j!=a&&j!=c&&off(co[4*s+j])!=0) n++;
  int cr=(off(co[4*s+a])==1)+(off(co[4*s+c])==1); return n+3*cr; }
int main(int ac,char**av){
  M=atoi(av[1]); int kind=atoi(av[2]); const char*out=ac>3?av[3]:0; L=3*M; NS=(long)L*L*L*L;
  co=malloc(sizeof(int)*4*NS); up=malloc(sizeof(long)*4*NS); dn=malloc(sizeof(long)*4*NS);
  for(int a=0;a<L;a++)for(int b=0;b<L;b++)for(int c=0;c<L;c++)for(int d=0;d<L;d++){ int x[4]={a,b,c,d}; long s=site(x);
    for(int j=0;j<4;j++){ co[4*s+j]=x[j]; int y[4]; memcpy(y,x,16); y[j]=(x[j]+1)%L; up[4*s+j]=site(y); y[j]=(x[j]+L-1)%L; dn[4*s+j]=site(y);} }
  NB=M*M*M*M; blk=malloc(sizeof(long)*81*NB);
  for(int b=0;b<NB;b++){ int B[4]={b/(M*M*M),b/(M*M)%M,b/M%M,b%M};
    for(int k=0;k<81;k++){ int o[4]={k/27,k/9%3,k/3%3,k%3}; int x[4]; for(int j=0;j<4;j++) x[j]=3*B[j]+o[j]; blk[81L*b+k]=site(x);} }
  // grounded laplacian inverse
  { static double A[81][162]; int pw[4]={27,9,3,1}; memset(A,0,sizeof A);
    for(int k=0;k<81;k++){ int o[4]={k/27,k/9%3,k/3%3,k%3}; for(int j=0;j<4;j++) if(o[j]<2){ int m=k+pw[j]; A[k][k]++;A[m][m]++;A[k][m]--;A[m][k]--; } }
    for(int j=0;j<81;j++){A[40][j]=A[j][40]=0;} A[40][40]=1; for(int k=0;k<81;k++)A[k][81+k]=1;
    for(int i=0;i<81;i++){ double p=A[i][i]; for(int j=0;j<162;j++)A[i][j]/=p; for(int r=0;r<81;r++) if(r!=i){ double f=A[r][i]; if(f) for(int j=0;j<162;j++)A[r][j]-=f*A[i][j]; } }
    for(int i=0;i<81;i++)for(int j=0;j<81;j++)Kinv[i][j]=(i==40||j==40)?0:A[i][81+j]; }
  double*e=calloc(4*NS,8),*w=calloc(4*NS,8),*r=malloc(32*NS),*p=malloc(32*NS),*q=malloc(32*NS);
  // the observed element in the middle block
  int m=M/2; int x0[4]={3*m+1,3*m+1,3*m+1,3*m+1}; int oa,oc=-1; 
  if(kind<8){ oa=0; int n=kind%4; for(int j=1;j<=n;j++) x0[j]=3*m+2; if(kind>=4) x0[0]=3*m+2; else x0[0]=3*m+1; e[4*site(x0)]=1; }
  else { int k=kind-8; oa=0;oc=1; int n=k%3; for(int j=0;j<n;j++) x0[2+j]=3*m+2; int cr=k/3; x0[0]=cr>=1?3*m+2:3*m+1; x0[1]=cr>=2?3*m+2:3*m+1; long s=site(x0);
    e[4*s+0]+=1; e[4*up[4*s+0]+1]+=1; e[4*up[4*s+1]+0]-=1; e[4*s+1]-=1; }
  memcpy(r,e,32*NS); proj(r); memcpy(p,r,32*NS); double rr=dot(r,r),r0=rr; int it;
  for(it=0;it<400&&rr>1e-22*r0;it++){ curlTcurl(p,q); proj(q); double al=rr/dot(p,q);
    #pragma omp parallel for
    for(long i=0;i<4*NS;i++){w[i]+=al*p[i]; r[i]-=al*q[i];}
    double rn=dot(r,r),be=rn/rr; rr=rn;
    #pragma omp parallel for
    for(long i=0;i<4*NS;i++)p[i]=r[i]+be*p[i]; }
  fprintf(stderr,"kind %d it %d res %g\n",kind,it,sqrt(rr/r0));
  // sums
  long s0=site(x0); double CW[9]={0},G=0,Gown=0,W1[8]={0};
  double wmax=0; for(long s=0;s<NS;s++)for(int a=0;a<4;a++) W1[lkind(s,a)]+=fabs(w[4*s+a]);
  // group sums: coarse squares
  double *g=calloc(6L*NB,8);
  double selfcurl=0;
  for(long s=0;s<NS;s++){ int pi=0; int b=((co[4*s]/3*M+co[4*s+1]/3)*M+co[4*s+2]/3)*M+co[4*s+3]/3;
    for(int a=0;a<4;a++)for(int c=a+1;c<4;c++,pi++){ double cu=w[4*s+a]+w[4*up[4*s+a]+c]-w[4*up[4*s+c]+a]-w[4*s+c]; int k=skind(s,a,c); CW[k]+=fabs(cu);
      if(k>=6) g[6L*b+pi]+=cu; if(s==s0&&a==0&&c==1) selfcurl=cu; } }
  double own=0; { int b=((m*M+m)*M+m)*M+m; own=g[6L*b]; }
  for(long i=0;i<6L*NB;i++)G+=fabs(g[i]); 
  double DEF=G-fabs(own)+fabs(1-own);
  printf("KIND %d self %.6f GROUP %.6f DEFECT %.6f OWN %.6f\n",kind,selfcurl,G,kind>=14?DEF:0,own);
  printf("CW"); for(int k=0;k<9;k++)printf(" %.6f",CW[k]); printf("\nW1"); for(int k=0;k<8;k++)printf(" %.6f",W1[k]); printf("\n");
  // conventions sigma
  for(int sg=0;sg<16;sg++){ int S[4]={sg&1,sg>>1&1,sg>>2&1,sg>>3&1};
    static double T2[9][8],F1[9],F2[9][8]; memset(T2,0,sizeof T2);memset(F1,0,sizeof F1);memset(F2,0,sizeof F2);
    int B0[4]; for(int j=0;j<4;j++){ int v=x0[j]; if((j==oa||j==oc)&&S[j]) v++; B0[j]=(v%L)/3; }
    for(long s=0;s<NS;s++) for(int a=0;a<4;a++)for(int c=a+1;c<4;c++){ long sa=up[4*s+a],sc=up[4*s+c]; double W[5]; int K[5];
      double cu=fabs(w[4*s+a]+w[4*sa+c]-w[4*sc+a]-w[4*s+c]); int k=skind(s,a,c);
      long l1=S[c]?sc:s,l3=S[c]?s:sc,l4=S[a]?sa:s,l2=S[a]?s:sa;
      W[1]=fabs(w[4*l1+a]);K[1]=lkind(l1,a);W[3]=fabs(w[4*l3+a]);K[3]=lkind(l3,a);W[2]=fabs(w[4*l2+c]);K[2]=lkind(l2,c);W[4]=fabs(w[4*l4+c]);K[4]=lkind(l4,c);
      T2[k][K[1]]+=W[1]+2*W[2]; T2[k][K[2]]+=W[2]; T2[k][K[4]]+=2*W[3]+W[4]; T2[k][K[3]]+=W[3];
      int d[4]; for(int j=0;j<4;j++){ int v=co[4*s+j]; if((j==a||j==c)&&S[j]) v=(v+1)%L; d[j]=abs(v/3-B0[j]); if(d[j]>M/2)d[j]=M-d[j]; }
      int sd=d[0]+d[1]+d[2]+d[3];
      if(K[1]>=4){ double f=sd-d[a]; F1[k]+=f*W[2]; F2[k][K[2]]+=f*cu; }
      if(K[4]>=4){ double f=sd-d[c]; F1[k]+=f*W[3]; F2[k][K[3]]+=f*cu; } }
    printf("SG %d\n",sg); for(int k=0;k<9;k++){ printf("%.8g",F1[k]); for(int j=0;j<8;j++)printf(" %.8g",T2[k][j]); for(int j=0;j<8;j++)printf(" %.8g",F2[k][j]); printf("\n"); } }
  if(out){ FILE*f=fopen(out,"wb"); fwrite(w,8,4*NS,f); fclose(f);} 
  return 0; }
