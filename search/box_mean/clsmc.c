/* exploration, floating point: level sums  sum_{s: E(s)=E} K_s^2 <s^2>  under the weight exp(2 b s) on the 2^3 slice, by flux sector */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
typedef struct{double a,b,c,d;}Q; static uint64_t s0,s1;
static inline uint64_t nx(void){uint64_t x=s0,y=s1;s0=y;x^=x<<23;s1=x^y^(x>>17)^(y>>26);return s1+y;}
static inline double ru(void){return (nx()>>11)*(1.0/9007199254740992.0);}
static inline Q mul(Q x,Q y){Q r={x.a*y.a-x.b*y.b-x.c*y.c-x.d*y.d,x.a*y.b+x.b*y.a+x.c*y.d-x.d*y.c,x.a*y.c-x.b*y.d+x.c*y.a+x.d*y.b,x.a*y.d+x.b*y.c-x.c*y.b+x.d*y.a};return r;}
static inline Q cj(Q x){Q r={x.a,-x.b,-x.c,-x.d};return r;}
static Q haar(void){double x,y,z,w,p,q;do{x=2*ru()-1;y=2*ru()-1;p=x*x+y*y;}while(p>=1);do{z=2*ru()-1;w=2*ru()-1;q=z*z+w*w;}while(q>=1||q==0);double f=sqrt((1-p)/q);Q r={x,y,z*f,w*f};return r;}
static Q U[3][8];
static Q staple(int d,int x){Q s={0,0,0,0};int y=x^(1<<d);for(int e=0;e<3;e++)if(e!=d){/* link x->x+d ; plaquettes in (d,e) up and down; length 2: both neighbours in e are the same site but different links */
  int z=x^(1<<e),w=y^(1<<e);
  /* up: U_d(x) U_e(y) U_d(z)^-1 U_e(x)^-1 ; down: U_d(x) U_e(w)^-1 U_d(z)^-1 U_e(z) */
  Q a=mul(mul(U[e][y],cj(U[d][z])),cj(U[e][x])),b=mul(mul(cj(U[e][w]),cj(U[d][z])),U[e][z]);
  s.a+=a.a+b.a;s.b+=a.b+b.b;s.c+=a.c+b.c;s.d+=a.d+b.d;}return s;}
static void heat(int d,int x,double B){Q s=staple(d,x);double k=sqrt(s.a*s.a+s.b*s.b+s.c*s.c+s.d*s.d);if(k<1e-12){U[d][x]=haar();return;}
  double al=B*k,c;/* Kennedy-Pendleton is poor at small al: plain rejection on c in [-1,1] with exp */
  double em=exp(-2*al);do{double u=ru();c=1+log(em+u*(1-em))/al;}while(ru()*ru()>1-c*c&&0);
  while(1){double u=ru();c=1+log(em+u*(1-em))/al;if(ru()<sqrt(fmax(0,1-c*c)))break;}
  double z=2*ru()-1,ph=2*M_PI*ru(),r=sqrt(fmax(0,1-c*c)),q=sqrt(1-z*z);Q g={c,r*q*cos(ph),r*q*sin(ph),r*z};Q v={s.a/k,s.b/k,s.c/k,s.d/k};U[d][x]=mul(g,cj(v));}

int main(int ac,char**av){double b=atof(av[1]);long n=atol(av[2]);int tw=ac>4?atoi(av[4]):0;s0=atol(av[3])*0x9E3779B97F4A7C15ULL+1;s1=0xD1B54A32D192ED03ULL;for(int i=0;i<50;i++)nx();
 FILE*f=fopen("cls.txt","r");int N;fscanf(f,"%d",&N);static int q[200][24],cnt[200],dim[200];static double sup[200],bd[200];for(int i=0;i<N;i++){for(int l=0;l<24;l++)fscanf(f,"%d",&q[i][l]);fscanf(f,"%d %d %lf %lf",&cnt[i],&dim[i],&sup[i],&bd[i]);}
 for(int d=0;d<3;d++)for(int x=0;x<8;x++)U[d][x]=haar();for(int i=0;i<200;i++)for(int d=0;d<3;d++)for(int x=0;x<8;x++)heat(d,x,2*b);
 static double S[20][200];int NB=20,RP=16;
 for(long i=0;i<n;i++){for(int d=0;d<3;d++)for(int x=0;x<8;x++)heat(d,x,2*b);for(int rep=0;rep<RP;rep++){Q g[8];for(int x=0;x<8;x++)g[x]=haar();double c[24][5];
  for(int d=0;d<3;d++)for(int x=0;x<8;x++){Q h=mul(mul(U[d][x],g[x^(1<<d)]),mul(cj(U[d][x]),cj(g[x])));double t=2*h.a;double*p=c[8*d+x];p[0]=1;p[1]=t;for(int k=2;k<5;k++)p[k]=t*p[k-1]-p[k-2];for(int k=0;k<5;k++)p[k]*=k+1;}
  for(int k=0;k<N;k++){double p=1;for(int l=0;l<24;l++)if(q[k][l])p*=c[l][q[k][l]];S[i*NB/n][k]+=p;}}}
 int bad=0;double worst=0;for(int k=0;k<N;k++){double a=0,s=0;for(int B=0;B<NB;B++){double v=S[B][k]/(n/NB)/RP;a+=v;s+=v*v;}a/=NB;s=sqrt(fmax(0,s/NB-a*a)/(NB-1));if(a-3*s>bd[k])bad++;if(a/bd[k]>worst&&s<0.2*a)worst=a/bd[k];printf("states %d mean %.3f(%.3f) bound %.3f sup %.3f\n",dim[k],a,s,bd[k],sup[k]);}printf("violations %d of %d, largest mean/bound %.3f\n",bad,N,worst);return 0;}
