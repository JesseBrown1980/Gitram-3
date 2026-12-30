/* own check: normalised log Z(T;4,4,4) by integration of N_p(<s>-u) over the coupling, SU(2) heat bath, estimator with one link averaged exactly */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
typedef double Q[4];
static uint64_t S[4];static inline uint64_t rl(uint64_t x,int k){return x<<k|x>>(64-k);}static inline uint64_t nx(void){uint64_t r=rl(S[1]*5,7)*9,t=S[1]<<17;S[2]^=S[0];S[3]^=S[1];S[1]^=S[2];S[0]^=S[3];S[2]^=t;S[3]=rl(S[3],45);return r;}
static inline double U01(void){return ((nx()>>11)+0.5)*0x1p-53;}
static inline void mul(const double*a,const double*b,double*c){c[0]=a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3];c[1]=a[0]*b[1]+a[1]*b[0]+a[2]*b[3]-a[3]*b[2];c[2]=a[0]*b[2]-a[1]*b[3]+a[2]*b[0]+a[3]*b[1];c[3]=a[0]*b[3]+a[1]*b[2]-a[2]*b[1]+a[3]*b[0];}
static inline void cj(const double*a,double*c){c[0]=a[0];c[1]=-a[1];c[2]=-a[2];c[3]=-a[3];}
static int L[4],V;static Q*G;static int*up,*dn;
static double bes(int n,double x){double t=1,s=0;for(int i=1;i<=n;i++)t*=x/(2*i);for(int k=1;k<60;k++){s+=t;t*=x*x/4/(k*(double)(k+n));}return s;}
int main(int c,char**v){int T=atoi(v[1]);double b=atof(v[2]);long ns=atol(v[3]);uint64_t z=atol(v[4])*1234567+T;for(int i=0;i<4;i++){z+=0x9E3779B97F4A7C15ULL;uint64_t q=z;q=(q^(q>>30))*0xBF58476D1CE4E5B9ULL;q=(q^(q>>27))*0x94D049BB133111EBULL;S[i]=q^(q>>31);}
 L[0]=T;L[1]=L[2]=L[3]=4;V=T*64;G=malloc(sizeof(Q)*V*4);up=malloc(16*V);dn=malloc(16*V);
 for(int x=0;x<V;x++){int k[4],r=x;for(int d=0;d<4;d++){k[d]=r%L[d];r/=L[d];}int s=1;for(int d=0;d<4;d++){up[4*x+d]=x+s*((k[d]+1)%L[d]-k[d]);dn[4*x+d]=x+s*((k[d]+L[d]-1)%L[d]-k[d]);s*=L[d];}}
 for(int i=0;i<4*V;i++){G[i][0]=1;G[i][1]=G[i][2]=G[i][3]=0;}
 double u=bes(2,b)/bes(1,b);long nb=0;double sum=0,sq=0,bl=0;int B=(int)(ns/64);if(B<1)B=1;double tab[1026];for(int i=0;i<1026;i++){double k=6.0*i/1024;tab[i]=i?bes(2,b*k)/bes(1,b*k)*k:0;}
 for(long it=-200;it<ns;it++){double m=0;for(int x=0;x<V;x++)for(int d=0;d<4;d++){Q st={0,0,0,0};for(int e=0;e<4;e++)if(e!=d){Q a,p,q;
   /* up: U_e(x+d) U_d(x+e)^+ U_e(x)^+ */ cj(G[4*up[4*x+e]+d],a);mul(G[4*up[4*x+d]+e],a,p);cj(G[4*x+e],a);mul(p,a,q);for(int i=0;i<4;i++)st[i]+=q[i];
   /* down: U_e(x+d-e)^+ U_d(x-e)^+ U_e(x-e) */ int y=dn[4*x+e];cj(G[4*up[4*y+d]+e],a);Q f;cj(G[4*y+d],f);mul(a,f,p);mul(p,G[4*y+e],q);for(int i=0;i<4;i++)st[i]+=q[i];}
   double k=sqrt(st[0]*st[0]+st[1]*st[1]+st[2]*st[2]+st[3]*st[3]);double w=k*1024/6;int j=(int)w;m+=tab[j]+(w-j)*(tab[j+1]-tab[j]);
   double bk=b*k,t;if(bk<2){do{double r;double n1;Q g;do{for(int i=0;i<4;i++)g[i]=2*U01()-1;n1=g[0]*g[0]+g[1]*g[1]+g[2]*g[2]+g[3]*g[3];}while(n1>1||n1<1e-9);t=g[0]/sqrt(n1);r=U01();if(r<exp(bk*(t-1)))break;}while(1);}
   else{double dl;do{double r1=-log(U01()),r2=-log(U01()),c3=cos(2*M_PI*U01()),r4=U01();dl=(r1*c3*c3+r2)/bk;if(dl<=2&&r4*r4<=1-dl/2)break;}while(1);t=1-dl;}
   double h=sqrt(fmax(0,1-t*t)),a1=2*U01()-1,ph=2*M_PI*U01(),s1=sqrt(1-a1*a1);Q r={t,h*s1*cos(ph),h*s1*sin(ph),h*a1},V1={st[0]/k,-st[1]/k,-st[2]/k,-st[3]/k};mul(r,V1,G[4*x+d]);}
   if(it>=0){m/=4;/* every plaquette is seen from its 4 links */ bl+=m;if((it+1)%B==0){bl/=B;sum+=bl;sq+=bl*bl;nb++;bl=0;}}}
 double av=sum/nb,er=sqrt((sq/nb-av*av)/(nb-1));int np=6*V;printf("%d %.6f %.8f %.8f\n",T,b,av-np*u,er);return 0;}
