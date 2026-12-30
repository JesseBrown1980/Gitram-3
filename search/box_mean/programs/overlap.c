/* Overlap sums of the slice 2^3 (two layers 2x2, two bonds of vertical links) from the integer tables of layer.  Integers only, scale 2^-54, 128 bit products.
   W_0t = sqrt(d_p) sum_{I,I'} eps(I') K_I K_I' x_II'[a] x_II'[b],  x_II'[a] = sum_d F(I,I'->d) V[d][a];  W_st: a, b replaced by s0 a, s1 b.
   usage: overlap sixj.bin weights.bin params.txt out.txt weights_at_the_doubled_coupling.bin  table files: c px py pd p2, then the same at the doubled coupling */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
typedef int64_t i64; typedef __int128 I; typedef uint32_t u32; typedef uint64_t u64; typedef unsigned char u8;
#define SH 54
#define ONE ((i64)1<<SH)
static i64*SJ,W[6][16],SQ[17][17];static void die(const char*s){fprintf(stderr,"overlap: %s\n",s);exit(1);}
static inline i64 mu(i64 a,i64 b){return(i64)(((I)a*b)>>SH);} static inline i64 mup(i64 a,i64 b){return(i64)(((I)a*b+ONE-1)>>SH);} /* rounded up, a, b >= 0 */
static inline int tri(int a,int b,int c){return !((a+b+c)&1)&&c<=a+b&&c>=abs(a-b);}
static i64 isq(I x){i64 r=0;for(int b=62;b>=0;b--){i64 t=r|((i64)1<<b);if((I)t*t<=x)r=t;}return r;}
typedef struct{u8 l[8],j[8];}St;
typedef struct{int N,A,ORD,EM,NI,P[4];i64 ST[8];St*S;i64*V;int*E;i64*K,*K1;u8*fl;int*h;u32 hm;i64 eV[3];int e,mult,dp,ep;i64 kp;i64*nn;}Tab;
static u64 mix(u64 k){k*=0x9E3779B97F4A7C15ULL;return k^(k>>29);} static u64 hs(const St*s){u64 a,b;memcpy(&a,s->l,8);memcpy(&b,s->j,8);return mix(a*0x100000001B3ULL^mix(b));}
static int find(const Tab*t,const St*s){u32 h=(u32)hs(s)&t->hm;while(t->h[h]>=0){if(!memcmp(&t->S[t->h[h]],s,sizeof(St)))return t->h[h];h=(h+1)&t->hm;}return -1;}
static const int par4[4]={0,1,1,0};
static i64 big(I v){if(v>=((I)1<<62)||v<=-((I)1<<62))die("number too large");return(i64)v;}
/* error of the table entries, units 2^-54 (see the note, section on rounding) */
static void errors(Tab*t,i64 W_[6][16]){I om[3];I s=0;for(int o=0;o<3;o++){om[o]=0;for(int n=0;n<16;n++)om[o]+=W_[o][n];om[o]=(om[o]>>SH)+1;}for(int n=0;n<16;n++)s+=(I)(n+1)*W_[0][n];I wm=(s>>SH)+1;I eM[3];for(int o=0;o<3;o++)eM[o]=802*om[o]+120;
  I rr=11210,ex[3]={2*wm*eM[0]+1,2*wm*(eM[0]+eM[1])+2,wm*(2*eM[2]+2*eM[0]+4*eM[1])+4},n=t->ST[0],de[3],ka[3];I mx=eM[0]>eM[1]?eM[0]:eM[1];if(eM[2]>mx)mx=eM[2];
  for(int o=0;o<3;o++){de[o]=((I)t->ST[2+o]*rr>>20)+1+((I)t->ST[1]*ex[o]>>20)+1+n;ka[o]=((I)1<<o)*2*wm*mx+((I)1<<o)*wm*wm*rr+4;}
  I A[3];for(int o=0;o<3;o++)A[o]=t->ST[5+o];I fl=8*n*wm+2*t->NI+4;
  t->eV[0]=big(wm*wm*de[0]+(A[0]*ka[0]>>20)+1+fl);t->eV[1]=big(wm*wm*(de[1]+2*de[0])+((A[1]*ka[0]+A[0]*ka[1])>>20)+1+2*fl);t->eV[2]=big(wm*wm*(de[2]+4*de[1]+4*de[0])+((A[2]*ka[0]+2*A[1]*ka[1]+A[0]*ka[2])>>20)+1+4*fl);}
static void load(Tab*t,const char*fn,int only_diag){FILE*f=fopen(fn,"rb");i64 hd[16];if(!f||fread(hd,8,16,f)!=16)die("table");t->N=hd[0];t->ORD=hd[1]&255;t->A=(int)(hd[1]>>8);t->EM=hd[2];t->NI=hd[3];for(int i=0;i<4;i++)t->P[i]=hd[4+i];memcpy(t->ST,hd+8,64);
  int N=t->N,A=t->A;t->S=malloc(sizeof(St)*N);if(fread(t->S,sizeof(St),N,f)!=(size_t)N)die("table");
  if(only_diag){t->V=malloc(8*(size_t)A);i64*r=malloc(48*(size_t)A);for(int i=0;i<A;i++){if(fread(r,48,A,f)!=(size_t)A)die("table");t->V[i]=(r[6*i]<0?-r[6*i]:r[6*i])+(r[6*i+3]<0?-r[6*i+3]:r[6*i+3]);}free(r);}
  else{t->V=malloc(48*(size_t)N*A);if(!t->V||fread(t->V,48,(size_t)N*A,f)!=(size_t)N*A)die("table");}fclose(f);
  t->E=malloc(4*N);t->K=malloc(8*N);t->K1=malloc(8*N);t->fl=malloc(N);t->hm=1;while((int)t->hm<4*N)t->hm*=2;t->hm--;t->h=malloc(4*(t->hm+1));memset(t->h,-1,4*(t->hm+1));
  for(int i=0;i<N;i++){const u8*l=t->S[i].l;int e=0;i64 k=ONE,k1=0;for(int j=0;j<8;j++){e+=l[j];k1=mu(k1,W[3][l[j]])+mu(k,W[4][l[j]]);k=mu(k,W[3][l[j]]);}t->E[i]=e;t->K[i]=k;t->K1[i]=k1;t->fl[i]=((l[0]+l[2])&1)|((l[4]+l[5])&1)<<1;
    u32 h=(u32)hs(&t->S[i])&t->hm;while(t->h[h]>=0)h=(h+1)&t->hm;t->h[h]=i;}}
/* unitary recoupling coefficient sqrt((c+1)(f+1)(g+1)(h+1)) 9j{a b c; d e f; g h k}, cached; error below 2800 units */
typedef struct{u64 k;i64 v;}Ce;static Ce*CH;static u32 CM;static long CN;
static inline i64 sj(int a,int b,int c,int d,int e,int f){return SJ[((((((a<<4|b)<<4)|c)<<4|d)<<4)|e)<<4|f];}
static i64 u9(int a,int b,int c,int d,int e,int f,int g,int h,int k){
  u64 key=(u64)1<<36|(u64)a<<32|(u64)b<<28|c<<24|d<<20|e<<16|f<<12|g<<8|h<<4|k;u32 x=(u32)mix(key)&CM;while(CH[x].k){if(CH[x].k==key)return CH[x].v;x=(x+1)&CM;}
  I s=0;if(tri(a,b,c)&&tri(d,e,f)&&tri(g,h,k)&&tri(a,d,g)&&tri(b,e,h)&&tri(c,f,k)){int lo=abs(a-k),hi=a+k;if(abs(f-b)>lo)lo=abs(f-b);if(f+b<hi)hi=f+b;if(abs(h-d)>lo)lo=abs(h-d);if(h+d<hi)hi=h+d;if(hi>15)die("label above 15");
    for(int y=lo;y<=hi;y+=2){I t=((I)sj(a,b,c,f,k,y)*sj(d,e,f,b,y,h))>>60;t=(t*sj(g,h,k,y,a,d))>>60;s+=(y&1?-1:1)*(y+1)*t;}s=(s*SQ[c][g])>>SH;s=(s*SQ[f][h])>>60;}
  if(2*++CN>(long)CM)die("cache");CH[x].k=key;CH[x].v=(i64)s;return(i64)s;}
typedef struct{int d;i64 v;}Fu;
/* product of state a of table A (outer spins p) with the closed state b of table C: components d in A.  Returns the number, list in out */
static int fuse(const Tab*A,int a,const Tab*C,int b,Fu*out,int cap){const St*s=&A->S[a],*t=&C->S[b];int n=0;St d;int lo[8],hi[8];for(int l=0;l<8;l++){lo[l]=abs(s->l[l]-t->l[l]);hi[l]=s->l[l]+t->l[l];if(hi[l]>15)die("label above 15");d.l[l]=lo[l];}
  while(1){ i64 L=ONE;for(int l=0;l<8;l++){int x=s->l[l],y=t->l[l],z=d.l[l];if(x&&y)L=mu(L,isq((((I)((x+1)*(y+1)))<<(2*SH))/(z+1)));}
    struct{u8 j,q;i64 v;}o[4][64];int no[4],ok=1;
    for(int v=0;v<4&&ok;v++){u8 k[3][4];const u8*ls[3]={s->l,t->l,d.l};for(int i=0;i<3;i++){k[i][0]=ls[i][v];k[i][1]=ls[i][4+v];k[i][2]=ls[i][v^1];k[i][3]=ls[i][4+(v^2)];}
      int A1=par4[v]?1:0,A2=par4[v]?2:1,B1=par4[v]?0:2,B2=3;int ja=s->j[2*v],qa=s->j[2*v+1],jb=t->j[2*v],qb=t->j[2*v+1],p=A->P[v];no[v]=0;
      for(int j=abs(ja-jb);j<=ja+jb;j+=2){if(!tri(k[2][A1],k[2][A2],j))continue;i64 u=u9(k[0][A1],k[0][A2],ja,k[1][A1],k[1][A2],jb,k[2][A1],k[2][A2],j);
        for(int q=abs(qa-qb);q<=qa+qb;q+=2){if(!tri(k[2][B1],k[2][B2],q)||!tri(j,q,p))continue;i64 w=u9(k[0][B1],k[0][B2],qa,k[1][B1],k[1][B2],qb,k[2][B1],k[2][B2],q);i64 z=u9(ja,qa,p,jb,qb,0,j,q,p);o[v][no[v]].j=j;o[v][no[v]].q=q;o[v][no[v]++].v=mu(mu(u,w),z);}}
      if(!no[v])ok=0;}
    if(ok)for(int i=0;i<no[0];i++)for(int j=0;j<no[1];j++){i64 r=mu(mu(o[0][i].v,o[1][j].v),L);for(int k=0;k<no[2];k++)for(int m=0;m<no[3];m++){i64 z=mu(r,mu(o[2][k].v,o[3][m].v));d.j[0]=o[0][i].j;d.j[1]=o[0][i].q;d.j[2]=o[1][j].j;d.j[3]=o[1][j].q;d.j[4]=o[2][k].j;d.j[5]=o[2][k].q;d.j[6]=o[3][m].j;d.j[7]=o[3][m].q;int f=find(A,&d);if(f<0)die("component not in the table");if(n==cap)die("list");out[n].d=f;out[n++].v=z;}}
    int l=0;while(l<8){d.l[l]+=2;if(d.l[l]<=hi[l])break;d.l[l]=lo[l];l++;}if(l==8)break;}
  return n;}
#define FERR ((i64)32*12*3000)   /* error of a fusion coefficient: 12 unitary factors, link factors with product at most 32 */
typedef struct{int a,b;}Pr;
static Tab T[5],D[5];static const char*NAME[5]={"c","px","py","pd","p2"};
typedef struct{Pr*p;int n,off[5];i64*KK,*K1;int cut[16];}Pl; /* pairs (I, I') sorted by the flux of I', inside by energy */
static Pl pairs(const Tab*t,const Tab*c,int e){Pl q;memset(&q,0,sizeof q);for(int pass=0;pass<2;pass++){q.n=0;for(int f=0;f<4;f++){q.off[f]=q.n;for(int tot=0;tot<=e;tot++)for(int b=0;b<c->N;b++)if(c->fl[b]==f&&c->E[b]<=tot)for(int a=0;a<t->N;a++)if(t->E[a]+c->E[b]==tot){if(pass){q.p[q.n].a=a;q.p[q.n].b=b;}q.n++;}}q.off[4]=q.n;if(!pass)q.p=malloc(sizeof(Pr)*q.n);}
  q.KK=malloc(8*q.n);q.K1=malloc(8*q.n);for(int i=0;i<q.n;i++){int a=q.p[i].a,b=q.p[i].b;q.KK[i]=mu(t->K[a],c->K[b]);q.K1[i]=mu(t->K1[a],c->K[b])+mu(t->K[a],c->K1[b]);}return q;}
typedef struct{i64*x[2][2];int na;int*al;}Xa; /* x[twist][order][pair*na + column] for a list of columns */
static i64 RF,NF; /* largest row sum and length of the fusion rows */
static i64 xerr(const Tab*t,int o){return big((((I)RF*2*t->eV[o])>>SH)+1+(I)NF*FERR*((I)30<<(2*o))+2);} /* |V_o| <= 30*4^o */
static FILE*OUT;static void pi(const char*s,I x){char b[50];int n=0;int neg=x<0;if(neg)x=-x;do{b[n++]='0'+(int)(x%10);x/=10;}while(x);fprintf(OUT,"%s%s",s,neg?"-":"");while(n)fputc(b[--n],OUT);}
static i64 PAR[32];enum{F4,U,T8,SC6,NPAR};static i64*RHO;static int NRHO; /* parameters, scale 2^54 (SC6: 2^20); RHO: sup of the closed states up to energy 6, scale 2^20 */
static i64 pw(i64 u,int n){i64 r=ONE;while(n--)r=mup(r,u)+1;return r;}
/* tau[a] (scale 2^54): sum over the pairs left out of K_I K_I' x^2 <= tau */
static void taus(int q,const Pl*pl,i64*tau,i64*tau0){Tab*t=&T[q],*c=&T[0];int e=t->e;i64 u=PAR[U],ue=pw(u,e+2);I so=0;
  if(q)for(int a=0;a<t->N;a++)if(t->E[a]<=6){I r=1;for(int l=0;l<8;l++)r*=t->S[a].l[l]+1;int bl=(t->P[0]+1)*(t->P[3]+1),wh=(t->P[1]+1)*(t->P[2]+1);so+=r*(bl<wh?bl:wh);}
  so=q?so<<20:(I)PAR[SC6];so+=PAR[SC6];int emin=q==1||q==2?7:8;i64 lg=mup(pw(u,emin),PAR[T8])+1;
  for(int a=0;a<t->A;a++){I n=t->nn[a];tau0[a]=big((((((I)ue*so)>>20)+1+lg)*n>>SH)+2);tau[a]=tau0[a];}
  if(!q){ /* vacuum: N(0,I') = f^4 V_2b[I'][I'] exactly, minus the explicit part */
    I s=0,s9=0;for(int b=0;b<c->N;b++)if(c->E[b]<=6){I ex=0;for(int tw=0;tw<2;tw++){I y=0;for(int a=0;a<c->N;a++)if(c->E[a]+c->E[b]<=e){const i64*v=c->V+6*((size_t)a*c->A+b);i64 z=tw?v[0]-v[3]:v[0]+v[3];z=z<0?-z:z;z-=2*c->eV[0];if(z>0)y+=mu(z,z);}if(!tw||y<ex)ex=y;}s9+=c->nn[b];s+=(I)c->nn[b]-ex>0?(I)c->nn[b]-ex:0;}
    tau[0]=big(((2*(I)ue*s)>>SH)+1+(((I)lg*c->nn[0])>>SH)+1);tau0[0]=big(((2*(I)ue*s9)>>SH)+1+(((I)lg*c->nn[0])>>SH)+1);}}
int main(int ac,char**av){if(ac!=16)die("arguments");OUT=fopen(av[4],"w");FILE*f=fopen(av[1],"rb");i64 n;if(!f||fread(&n,8,1,f)!=1)die("sixj");i64*k=malloc(8*n),*v=malloc(8*n);if(fread(k,8,n,f)!=(size_t)n||fread(v,8,n,f)!=(size_t)n)die("sixj");fclose(f);SJ=calloc(1<<24,8);for(i64 i=0;i<n;i++)SJ[k[i]]=v[i];free(k);free(v);
  f=fopen(av[2],"rb");if(!f||fread(W,8,96,f)!=96)die("weights");fclose(f);for(int a=0;a<17;a++)for(int b=0;b<17;b++)SQ[a][b]=isq(((I)((a+1)*(b+1)))<<(2*SH));
  static i64 WD[6][16];f=fopen(av[5],"rb");if(!f||fread(WD,8,96,f)!=96)die("weights");fclose(f);
  f=fopen(av[3],"r");for(int i=0;i<NPAR;i++){long long x;if(fscanf(f,"%lld",&x)!=1)die("params");PAR[i]=x;}if(fscanf(f,"%d",&NRHO)!=1)die("params");RHO=malloc(8*NRHO);for(int i=0;i<NRHO;i++){long long x;if(fscanf(f,"%lld",&x)!=1)die("params");RHO[i]=x;}fclose(f);
  CM=(1u<<24)-1;CH=calloc(CM+1,sizeof(Ce)); static const int mult[5]={1,4,4,4,8},dp[5]={1,4,4,4,3},ep[5]={0,2,2,2,2};
  for(int q=0;q<5;q++){load(&T[q],av[6+q],0);errors(&T[q],W);T[q].e=T[q].EM;T[q].mult=mult[q];T[q].dp=dp[q];T[q].ep=ep[q];T[q].kp=q==0?ONE:q==4?W[3][2]:mu(W[3][1],W[3][1]);
    load(&D[q],av[11+q],1);errors(&D[q],WD);if(D[q].A<T[q].A||memcmp(D[q].S,T[q].S,sizeof(St)*T[q].A))die("tables differ");T[q].nn=malloc(8*T[q].A);
    for(int a=0;a<T[q].A;a++)T[q].nn[a]=big((((I)D[q].V[a]+2*D[q].eV[0])*PAR[F4]>>SH)+1);} /* F4 contains the factors for the cut weights */
    for(int q=0;q<5;q++){Tab*t=&T[q];fprintf(OUT,"TABLE %s states %d error %lld %lld %lld\n",NAME[q],t->N,(long long)t->eV[0],(long long)t->eV[1],(long long)t->eV[2]);}
  /* ---- gates: the closed table is symmetric within the stated error (its two halves are different sums), and its first element is the exact sum of a_n^4 ---- */
  {Tab*c=&T[0];if(c->A!=c->N)die("closed table not square");for(int a=0;a<c->N;a++)for(int b=0;b<a;b++)for(int h=0;h<6;h++){i64 z=c->V[6*((size_t)a*c->A+b)+h]-c->V[6*((size_t)b*c->A+a)+h];if((z<0?-z:z)>2*c->eV[h%3])die("REJECTED: table not symmetric");}
   for(int tw=0;tw<2;tw++){I s=0;for(int n=0;n<16;n++){i64 k=mu(mu(W[3][n],W[3][n]),mu(W[3][n],W[3][n]));s+=tw&&(n&1)?-k:k;}i64 z=(i64)s-(tw?c->V[0]-c->V[3]:c->V[0]+c->V[3]);if((z<0?-z:z)>2*c->eV[0]+100)die("REJECTED: vacuum element");}}
  /* ---- Z_3 for the 8 twists (tw = plane xy, z = bits xz, yz): value, first and second insertion of S ---- */
  {Tab*c=&T[0];int N=c->N;i64*K2=malloc(8*N);for(int i=0;i<N;i++){i64 k0=ONE,k1=0,k2=0;for(int j=0;j<8;j++){int m=c->S[i].l[j];k2=mu(k2,W[3][m])+2*mu(k1,W[4][m])+mu(k0,W[5][m]);k1=mu(k1,W[3][m])+mu(k0,W[4][m]);k0=mu(k0,W[3][m]);}K2[i]=k2;}
   {i64 m[3]={0,0,0};for(size_t i=0;i<(size_t)N*c->A;i++)for(int o=0;o<3;o++)for(int g=-1;g<2;g+=2){i64 x=c->V[6*i+o]+g*c->V[6*i+o+3];if(x<0)x=-x;if(x>m[o])m[o]=x;}fprintf(OUT,"VMAX %lld %lld %lld\n",(long long)(m[0]>>44)+1,(long long)(m[1]>>44)+1,(long long)(m[2]>>44)+1);}
   for(int tw=0;tw<2;tw++)for(int z=0;z<4;z++){I s0=0,s1=0,s2=0,ab=0;for(int a=0;a<N;a++)for(int b=0;b<c->A;b++){int sg=((z&c->fl[b])&1)^(((z&c->fl[b])>>1)&1);const i64*v=c->V+6*((size_t)a*c->A+b);i64 v0=tw?v[0]-v[3]:v[0]+v[3],v1=tw?v[1]-v[4]:v[1]+v[4],v2=tw?v[2]-v[5]:v[2]+v[5];
       i64 q0=mu(v0,v0),q1=2*mu(v0,v1),q2=2*(mu(v0,v2)+mu(v1,v1));i64 k0=mu(c->K[a],c->K[b]),k1=mu(c->K1[a],c->K[b])+mu(c->K[a],c->K1[b]),k2=mu(K2[a],c->K[b])+2*mu(c->K1[a],c->K1[b])+mu(c->K[a],K2[b]);
       I t0=(I)k0*q0>>SH,t1=((I)k0*q1+(I)k1*q0)>>SH,t2=((I)k0*q2+2*(I)k1*q1+(I)k2*q0)>>SH;ab+=k2+k1+k0+16384;if(sg){s0-=t0;s1-=t1;s2-=t2;}else{s0+=t0;s1+=t1;s2+=t2;}}
     fprintf(OUT,"Z %d %d",tw,z);pi(" ",s0);pi(" ",s1);pi(" ",s2);pi(" ",ab);fprintf(OUT,"\n");}free(K2);}
  /* ---- fusion rows and x ---- */
  int emaxcol=10; if(T[0].E[T[0].A-1]<10)die("columns");
  for(int q=0;q<5;q++){Tab*t=&T[q],*c=&T[0];Pl pl=pairs(t,c,t->e);int N=t->A;Xa X;X.na=N;for(int i=0;i<4;i++){X.x[i>>1][i&1]=malloc(8*(size_t)pl.n*N);if(!X.x[i>>1][i&1])die("memory");}
    RF=NF=0;Fu*fu=malloc(sizeof(Fu)*200000);I*acc=malloc(16*(size_t)N*4);
    for(int p=0;p<pl.n;p++){int m=fuse(t,pl.p[p].a,c,pl.p[p].b,fu,200000);I rs=0;memset(acc,0,16*(size_t)N*4);for(int i=0;i<m;i++){i64 w=fu[i].v;rs+=w<0?-w:w;const i64*v=t->V+6*((size_t)fu[i].d*N);for(int a=0;a<N;a++){const i64*y=v+6*a;acc[4*a]+=(I)w*(y[0]+y[3]);acc[4*a+1]+=(I)w*(y[1]+y[4]);acc[4*a+2]+=(I)w*(y[0]-y[3]);acc[4*a+3]+=(I)w*(y[1]-y[4]);}}
      if((i64)rs>RF)RF=(i64)rs;if(m>NF)NF=m;for(int a=0;a<N;a++)for(int i=0;i<4;i++)X.x[i>>1][i&1][(size_t)a*pl.n+p]=(i64)(acc[4*a+i]>>SH);} /* stored column by column */
    free(acc);i64 ex0=xerr(t,0),ex1=xerr(t,1);i64*tau=malloc(8*N),*tau0=malloc(8*N);taus(q,&pl,tau,tau0);
    I kk=0,kk1=0;i64 xm=0,xm1=0;for(int p=0;p<pl.n;p++){kk+=pl.KK[p]+8;kk1+=pl.K1[p]+300;} /* floors of products: K K' is low by at most 7, K1 by at most 274 units (the note, section 4) */
    fprintf(OUT,"PATTERN %s pairs %d fusion rowsum %lld length %lld xerr %lld %lld",NAME[q],pl.n,(long long)(RF>>20),(long long)NF,(long long)ex0,(long long)ex1);
    /* ---- vacuum column: classes (ex, ey) of t = (a, b), neutral in the layer directions ---- */
    static I col[2][4][6][6][3];static I er[6][6][3];static long cnt[6][6];memset(col,0,sizeof col);memset(er,0,sizeof er);memset(cnt,0,sizeof cnt);i64 wm0=0,wm1=0,wmb=0;
    i64*wa=malloc(8*pl.n),*wa1=malloc(8*pl.n);
    int*ex=malloc(4*N),*ey=malloc(4*N);for(int a=0;a<N;a++){ex[a]=t->S[a].l[0]+t->S[a].l[1]+t->S[a].l[2]+t->S[a].l[3];ey[a]=t->E[a]-ex[a];}
    for(int a=0;a<N;a++){if(t->E[a]+t->ep>emaxcol)continue;int used=0;for(int tw=0;tw<2;tw++){const i64*xa=X.x[tw][0]+(size_t)a*pl.n,*xa1=X.x[tw][1]+(size_t)a*pl.n;for(int p=0;p<pl.n;p++){i64 z=xa[p]<0?-xa[p]:xa[p];if(z>xm)xm=z;z=xa1[p]<0?-xa1[p]:xa1[p];if(z>xm1)xm1=z;wa[p]=mu(pl.KK[p],xa[p]);wa1[p]=mu(pl.K1[p],xa[p])+mu(pl.KK[p],xa1[p]);}
       for(int b=0;b<=a;b++){int et=t->E[a]+t->E[b]+t->ep;if(et>emaxcol||et<2||t->fl[a]!=t->fl[b])continue;used=1;int m=a==b?1:2;const i64*xb=X.x[tw][0]+(size_t)b*pl.n,*xb1=X.x[tw][1]+(size_t)b*pl.n;i64 w0[4],w1[4];
         for(int g=0;g<4;g++){I s0=0,s1=0;for(int p=pl.off[g];p<pl.off[g+1];p++){s0+=(I)wa[p]*xb[p];s1+=(I)wa1[p]*xb[p]+(I)wa[p]*xb1[p];}w0[g]=(i64)(s0>>SH);w1[g]=(i64)(s1>>SH);}
         i64 kt=mu(mu(t->K[a],t->K[b]),t->kp);int cx=(ex[a]+ex[b])/2,cy=(ey[a]+ey[b])/2;if((ex[a]+ex[b])&1||(ey[a]+ey[b])&1)die("class");
         for(int z=0;z<4;z++){I y0=0,y1=0;for(int g=0;g<4;g++){int sg=((z&g)&1)^(((z&g)>>1)&1);y0+=sg?-w0[g]:w0[g];y1+=sg?-w1[g]:w1[g];}
           {i64 q0=(i64)(y0<0?-y0:y0),q1=(i64)(y1<0?-y1:y1);if(q0>wm0)wm0=q0;if(q1>wm1)wm1=q1;}
           col[tw][z][cx][cy][0]+=(I)m*mu(kt,mu((i64)y0,(i64)y0));col[tw][z][cx][cy][1]+=(I)m*mu(kt,mu((i64)y0,(i64)y1));col[tw][z][cx][cy][2]+=(I)m*mu(kt,mu((i64)y1,(i64)y1));}
         if(!tw){cnt[cx][cy]+=m;er[cx][cy][0]+=(I)m*(mup(kt+8,mup(tau[a],tau[b])+1)+1);er[cx][cy][1]+=(I)m*(mup(kt+8,mup(tau0[a],tau0[b])+1)+1);er[cx][cy][2]+=(I)m*(kt+8);}}}
       (void)used;}
    /* rounding of one overlap (before the factor sqrt(d_p)): sum of KK' (|xa| + |xb| + e) e, plus floors */
    I B0=(xm>>SH)+1,B1=(xm1>>SH)+1;I xw=((kk*(2*(I)xm+ex0)>>SH)*ex0>>SH)+9*(I)pl.n*B0*B0+8;I xw1=((kk1*(2*(I)xm+ex0)>>SH)*ex0>>SH)+2*(((kk*((I)xm1+ex1)>>SH)*ex0+(kk*(I)xm>>SH)*ex1)>>SH)+(I)pl.n*(302*B0*B0+17*B0*B1)+16;
    fprintf(OUT," xmax %lld %lld largest %lld %lld wround",(long long)(xm>>44),(long long)(xm1>>44),(long long)(wm0>>44)+1,(long long)(wm1>>44)+1);pi(" ",xw);pi(" ",xw1);fprintf(OUT,"\n");
    for(int cx=0;cx<6;cx++)for(int cy=0;cy<6;cy++)if(cnt[cx][cy]){fprintf(OUT,"C %s %d %d %d %ld",NAME[q],2*cx,2*cy,t->ep,cnt[cx][cy]*t->mult);for(int i=0;i<3;i++)pi(" ",er[cx][cy][i]*t->mult*(i<2?t->dp:t->dp));for(int tw=0;tw<2;tw++)for(int z=0;z<4;z++)for(int i=0;i<3;i++)pi(" ",col[tw][z][cx][cy][i]*t->mult*t->dp);fprintf(OUT,"\n");}
    /* ---- blocks: s = (s0, s1) closed, without vertical links, energy 2, 4 or 6; t = (a, b; p) ---- */
    int ns=0;while(ns<c->N&&c->E[ns]<=6)ns++;if(ns>c->A)die("columns");if(ns!=NRHO)die("closed states");
    static I blk[2][4][4][4][6][6][4];static I be[4][4][6][6][4][2];static long bc[4][4][6][6][4];memset(blk,0,sizeof blk);memset(be,0,sizeof be);memset(bc,0,sizeof bc); /* es = (2i,2j), et = (2k,2l), flux */
    int*cx=malloc(4*ns),*cy=malloc(4*ns);for(int i=0;i<ns;i++){cx[i]=c->S[i].l[0]+c->S[i].l[1]+c->S[i].l[2]+c->S[i].l[3];cy[i]=c->E[i]-cx[i];}
    static const int etop[4]={0,8,6,4};
    /* y[s0][a]: pairs with total energy up to e (all of them) */
    i64**Y[2];int**al=malloc(sizeof(int*)*ns);int*nal=calloc(ns,4);Y[0]=calloc(ns,sizeof(i64*));Y[1]=calloc(ns,sizeof(i64*));i64 RG=0,NG=0;
    for(int i=0;i<ns;i++){if(c->E[i]==6&&!q)continue;int top=c->E[i]==0?8:etop[c->E[i]/2];top-=t->ep+t->E[0]; /* the partner has at least the energy of the lowest state */al[i]=malloc(4*N);for(int a=0;a<N;a++)if(t->E[a]<=top){if(t->E[a]+c->E[i]>t->E[N-1])die("columns too few");al[i][nal[i]++]=a;}
      for(int tw=0;tw<2;tw++){Y[tw][i]=malloc(8*(size_t)pl.n*(nal[i]?nal[i]:1));if(!Y[tw][i])die("memory");}
      I*ac2=malloc(32*(size_t)pl.n);for(int g=0;g<nal[i];g++){int m=fuse(t,al[i][g],c,i,fu,200000);I rs=0;memset(ac2,0,32*(size_t)pl.n);for(int r=0;r<m;r++){i64 w=fu[r].v;rs+=w<0?-w:w;for(int tw=0;tw<2;tw++){if(fu[r].d>=N)die("column missing");const i64*xx=X.x[tw][0]+(size_t)fu[r].d*pl.n;I*ao=ac2+(size_t)tw*pl.n;for(int p=0;p<pl.n;p++)ao[p]+=(I)w*xx[p];}}
        if((i64)rs>RG)RG=(i64)rs;if(m>NG)NG=m;for(int tw=0;tw<2;tw++)for(int p=0;p<pl.n;p++)Y[tw][i][(size_t)g*pl.n+p]=(i64)(ac2[(size_t)tw*pl.n+p]>>SH);}free(ac2);}
    i64 ym=0;for(int i=0;i<ns;i++)for(int tw=0;tw<2;tw++)if(Y[tw][i])for(size_t r=0;r<(size_t)nal[i]*pl.n;r++){i64 z=Y[tw][i][r];z=z<0?-z:z;if(z>ym)ym=z;}
    i64 ey0=big((((I)RG*ex0)>>SH)+1+(I)NG*FERR*((xm>>SH)+1)+2);I yw=((kk*(2*(I)ym+ey0)>>SH)*ey0>>SH)+9*(I)pl.n*((ym>>SH)+1)*((ym>>SH)+1)+8;
    fprintf(OUT,"BLOCKS %s rowsum %lld ymax %lld wround",NAME[q],(long long)(RG>>20),(long long)(ym>>44));pi(" ",yw);fprintf(OUT,"\n");
    static I st[2][4][2][4][4];
    for(int i=0;i<ns;i++)for(int j=0;j<ns;j++){int Es=c->E[i]+c->E[j];if(Es<2||Es>6||(Es==6&&!q)||!nal[i]||!nal[j])continue;int Et=etop[Es/2];int fs=c->fl[i]^c->fl[j];int esx=(cx[i]+cx[j])/2,esy=(cy[i]+cy[j])/2;i64 ks=mu(c->K[i],c->K[j]);
      for(int g=0;g<nal[i];g++){int a=al[i][g];for(int tw=0;tw<2;tw++){const i64*ya=Y[tw][i]+(size_t)g*pl.n;int ready=0;
        for(int h=0;h<nal[j];h++){int b=al[j][h],et=t->E[a]+t->E[b]+t->ep;if(et>Et||et<2||(t->fl[a]^t->fl[b])!=fs)continue;if(!ready){for(int p=0;p<pl.n;p++)wa[p]=mu(pl.KK[p],ya[p]);ready=1;}
          const i64*yb=Y[tw][j]+(size_t)h*pl.n;i64 w0[4];for(int r=0;r<4;r++){I s0=0;for(int p=pl.off[r];p<pl.off[r+1];p++)s0+=(I)wa[p]*yb[p];w0[r]=(i64)(s0>>SH);}
          i64 kt=mu(mu(t->K[a],t->K[b]),t->kp),kk2=mu(ks,kt);int ax=(ex[a]+ex[b])/2,ay=(ey[a]+ey[b])/2;
          for(int z=0;z<4;z++){I y0=0;for(int r=0;r<4;r++){int sg=((z&r)&1)^(((z&r)>>1)&1);y0+=sg?-w0[r]:w0[r];}{i64 q0=(i64)(y0<0?-y0:y0);if(q0>wmb)wmb=q0;}blk[tw][z][esx][esy][ax][ay][fs]+=mu(kk2,mu((i64)y0,(i64)y0));
            if(!q&&Es==2&&et==2&&fs==1){int si=i?(c->S[i].l[0]?0:1):2+(c->S[j].l[0]?0:1),ti=a?(t->S[a].l[0]?0:1):2+(t->S[b].l[0]?0:1);st[tw][z][0][si][ti]=y0;}}
          if(!tw){bc[esx][esy][ax][ay][fs]++;i64 ta=big(((I)tau0[a]*RHO[i]>>20)+1),tb=big(((I)tau0[b]*RHO[j]>>20)+1);be[esx][esy][ax][ay][fs][0]+=mup(kk2+16,mup(ta,tb)+1)+1;be[esx][esy][ax][ay][fs][1]+=kk2+16;}}}}}
    for(int a=0;a<4;a++)for(int b=0;b<4;b++)for(int d=0;d<6;d++)for(int g=0;g<6;g++)for(int h=0;h<4;h++)if(bc[a][b][d][g][h]){fprintf(OUT,"B %s %d %d %d %d %d %d %ld",NAME[q],2*a,2*b,2*d,2*g,t->ep,h,bc[a][b][d][g][h]*t->mult);for(int i=0;i<2;i++)pi(" ",be[a][b][d][g][h][i]*t->mult*t->dp);for(int tw=0;tw<2;tw++)for(int z=0;z<4;z++)pi(" ",blk[tw][z][a][b][d][g][h]*t->mult*t->dp);fprintf(OUT,"\n");}
    fprintf(OUT,"LARGEST %s %lld\n",NAME[q],(long long)(wmb>>44)+1);
    if(!q){{I zt=0;for(int b=0;b<c->A;b++)zt+=mup(c->K[b]+8,c->nn[b])+1;fprintf(OUT,"T %lld %lld",(long long)tau[0],(long long)tau0[0]);pi(" ",zt);fprintf(OUT," %lld\n",(long long)c->nn[0]);}int la=-1;for(int a=0;a<N;a++)if(t->E[a]==2&&t->S[a].l[0]){la=a;}i64 tl=big(((I)tau0[la]*RHO[la]>>20)+1),t0=big(((I)tau0[0]*RHO[la]>>20)+1);
      for(int tw=0;tw<2;tw++)for(int z=0;z<4;z++){fprintf(OUT,"L %d %d",tw,z);for(int a=0;a<4;a++)for(int b=0;b<4;b++)pi(" ",st[tw][z][0][a][b]);fprintf(OUT," %lld %lld\n",(long long)tl,(long long)t0);}}
    for(int i=0;i<ns;i++){free(Y[0][i]);free(Y[1][i]);}for(int i=0;i<4;i++)free(X.x[i>>1][i&1]);free(fu);free(wa);free(wa1);free(pl.p);free(pl.KK);free(pl.K1);free(tau);free(tau0);fflush(OUT);}
  fprintf(OUT,"END\n");fclose(OUT);return 0;}
