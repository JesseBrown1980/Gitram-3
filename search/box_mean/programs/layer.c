/* Integer tables of the 2x2 layer: V[c][a] = integral of V * c * a over the 8 links, V = product of the 4 face weights, for spin network states with outer spins p.
   Fixed point 2^-54, products in 128 bits, no floating point.  Values: weight, first and second insertion of S = sum of the half traces of the 4 faces, each split by the
   parity of the label of one odd face (plain = even + odd, centre twist = even - odd).  A bound of the error of every number is carried along.
   usage: layer sixj.bin weights.bin EM EA p0 p1 p2 p3 order(0 or 2) out.bin      rows c with energy up to EM, columns a up to EA
   sites v = x+2y; links X[v] = v -> v+x, Y[v] = v -> v+y; legs of a site: 0 = X[v], 1 = Y[v], 2 = X[v-x], 3 = Y[v-y].
   tree A: ((0 1)j,(2 3)j')p at even sites, tree B: ((1 2)j,(0 3)j')p at odd sites; the even faces are diagonal in these couplings, the odd ones in the other tree. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
typedef int64_t i64; typedef __int128 I; typedef uint32_t u32; typedef uint64_t u64; typedef unsigned char u8;
#ifndef SH
#define SH 54
#endif
#ifndef NM
#define NM 9
#endif
static i64*SJ,W[6][16],SQ[17][17]; static int EM,EA,P[4],ORD;
static void die(const char*s){fprintf(stderr,"layer: %s\n",s);exit(1);}
static inline i64 mu(i64 a,i64 b){return(i64)(((I)a*b)>>SH);}
static inline int tri(int a,int b,int c){return !((a+b+c)&1)&&c<=a+b&&c>=abs(a-b);}
static inline i64 sj(int a,int b,int c,int d,int e,int f){return SJ[((((((a<<4|b)<<4)|c)<<4|d)<<4)|e)<<4|f];}
static i64 isq(I x){i64 r=0;for(int b=62;b>=0;b--){i64 t=r|((i64)1<<b);if((I)t*t<=x)r=t;}return r;}
/* <B tree (i,i') | A tree (j,j')> for legs k: (-1)^((k0+k1-j)/2) sqrt(dims) 9j{k1 k0 j; k2 k3 j'; i i' p}, scale 2^54 */
static i64 rec(const u8*k,int j,int jp,int i,int ip,int p){
  int a=k[1],b=k[0],c=j,d=k[2],e=k[3],f=jp,g=i,h=ip; if(!tri(a,b,c)||!tri(d,e,f)||!tri(g,h,p)||!tri(a,d,g)||!tri(b,e,h)||!tri(c,f,p))return 0;
  I s=0;int lo=abs(a-p),hi=a+p;if(abs(f-b)>lo)lo=abs(f-b);if(f+b<hi)hi=f+b;if(abs(h-d)>lo)lo=abs(h-d);if(h+d<hi)hi=h+d; if(hi>15)die("label above 15");
  for(int x=lo;x<=hi;x+=2){I t=((I)sj(a,b,c,f,p,x)*sj(d,e,f,b,x,h))>>60;t=(t*sj(g,h,p,x,a,d))>>60;s+=(x&1?-1:1)*(x+1)*t;}
  I r=(s*SQ[c][g])>>SH; r=(r*SQ[f][h])>>60; return(i64)(((a+b-c)/2)&1?-r:r);}
/* one face: corners v0 (0,1), v0+x (1,2), v0+x+y (2,3), v0+y (0,3); links L0 = X[v0], L1 = Y[v0+x], L2 = X[v0+y], L3 = Y[v0]; J = couplings of the corners */
static inline i64 corner(int ka,int kb,int j,int qa,int qb,int n,int first){
  i64 z=sj(ka,kb,j,qb,qa,n);if(!z)return 0;i64 r=(i64)(((I)(first?SQ[ka][qa]:SQ[kb][qb])*z)>>60);return((kb+n+j+qa)/2)&1?-r:r;}
static void face(const u8*k,const u8*J,const u8*q,i64*m){ /* sum over n of weight_n (-1)^n * four corners */
  int lo=0,hi=NM;for(int l=0;l<4;l++){int a=abs(k[l]-q[l]),b=k[l]+q[l];if(a>lo)lo=a;if(b<hi)hi=b;}
  I s[3]={0,0,0};if((lo^k[0]^q[0])&1)lo++;
  for(int n=lo;n<=hi;n+=2){i64 c0=corner(k[0],k[3],J[0],q[0],q[3],n,1);if(!c0)continue;i64 c1=corner(k[1],k[0],J[1],q[1],q[0],n,1);if(!c1)continue;i64 c2=corner(k[2],k[1],J[2],q[2],q[1],n,1);if(!c2)continue;
    i64 c3=corner(k[2],k[3],J[3],q[2],q[3],n,0);if(!c3)continue;i64 e=mu(mu(c0,c1),mu(c2,c3));for(int o=0;o<=ORD;o++)s[o]+=(I)(n&1?-e:e)*W[o][n];}
  for(int o=0;o<3;o++)m[o]=(i64)(s[o]>>SH);}
typedef struct{u8 l[8],j[8];}St; /* labels X0..X3 Y0..Y3; j[2v], j[2v+1] = couplings at site v in the own tree */
static St*S;static int N,NA; /* the states are sorted by energy; the first NA are the columns */
static const int par4[4]={0,1,1,0};
static inline void legs(const u8*l,int v,u8*k){k[0]=l[v];k[1]=l[4+v];k[2]=l[v^1];k[3]=l[4+(v^2)];}
static void addstate(const u8*l){u8 k[4];int opt[4][64][2],no[4];
  for(int v=0;v<4;v++){legs(l,v,k);no[v]=0;int a=par4[v]?k[1]:k[0],b=par4[v]?k[2]:k[1],c=par4[v]?k[0]:k[2],d=k[3];
    for(int j=abs(a-b);j<=a+b;j+=2)for(int q=abs(c-d);q<=c+d;q+=2)if(tri(j,q,P[v])){opt[v][no[v]][0]=j;opt[v][no[v]++][1]=q;}if(((a+b+c+d+P[v])&1)||!no[v])return;}
  for(int a=0;a<no[0];a++)for(int b=0;b<no[1];b++)for(int c=0;c<no[2];c++)for(int d=0;d<no[3];d++){if(!(N&(N-1)))S=realloc(S,sizeof(St)*(N?2*N:1));St*s=&S[N++];memcpy(s->l,l,8);
    int*o[4]={opt[0][a],opt[1][b],opt[2][c],opt[3][d]};for(int v=0;v<4;v++){s->j[2*v]=o[v][0];s->j[2*v+1]=o[v][1];}}}
static void enumerate(int i,int left,u8*l){if(i==8){addstate(l);return;}for(int m=0;m<=left;m++){l[i]=m;enumerate(i+1,left-m,l);}l[i]=0;}
static int cmp(const void*a,const void*b){const St*x=a,*y=b;int e=0,f=0;for(int i=0;i<8;i++){e+=x->l[i];f+=y->l[i];}return e!=f?e-f:memcmp(x,y,sizeof(St));}
/* faces: lower left corner v0; even: 0, 3; odd: 1, 2 */
static inline void flabels(const u8*l,int v,u8*k){k[0]=l[v];k[1]=l[4+(v^1)];k[2]=l[v^2];k[3]=l[4+v];}
static inline void setface(u8*l,int v,const u8*k){l[v]=k[0];l[4+(v^1)]=k[1];l[v^2]=k[2];l[4+v]=k[3];}
/* couplings of the four corners of face v from a table c[2*site+pair], pair 0 = (01) or (12), pair 1 = (23) or (03) */
static inline void fj(const u8*c,int v,u8*J){J[0]=c[2*v];J[1]=c[2*(v^1)];J[2]=c[2*(v^3)+1];J[3]=c[2*(v^2)+1];}
static inline u32 pk4(const u8*k){return k[0]|k[1]<<4|k[2]<<8|k[3]<<12;}
static inline u32 pk8(const u8*k){return pk4(k)|pk4(k+4)<<16;}
/* ---- targets: label sets of the states a, and the couplings (i,i') of the other tree that they allow ---- */
typedef struct{int first,n;u8 l[8];}Gr;static Gr*G;static int NG;
typedef struct{u32 key;int n,cap;int*g;int*x3,*x4;i64*rr;int*ro;}Iset;static Iset*IS;static int NI;static int*IH;static u32 IHM;
static int iset(u32 k,int make){u32 h=(k*2654435761u)&IHM;while(IH[h]>=0){if(IS[IH[h]].key==k)return IH[h];h=(h+1)&IHM;}if(!make)return -1;if(NI*2>(int)IHM)die("too many couplings");if(!(NI&(NI-1)))IS=realloc(IS,sizeof(Iset)*(NI?2*NI:1));memset(&IS[NI],0,sizeof(Iset));IS[NI].key=k;IH[h]=NI;return NI++;}
/* lists of target tuples of an odd face for given corner couplings */
typedef struct{u32 key;int n;u32*t;}Tl;static Tl*TL;static int NT;static int*TH;
static int tlist(u32 J){u32 h=(J*2654435761u)&65535;while(TH[h]>=0){if(TL[TH[h]].key==J)return TH[h];h=(h+1)&65535;}if(NT>40000)die("lists");if(!(NT&(NT-1)))TL=realloc(TL,sizeof(Tl)*(NT?2*NT:1));TL[NT]=(Tl){J,0,NULL};TH[h]=NT;return NT++;}
static int tadd(int t,u32 k){Tl*q=&TL[t];for(int i=0;i<q->n;i++)if(q->t[i]==k)return i;q->t=realloc(q->t,4*(q->n+1));q->t[q->n]=k;return q->n++;}
static i64 ownrec(const u8*k,int v,const u8*jj,int i,int ip){ /* <other tree (i,i') | own tree jj> */ return par4[v]?rec(k,i,ip,jj[0],jj[1],P[v]):rec(k,jj[0],jj[1],i,ip,P[v]);}
static int IMAX;
static void targets(void){
  IHM=(1u<<18)-1;IH=malloc(4*(IHM+1));memset(IH,-1,4*(IHM+1));TH=malloc(4*65536);memset(TH,-1,4*65536);G=malloc(sizeof(Gr)*NA);
  for(int a=0;a<NA;a++){if(!a||memcmp(S[a].l,S[a-1].l,8)){G[NG].first=a;G[NG].n=0;memcpy(G[NG++].l,S[a].l,8);}G[NG-1].n++;}
  for(int g=0;g<NG;g++){u8 k[4];int opt[4][64][2],no[4];for(int v=0;v<4;v++){legs(G[g].l,v,k);no[v]=0;int a=par4[v]?k[0]:k[1],b=par4[v]?k[1]:k[2],c=par4[v]?k[2]:k[0],d=k[3];
      for(int i=abs(a-b);i<=a+b;i+=2)for(int q=abs(c-d);q<=c+d;q+=2)if(tri(i,q,P[v])){opt[v][no[v]][0]=i;opt[v][no[v]++][1]=q;if(i>IMAX)IMAX=i;if(q>IMAX)IMAX=q;}}
    for(int a=0;a<no[0];a++)for(int b=0;b<no[1];b++)for(int c=0;c<no[2];c++)for(int d=0;d<no[3];d++){int*o[4]={opt[0][a],opt[1][b],opt[2][c],opt[3][d]};u8 c8[8],J[4],q[4];for(int v=0;v<4;v++){c8[2*v]=o[v][0];c8[2*v+1]=o[v][1];}
      int s=iset(pk8(c8),1);Iset*z=&IS[s];if(z->n==z->cap){z->cap=z->cap?2*z->cap:4;z->g=realloc(z->g,4*z->cap);z->x3=realloc(z->x3,4*z->cap);z->x4=realloc(z->x4,4*z->cap);z->ro=realloc(z->ro,4*z->cap);}
      z->g[z->n]=g;fj(c8,1,J);flabels(G[g].l,1,q);z->x3[z->n]=tadd(tlist(pk4(J)),pk4(q));fj(c8,2,J);flabels(G[g].l,2,q);z->x4[z->n]=tadd(tlist(pk4(J)),pk4(q));z->n++;}}
  for(int s=0;s<NI;s++){Iset*z=&IS[s];int t=0;for(int i=0;i<z->n;i++){z->ro[i]=t;t+=G[z->g[i]].n;}z->rr=malloc(8*(size_t)t);
    for(int i=0;i<z->n;i++)for(int m=0;m<G[z->g[i]].n;m++){const St*a=&S[G[z->g[i]].first+m];i64 r=(i64)1<<SH;u8 k[4];for(int v=0;v<4&&r;v++){legs(a->l,v,k);r=mu(r,ownrec(k,v,a->j+2*v,(z->key>>(8*v))&15,(z->key>>(8*v+4))&15));}z->rr[z->ro[i]+m]=r;}}}
/* ---- caches (one set per thread) ---- */
typedef struct{u32 k1,k2;int n;u32*t;i64*m;}Fl; /* even face: all targets q of source k with couplings J */
typedef struct{Fl*f;int nf;int*h;u32 hm; struct{u64 k;i64*m;}*o;int no;int*oh;u32 om; struct{u64 k;int n;struct Ro{u8 i,p;i64 r;}*r;}*r;int nr;int*rh;u32 rm;}Ca;
static void cainit(Ca*c){memset(c,0,sizeof*c);c->hm=(1u<<20)-1;c->h=malloc(4*(c->hm+1));memset(c->h,-1,4*(c->hm+1));c->om=(1u<<23)-1;c->oh=malloc(4*(size_t)(c->om+1));memset(c->oh,-1,4*(size_t)(c->om+1));c->rm=(1u<<21)-1;c->rh=malloc(4*(size_t)(c->rm+1));memset(c->rh,-1,4*(size_t)(c->rm+1));}
static inline u64 mix(u64 k){k*=0x9E3779B97F4A7C15ULL;return k^(k>>29);}
static Fl*even(Ca*c,const u8*k,const u8*J){u32 a=pk4(k),b=pk4(J);u32 h=(u32)mix((u64)a<<32|b)&c->hm;while(c->h[h]>=0){Fl*f=&c->f[c->h[h]];if(f->k1==a&&f->k2==b)return f;h=(h+1)&c->hm;}
  if(!(c->nf&(c->nf-1)))c->f=realloc(c->f,sizeof(Fl)*(c->nf?2*c->nf:1));Fl*f=&c->f[c->nf];c->h[h]=c->nf++;f->k1=a;f->k2=b;f->n=0;f->t=NULL;f->m=NULL;int cap=0;u8 q[4];
  for(q[0]=0;q[0]<=k[0]+NM;q[0]++){ if(q[0]>15)die("label above 15"); for(int x=abs(q[0]-J[1]);x<=q[0]+J[1]&&x<=k[1]+NM;x+=2){q[1]=x;for(int y=abs(x-J[2]);y<=x+J[2]&&y<=k[2]+NM;y+=2){q[2]=y;for(int z=abs(y-J[3]);z<=y+J[3]&&z<=k[3]+NM;z+=2){q[3]=z;if(!tri(q[0],z,J[0]))continue;
      i64 m[3];face(k,J,q,m);if(f->n==cap){cap=cap?2*cap:16;f->t=realloc(f->t,4*cap);f->m=realloc(f->m,24*cap);}f->t[f->n]=pk4(q);memcpy(f->m+3*f->n,m,24);f->n++;}}}}
  return f;}
static i64*oddv(Ca*c,u32 J,u32 k,int t){u64 key=(u64)J<<16|k;u32 h=(u32)mix(key)&c->om;while(c->oh[h]>=0){if(c->o[c->oh[h]].k==key)return c->o[c->oh[h]].m;h=(h+1)&c->om;}
  if(c->no*2>(int)c->om)die("cache");if(!(c->no&(c->no-1)))c->o=realloc(c->o,sizeof(*c->o)*(c->no?2*c->no:1));i64*m=malloc(24*(size_t)TL[t].n);u8 a[4],b[4],j[4];for(int i=0;i<4;i++){a[i]=k>>(4*i)&15;j[i]=J>>(4*i)&15;}
  for(int i=0;i<TL[t].n;i++){for(int l=0;l<4;l++)b[l]=TL[t].t[i]>>(4*l)&15;face(a,j,b,m+3*i);}c->o[c->no].k=key;c->o[c->no].m=m;c->oh[h]=c->no++;return m;}
static struct Ro*recl(Ca*c,int v,const u8*k,const u8*jj,int*n){u64 key=(u64)(par4[v]|P[v]<<1)<<24|(u64)pk4(k)<<8|jj[0]|jj[1]<<4;u32 h=(u32)mix(key)&c->rm;while(c->rh[h]>=0){int i=c->rh[h];if(c->r[i].k==key){*n=c->r[i].n;return c->r[i].r;}h=(h+1)&c->rm;}
  if(c->nr*2>(int)c->rm)die("cache");if(!(c->nr&(c->nr-1)))c->r=realloc(c->r,sizeof(*c->r)*(c->nr?2*c->nr:1));struct Ro b[256];int m=0;int x=par4[v]?k[0]:k[1],y=par4[v]?k[1]:k[2],z=par4[v]?k[2]:k[0],w=k[3];
  for(int i=abs(x-y);i<=x+y&&i<=IMAX;i+=2)for(int q=abs(z-w);q<=z+w&&q<=IMAX;q+=2)if(tri(i,q,P[v])){if(m==256)die("couplings");b[m].i=i;b[m].p=q;b[m++].r=ownrec(k,v,jj,i,q);}
  struct Ro*s=malloc(sizeof(struct Ro)*(m?m:1));memcpy(s,b,sizeof(struct Ro)*m);c->r[c->nr].k=key;c->r[c->nr].n=m;c->r[c->nr].r=s;c->rh[h]=c->nr++;*n=m;return s;}
typedef struct{int s;u32 g3,g4;i64 x[3];}En;
static int cen(const void*a,const void*b){const En*x=a,*y=b;return x->s!=y->s?(x->s<y->s?-1:1):x->g4!=y->g4?(x->g4<y->g4?-1:1):0;}
static i64*V;static long long ENT; /* largest over the rows: number of entries, sum |rr|, sums |x_o| before and |x_o rr| after the recoupling (sums in units 2^-20, rounded up) */
static i64 ST[8];
static void big(I v){if(v>=((I)1<<62)||v<=-((I)1<<62))die("number too large");}
static void row(Ca*ca,int c,En**buf,int*cap,I**T,int*tcap){
  const St*s=&S[c];u8 k[4],J[4];flabels(s->l,0,k);fj(s->j,0,J);Fl f1=*even(ca,k,J);flabels(s->l,3,k);fj(s->j,3,J);Fl f2=*even(ca,k,J);int n=0;I ax[8]={0};
  for(int a=0;a<f1.n;a++)for(int b=0;b<f2.n;b++){u8 l[8],q[4];for(int i=0;i<4;i++)q[i]=f1.t[a]>>(4*i)&15;setface(l,0,q);for(int i=0;i<4;i++)q[i]=f2.t[b]>>(4*i)&15;setface(l,3,q);
    const i64*m1=f1.m+3*a,*m2=f2.m+3*b;i64 x[3];x[0]=mu(m1[0],m2[0]);x[1]=x[2]=0;if(ORD){x[1]=mu(m1[1],m2[0])+mu(m1[0],m2[1]);x[2]=mu(m1[2],m2[0])+2*mu(m1[1],m2[1])+mu(m1[0],m2[2]);}
    struct Ro*r[4];int nr[4],z=1;for(int v=0;v<4;v++){legs(l,v,k);r[v]=recl(ca,v,k,s->j+2*v,&nr[v]);if(!nr[v]){z=0;break;}}if(!z)continue;
    flabels(l,1,k);u32 g3=pk4(k);flabels(l,2,k);u32 g4=pk4(k);
    for(int i0=0;i0<nr[0];i0++)for(int i1=0;i1<nr[1];i1++){i64 r01=mu(r[0][i0].r,r[1][i1].r);for(int i2=0;i2<nr[2];i2++)for(int i3=0;i3<nr[3];i3++){u32 key=(u32)(r[0][i0].i|r[0][i0].p<<4)|(u32)(r[1][i1].i|r[1][i1].p<<4)<<8|(u32)(r[2][i2].i|r[2][i2].p<<4)<<16|(u32)(r[3][i3].i|r[3][i3].p<<4)<<24;int is=iset(key,0);if(is<0)continue;
      i64 rr=mu(r01,mu(r[2][i2].r,r[3][i3].r));if(n==*cap){*cap=*cap?2**cap:1<<16;*buf=realloc(*buf,sizeof(En)**cap);}En*e=&(*buf)[n++];e->s=is;e->g3=g3;e->g4=g4;ax[1]+=rr<0?-rr:rr;for(int o=0;o<3;o++){e->x[o]=mu(x[o],rr);ax[2+o]+=x[o]<0?-x[o]:x[o];ax[5+o]+=e->x[o]<0?-e->x[o]:e->x[o];}}}}
  qsort(*buf,n,sizeof(En),cen);
  #pragma omp critical
  {ENT+=n;ax[0]=n;for(int i=1;i<8;i++)ax[i]=(ax[i]>>(SH-20))+1;for(int i=0;i<8;i++){big(ax[i]);if((i64)ax[i]>ST[i])ST[i]=(i64)ax[i];}}
  i64*out=V+(size_t)c*NA*6;I*acc=calloc((size_t)NA*6,16);
  for(int a=0;a<n;){int is=(*buf)[a].s,b=a;while(b<n&&(*buf)[b].s==is)b++;Iset*z=&IS[is];u8 c8[8];for(int i=0;i<8;i++)c8[i]=z->key>>(4*i)&15;fj(c8,1,J);u32 J3=pk4(J);fj(c8,2,J);u32 J4=pk4(J);int t3=tlist(J3),t4=tlist(J4),n3=TL[t3].n;
    I*Z=calloc((size_t)z->n*6,16);if(n3*6>*tcap){*tcap=n3*6;*T=realloc(*T,16*(size_t)*tcap);}
    for(int p=a;p<b;){int q=p;u32 g4=(*buf)[p].g4;memset(*T,0,16*(size_t)n3*6);
      for(;q<b&&(*buf)[q].g4==g4;q++){En*e=&(*buf)[q];const i64*m=oddv(ca,J3,e->g3,t3);for(int i=0;i<n3;i++){const i64*w=m+3*i;if(!w[0]&&!w[1])continue;I*t=*T+6*i+((((e->g3^TL[t3].t[i])&1))?3:0);t[0]+=(I)e->x[0]*w[0];if(ORD){t[1]+=(I)e->x[1]*w[0]+(I)e->x[0]*w[1];t[2]+=(I)e->x[2]*w[0]+2*(I)e->x[1]*w[1]+(I)e->x[0]*w[2];}}}
      for(int i=0;i<n3*6;i++)(*T)[i]>>=SH;const i64*m=oddv(ca,J4,g4,t4);
      for(int g=0;g<z->n;g++){const I*t=*T+6*z->x3[g];const i64*w=m+3*z->x4[g];if(!w[0]&&!w[1])continue;I*y=Z+6*g;for(int h=0;h<6;h+=3){y[h]+=t[h]*w[0];if(ORD){y[h+1]+=t[h+1]*w[0]+t[h]*w[1];y[h+2]+=t[h+2]*w[0]+2*t[h+1]*w[1]+t[h]*w[2];}}}
      p=q;}
    for(int g=0;g<z->n;g++){Gr*gr=&G[z->g[g]];i64 y[6];for(int h=0;h<6;h++){I q=Z[6*g+h]>>SH;big(q);y[h]=(i64)q;}for(int m=0;m<gr->n;m++){i64 r=z->rr[z->ro[g]+m];if(r)for(int h=0;h<6;h++)acc[6*(size_t)(gr->first+m)+h]+=(I)y[h]*r;}}
    free(Z);a=b;}
  for(size_t i=0;i<(size_t)NA*6;i++){I q=acc[i]>>SH;big(q);out[i]=(i64)q;}free(acc);}
int main(int ac,char**av){if(ac!=11)die("arguments");FILE*f=fopen(av[1],"rb");i64 n;if(!f||fread(&n,8,1,f)!=1)die("sixj");i64*k=malloc(8*n),*v=malloc(8*n);if(fread(k,8,n,f)!=(size_t)n||fread(v,8,n,f)!=(size_t)n)die("sixj");fclose(f);SJ=calloc(1<<24,8);for(i64 i=0;i<n;i++)SJ[k[i]]=v[i];
  f=fopen(av[2],"rb");if(!f||fread(W,8,96,f)!=96)die("weights");fclose(f);EM=atoi(av[3]);EA=atoi(av[4]);for(int i=0;i<4;i++)P[i]=atoi(av[5+i]);ORD=atoi(av[9]);for(int a=0;a<17;a++)for(int b=0;b<17;b++)SQ[a][b]=isq(((I)((a+1)*(b+1)))<<(2*SH));
  u8 l[8]={0};enumerate(0,EM,l);qsort(S,N,sizeof(St),cmp);for(NA=0;NA<N;NA++){int e=0;for(int i=0;i<8;i++)e+=S[NA].l[i];if(e>EA)break;}targets();V=malloc((size_t)N*NA*48);if(!V)die("memory");int done=0;
  #pragma omp parallel
  {Ca ca;cainit(&ca);En*buf=NULL;int cap=0,tc=0;I*T=NULL;
   #pragma omp for schedule(dynamic,1)
   for(int c=N-1;c>=0;c--){row(&ca,c,&buf,&cap,&T,&tc);
     #pragma omp atomic
     done++;}}
  f=fopen(av[10],"wb");i64 hd[16]={N,ORD|(i64)NA<<8,EM,NI,P[0],P[1],P[2],P[3]};memcpy(hd+8,ST,64);fwrite(hd,8,16,f);fwrite(S,sizeof(St),N,f);if(fwrite(V,8,(size_t)N*NA*6,f)!=(size_t)N*NA*6)die("write");fclose(f);
  printf("states %d columns %d label sets %d couplings %d entries %lld; row maxima: entries %lld, sum|r| %lld, sum|x| %lld %lld %lld, sum|xr| %lld %lld %lld (integer parts)\n",N,NA,NG,NI,ENT,(long long)ST[0],(long long)(ST[1]>>20),(long long)(ST[2]>>20),(long long)(ST[3]>>20),(long long)(ST[4]>>20),(long long)(ST[5]>>20),(long long)(ST[6]>>20),(long long)(ST[7]>>20));return 0;}
