/* The witnesses of Draft 8: finite flat responses to a unit force on one link or to the curl of one square.  This is the first part of response141.c of Review 141, without its sums, and with one change: the outermost faces.
   usage: witness145 B D name FILE      (B is not used here; D blocks on each side; name = i0..i3 c0..c3 (links) s0..s2 f0..f2 k0..k2 (squares))
   How a witness is found does not matter: sums145.c and own145.c compute the exact remainder from the whole numbers w and lambda in FILE. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef long long i64; typedef __int128 i128;
#define WS 40            /* w is in units of 2^-40 */
#define HS 30            /* frame angles in units of 2^-30, rounded up */
#define DEN 46656        /* 81 * 24 * 24: the weights of the paths */
static void die(const char*s){fprintf(stderr,"FAIL %s\n",s);exit(1);}
static i64 updiv(i128 a,i128 b){ if(a<0||b<=0) die("updiv"); return (i64)((a+b-1)/b); }
static i64 rdiv(i128 a,i64 b){ return a>=0?(i64)((a+b/2)/b):-(i64)((-a+b/2)/b); }

/* ---------- paths of one face: window links (y, axis), y0 in -1..4, others in -1..1 */
#define NE 459
static int Ex[NE][5]; static int Eidx[6][3][3][3][4]; static int ne=0;
static i64 G0[NE], MM[NE]; static i64 P2[NE][NE], KS[NE][NE]; static i64 KA[NE][NE];   /* KA = ceil(2^20 |KS/DEN - G0 G0/DEN^2|) */
static int act[NE], na=0; static int ccl[NE]; static i64 *P3;   /* P3[k][ci][cj] over DEN */
static int cr3(int v){ int r=((v%3)+3)%3; return r==2?-1:r; }
static int lcls(const int*x,int a){ int c=cr3(x[a])==1?4:0,n=0; for(int j=0;j<4;j++) if(j!=a&&cr3(x[j])!=0) n++; return c+n; }
static int scls(const int*x,int a,int b){ int c=(cr3(x[a])==1)+(cr3(x[b])==1),n=0; for(int j=0;j<4;j++) if(j!=a&&j!=b&&cr3(x[j])!=0) n++; return 3*c+n; }
static int maxlen=0; static i64 sumw=0, len2=0,len1=0;
static void word(int*e,int*s,int n,i64 w){
  sumw+=w; len2+=w*n*n; len1+=w*n; if(n>maxlen)maxlen=n;
  int cnt[8]={0}; for(int i=0;i<n;i++) cnt[ccl[e[i]]]++;
  for(int i=0;i<n;i++){
    G0[e[i]]+=w*s[i]; MM[e[i]]+=w;
    for(int c=0;c<8;c++)for(int d=0;d<8;d++) P3[64*e[i]+8*c+d]+=w*cnt[c]*cnt[d];
    for(int j=0;j<n;j++){ P2[e[i]][e[j]]+=w; if(j<i) KS[e[i]][e[j]]+=w*s[i]*s[j]; else if(j>i) KS[e[i]][e[j]]-=w*s[i]*s[j]; } } }
static int permlist(const int*ax,int k,int out[24][4]){
  int c=0; if(k==0) return 1; int idx[4];
  for(int t=0;t<256;t++){ int u=t,ok=1; for(int i=0;i<k;i++){idx[i]=u%4;u/=4; if(idx[i]>=k)ok=0;} if(u||!ok)continue;
    for(int i=0;i<k;i++)for(int j=0;j<i;j++) if(idx[i]==idx[j])ok=0;
    if(!ok)continue;
    for(int i=0;i<k;i++)out[c][i]=ax[idx[i]];
    c++; }
  return c; }
static void words(void){
  for(int y0=-1;y0<=4;y0++)for(int y1=-1;y1<=1;y1++)for(int y2=-1;y2<=1;y2++)for(int y3=-1;y3<=1;y3++)for(int a=0;a<4;a++){
    int y[4]={y0,y1,y2,y3}; Eidx[y0+1][y1+1][y2+1][y3+1][a]=-1; if(y[a]+1>(a?1:4)) continue;
    if(ne>=NE)die("links");
    for(int k=0;k<4;k++)Ex[ne][k]=y[k];
    Ex[ne][4]=a; ccl[ne]=lcls(y,a); Eidx[y0+1][y1+1][y2+1][y3+1][a]=ne++; }
  if(ne!=NE)die("window");
  P3=calloc(64*NE,8); static int L[24][4];
  for(int t=0;t<81;t++){ int z[4],u=t,ax[4],k=0;
    for(int j=0;j<4;j++){z[j]=u%3-1;u/=3;}
    for(int j=0;j<4;j++)if(z[j])ax[k++]=j;
    int f=permlist(ax,k,L); if(k==0)f=1; i64 w=DEN/81/(f*f);
    for(int p=0;p<f;p++)for(int q=0;q<f;q++){ int x[4]={0,0,0,0},e[16],s[16],n=0;
      for(int st=0;st<2*k+3;st++){ int a,d; if(st<k){a=L[p][st];d=z[a];} else if(st<k+3){a=0;d=1;} else {a=L[q][k-1-(st-k-3)];d=-z[a];}
        int lo[4]; for(int j=0;j<4;j++)lo[j]=x[j];
        if(d<0)lo[a]--;
        x[a]+=d; int id=Eidx[lo[0]+1][lo[1]+1][lo[2]+1][lo[3]+1][a]; if(id<0)die("path");
        if(n&&e[n-1]==id&&s[n-1]==-d)n--; else {e[n]=id;s[n]=d;n++;} }
      if(x[0]!=3||x[1]||x[2]||x[3])die("end");
      word(e,s,n,w); } }
  if(sumw!=DEN)die("weights");
  i64 c=0; for(int i=0;i<NE;i++) if(ccl[i]>=4&&Ex[i][4]==0) c+=G0[i];
  if(c!=DEN)die("crossing");
  for(int i=0;i<NE;i++) if(MM[i]) act[na++]=i;
  for(int i=0;i<NE;i++)for(int j=0;j<NE;j++){ i128 v=(i128)KS[i][j]*DEN-(i128)G0[i]*G0[j]; if(v<0)v=-v; KA[i][j]=updiv(v<<20,(i128)DEN*DEN); } }

/* ---------- the box, with one layer of empty blocks around it */
static int blo[4],bhi[4],n_[4]; static i64 str[4],V; static int off[4];     /* coordinate = index + off */
#define FORX int x[4]; for(x[0]=0;x[0]<n_[0];x[0]++)for(x[1]=0;x[1]<n_[1];x[1]++)for(x[2]=0;x[2]<n_[2];x[2]++)for(x[3]=0;x[3]<n_[3];x[3]++)
#define AT_ (x[0]*str[0]+x[1]*str[1]+x[2]*str[2]+x[3])
static i64 site(const int*c){ i64 s=0; for(int a=0;a<4;a++){int i=c[a]-off[a]; if(i<0||i>=n_[a]) return -1; s+=i*str[a];} return s; }
static unsigned char *in,*isc,*inb;    /* link inside the box, centre of a block, site inside the box */
static const int PA[6]={0,0,0,1,1,2},PB[6]={1,2,3,2,3,3};
static void curl(const i64*w,i64*F){ memset(F,0,sizeof(i64)*6*V);
  FORX{ i64 s=AT_; for(int k=0;k<6;k++){int a=PA[k],b=PB[k]; if(x[a]+1>=n_[a]||x[b]+1>=n_[b])continue; F[6*s+k]=w[4*s+a]+w[4*(s+str[a])+b]-w[4*(s+str[b])+a]-w[4*s+b];} } }
static void curlT(const i64*F,i64*w){ memset(w,0,sizeof(i64)*4*V);
  FORX{ i64 s=AT_; for(int k=0;k<6;k++){int a=PA[k],b=PB[k]; i64 f=F[6*s+k]; if(!f)continue; w[4*s+a]+=f; w[4*(s+str[a])+b]+=f; w[4*(s+str[b])+a]-=f; w[4*s+b]-=f;} } }
typedef struct{int c[4],mu,full;} face; static face*fa; static int nf=0; static i64 (*fl)[NE]=0; static int crl[27];
static void facelinks(const face*f,i64*out){ for(int e=0;e<NE;e++){ int y[4];
    for(int k=0;k<4;k++){int o=k==0?f->mu:(k==f->mu?0:k); y[o]=Ex[e][k];}
    int a=Ex[e][4]; a=a==0?f->mu:(a==f->mu?0:a);
    for(int k=0;k<4;k++)y[k]+=3*f->c[k];
    i64 s=site(y); if(s<0)die("face outside");
    out[e]=4*s+a; } }
static i64 Gf(const i64*w,int f){ i128 t=0; for(int q=0;q<na;q++){int e=act[q]; t+=(i128)G0[e]*w[fl[f][e]];} return rdiv(t,DEN); }
static void proj(i64*w){ static i64*g=0; if(!g)g=malloc(8*nf);
  for(int f=0;f<nf;f++) g[f]=fa[f].full?Gf(w,f):0;
  for(int f=0;f<nf;f++) if(g[f]) for(int k=0;k<27;k++) w[fl[f][crl[k]]]-=g[f]; }
static void projT(i64*u){ for(int f=0;f<nf;f++) if(fa[f].full){ i64 t=0; for(int k=0;k<27;k++)t+=u[fl[f][crl[k]]];
    if(t) for(int q=0;q<na;q++){int e=act[q]; u[fl[f][e]]-=rdiv((i128)G0[e]*t,DEN);} } }
static i64 *F_,*T_;
static void applyA(const i64*v,i64*out){ memcpy(T_,v,32*V); proj(T_); curl(T_,F_); curlT(F_,out); projT(out); for(i64 l=0;l<4*V;l++) if(!in[l]) out[l]=0; }
static i128 dot(const i64*a,const i64*b){ i128 s=0; for(i64 l=0;l<4*V;l++) s+=(i128)a[l]*b[l]; return s; }
static i64 ratio(i128 a,i128 b){ /* a/b in units 2^-30 */ if(b<=0)die("curvature"); while(a>((i128)1<<90)){a>>=1;b>>=1;} if(b<=0)die("ratio"); return (i64)((a<<30)/b); }
/* grounded Laplacian of each block, om = 0 at the centres; Gauss-Seidel in whole numbers */
static void blocksolve(const i64*r,i64*om,int sweeps){ memset(om,0,8*V);
  for(int it=0;it<sweeps;it++){ i64 ch=0;
    FORX{ i64 s=AT_; if(isc[s]||!inb[s])continue; i128 t=r[s]; int d=0;
      for(int a=0;a<4;a++){ int c=cr3(x[a]+off[a]); if(c<1){t+=om[s+str[a]];d++;} if(c>-1){t+=om[s-str[a]];d++;} }
      i64 v=rdiv(t,d); if(v!=om[s]){ch++;om[s]=v;} }
    if(!ch)break; } }


int main(int argc,char**argv){
  if(argc<4)die("usage");
  i64 B=atoll(argv[1]); int D=atoi(argv[2]); const char*nm=argv[3]; int j=nm[1]-'0'; int ty=nm[0]; 
  words(); for(int i=0,k=0;i<NE;i++) if(ccl[i]>=4&&Ex[i][4]==0) crl[k++]=i;
  if(maxlen!=11||len1!=365760||len2!=3064896) die("paths");
  for(int a=0;a<4;a++){ blo[a]=-D; bhi[a]=D+(a==0&&(ty=='c'||ty=='f'||ty=='k'))+(a==1&&ty=='k'); }
  V=1; for(int a=3;a>=0;a--){ off[a]=3*(blo[a]-1)-1; n_[a]=3*(bhi[a]-blo[a]+3); str[a]=V; V*=n_[a]; }
  in=calloc(4*V,1); isc=calloc(V,1); inb=calloc(V,1);
  { FORX{ i64 s=AT_; int ok=1,c0=1; for(int a=0;a<4;a++){int c=x[a]+off[a]; if(c<3*blo[a]-1||c>3*bhi[a]+1)ok=0; if(cr3(c))c0=0;} isc[s]=c0; inb[s]=ok; } }
  /* unlike Review 141, the links that leave the box are included, and the condition on the sum holds on the outermost faces too */
  { FORX{ i64 s=AT_; for(int a=0;a<4;a++) if(x[a]+1<n_[a]&&(inb[s]||inb[s+str[a]])) in[4*s+a]=1; } }
  int cap=4; for(int a=0;a<4;a++)cap*=bhi[a]-blo[a]+3;
  fa=malloc(sizeof(face)*cap); fl=malloc(sizeof(i64)*NE*cap);
  { int c[4]; for(c[0]=blo[0]-1;c[0]<=bhi[0]+1;c[0]++)for(c[1]=blo[1]-1;c[1]<=bhi[1]+1;c[1]++)for(c[2]=blo[2]-1;c[2]<=bhi[2]+1;c[2]++)for(c[3]=blo[3]-1;c[3]<=bhi[3]+1;c[3]++)for(int mu=0;mu<4;mu++){
      int d[4]; memcpy(d,c,sizeof d); d[mu]++; if(d[mu]>bhi[mu]+1)continue;
      int i1=1,i2=1; for(int a=0;a<4;a++){ if(c[a]<blo[a]||c[a]>bhi[a])i1=0; if(d[a]<blo[a]||d[a]>bhi[a])i2=0; }
      if(!i1&&!i2)continue;
      face*f=&fa[nf]; memcpy(f->c,c,sizeof c); f->mu=mu; f->full=1; facelinks(f,fl[nf]); nf++; } }
  i64 N4=4*V; i64*e=calloc(N4,8),*w=calloc(N4,8),*r=calloc(N4,8),*p=calloc(N4,8),*q=calloc(N4,8); F_=calloc(6*V,8); T_=calloc(N4,8); i64*lv=calloc(V,8),*tmp=calloc(V,8);
  int px[4]={0,0,0,0}; i64 ps; i64 ONE=(i64)1<<WS; int link=(ty=='i'||ty=='c');
  if(link){ px[0]=ty=='c'; for(int k=0;k<j;k++)px[1+k]=1; ps=site(px); e[4*ps]=ONE; if(lcls(px,0)!=(ty=='c'?4:0)+j)die("class"); }
  else { px[0]=ty!='s'; px[1]=ty=='k'; for(int k=0;k<j;k++)px[2+k]=1; ps=site(px); F_[6*ps]=ONE; curlT(F_,e); if("sfk"[scls(px,0,1)/3]!=ty||scls(px,0,1)%3!=j)die("class"); }
  i64*e1=malloc(8*N4); memcpy(e1,e,8*N4);
  if(link){ /* flow lambda_v on internal links that makes the current divergence free away from the centres */
    i64 t=4*ps; tmp[ps]+=e[t]; tmp[ps+str[0]]-=e[t]; blocksolve(tmp,lv,4000);
    FORX{ i64 s=AT_; if(!inb[s])continue; for(int a=0;a<4;a++) if(cr3(x[a]+off[a])<1) e1[4*s+a]-=lv[s]-lv[s+str[a]]; } }
  /* conjugate gradients */
  memcpy(r,e1,8*N4); projT(r); for(i64 l=0;l<N4;l++) if(!in[l]) r[l]=0; memcpy(p,r,8*N4); i128 rr=dot(r,r),r00=rr; int it; i64*v=w;
  for(it=0;it<400;it++){ applyA(p,q); i128 pq=dot(p,q); i64 al=ratio(rr,pq);
    for(i64 l=0;l<N4;l++) if(p[l]||q[l]){ v[l]+=(i64)(((i128)al*p[l])>>30); r[l]-=(i64)(((i128)al*q[l])>>30); }
    i128 r2=dot(r,r); if(r2<(r00>>48)) break;
    i64 be=ratio(r2,rr); rr=r2; for(i64 l=0;l<N4;l++) p[l]=r[l]+(i64)(((i128)be*p[l])>>30); }
  proj(w);
  /* back to the block condition by a gauge transformation; it changes neither the curls nor the averages */
  memset(tmp,0,8*V); { FORX{ i64 s=AT_; if(!inb[s])continue; for(int a=0;a<4;a++) if(cr3(x[a]+off[a])<1){ tmp[s]+=w[4*s+a]; tmp[s+str[a]]-=w[4*s+a]; } } }
  { i64*om=calloc(V,8); blocksolve(tmp,om,400); FORX{ i64 s=AT_; for(int a=0;a<4;a++) if(x[a]+1<n_[a]) w[4*s+a]-=om[s]-om[s+str[a]]; } free(om); }
  for(i64 l=0;l<N4;l++) w[l]=((w[l]+128)>>8)*256;      /* the witness: multiples of 2^-32 */
  /* ---- from here on nothing depends on how w was found ---- */
  curl(w,F_); i64*g=calloc(N4,8); curlT(F_,g); for(i64 l=0;l<N4;l++) g[l]-=e1[l];       /* H w - e + d lambda_v */
  i64*lam=calloc(nf,8); for(int f=0;f<nf;f++) if(fa[f].full){ i64 t=0; for(int k=0;k<27;k++)t+=g[fl[f][crl[k]]]; lam[f]=((t+128)>>8)*256; }
  i64*res=malloc(8*N4); { i128*z=malloc(16*N4); for(i64 l=0;l<N4;l++) z[l]=(i128)g[l]*DEN;
    for(int f=0;f<nf;f++) if(lam[f]) for(int q_=0;q_<na;q_++){int e_=act[q_]; z[fl[f][e_]]-=(i128)G0[e_]*lam[f];}
    for(i64 l=0;l<N4;l++) res[l]=updiv(z[l]<0?-z[l]:z[l],DEN);
    free(z); }
  for(i64 l=0;l<N4;l++) w[l]>>=8;                       /* now w and the curls are in units 2^-32, exactly; lambda too */
  for(i64 l=0;l<6*V;l++) F_[l]>>=8;
  for(int f=0;f<nf;f++) lam[f]>>=8;
  if(argc<5) die("file name");
  { FILE*o=fopen(argv[4],"wb"); if(!o)die("file"); i64 hd[16]={V,nf,n_[0],n_[1],n_[2],n_[3],off[0],off[1],off[2],off[3],ps,B,D,0,0,0}; fwrite(hd,8,16,o); fwrite(w,8,N4,o); fwrite(lam,8,nf,o);   /* the witness in units 2^-32 */
    for(int f=0;f<nf;f++){ i64 z[6]={fa[f].c[0],fa[f].c[1],fa[f].c[2],fa[f].c[3],fa[f].mu,fa[f].full}; fwrite(z,8,6,o); } fclose(o); }
  return 0; }
