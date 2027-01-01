/* Draft 4: finite flat responses for the averages of links and squares, and the sums that the proof needs.  Whole numbers only (64 and 128 bits).
   First-order effects of the background are added with their signs, everything else in absolute value, rounded up.
   usage: response B D name [file for the witness]      background angle 1/B, D blocks on each side, name = i0..i3 c0..c3 (links) s0..s2 f0..f2 k0..k2 (squares)
   The response w is only a witness: it is found by conjugate gradients in fixed point, and everything printed is computed afterwards from the integers w, lambda, lambda_v, with the exact residual. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef long long i64; typedef __int128 i128;
#define WS 40            /* w is in units of 2^-40 */
#define HS 30            /* frame angles in units of 2^-30, rounded up */
#define DEN 46656        /* 81 * 24 * 24: the weights of the paths */
static void die(const char*s){fprintf(stderr,"FAIL %s\n",s);exit(1);}
static i64 iabs(i64 x){return x<0?-x:x;}
static i64 mn(i64 a,i64 b){return a<b?a:b;}
static i64 mx(i64 a,i64 b){return a>b?a:b;}
static i64 updiv(i128 a,i128 b){ if(a<0||b<=0) die("updiv"); return (i64)((a+b-1)/b); }
static i64 rdiv(i128 a,i64 b){ return a>=0?(i64)((a+b/2)/b):-(i64)((-a+b/2)/b); }
static int rows=0;      /* number of printed values; the reader of the output compares it */
static void pr(const char*k,i128 v){ rows++; char b[64];int n=0;int neg=v<0;if(neg)v=-v;if(!v)b[n++]='0';while(v){b[n++]='0'+(int)(v%10);v/=10;}printf("%s ",k);if(neg)putchar('-');while(n)putchar(b[--n]);putchar('\n');}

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
static void applyA(const i64*v,i64*out){ memcpy(T_,v,32*V); proj(T_); curl(T_,F_); curlT(F_,out); for(i64 l=0;l<4*V;l++) if(!in[l]) out[l]=0; projT(out); }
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
  { FORX{ i64 s=AT_; int ok=1,c0=1; for(int a=0;a<4;a++){int c=x[a]+off[a]; if(c<3*blo[a]-1||c>3*bhi[a]+1)ok=0; if(cr3(c))c0=0;} isc[s]=c0; inb[s]=ok; if(ok) for(int a=0;a<4;a++) if(x[a]+off[a]+1<=3*bhi[a]+1) in[4*s+a]=1; } }
  int cap=4; for(int a=0;a<4;a++)cap*=bhi[a]-blo[a]+3;
  fa=malloc(sizeof(face)*cap); fl=malloc(sizeof(i64)*NE*cap);
  { int c[4]; for(c[0]=blo[0]-1;c[0]<=bhi[0]+1;c[0]++)for(c[1]=blo[1]-1;c[1]<=bhi[1]+1;c[1]++)for(c[2]=blo[2]-1;c[2]<=bhi[2]+1;c[2]++)for(c[3]=blo[3]-1;c[3]<=bhi[3]+1;c[3]++)for(int mu=0;mu<4;mu++){
      int d[4]; memcpy(d,c,sizeof d); d[mu]++; if(d[mu]>bhi[mu]+1)continue;
      int i1=1,i2=1; for(int a=0;a<4;a++){ if(c[a]<blo[a]||c[a]>bhi[a])i1=0; if(d[a]<blo[a]||d[a]>bhi[a])i2=0; }
      if(!i1&&!i2)continue;
      face*f=&fa[nf]; memcpy(f->c,c,sizeof c); f->mu=mu; f->full=i1&&i2; facelinks(f,fl[nf]); nf++; } }
  i64 N4=4*V; i64*e=calloc(N4,8),*w=calloc(N4,8),*r=calloc(N4,8),*p=calloc(N4,8),*q=calloc(N4,8); F_=calloc(6*V,8); T_=calloc(N4,8); i64*lv=calloc(V,8),*tmp=calloc(V,8);
  int px[4]={0,0,0,0}; i64 ps; i64 ONE=(i64)1<<WS; int link=(ty=='i'||ty=='c');
  if(link){ px[0]=ty=='c'; for(int k=0;k<j;k++)px[1+k]=1; ps=site(px); e[4*ps]=ONE; if(lcls(px,0)!=(ty=='c'?4:0)+j)die("class"); }
  else { px[0]=ty!='s'; px[1]=ty=='k'; for(int k=0;k<j;k++)px[2+k]=1; ps=site(px); F_[6*ps]=ONE; curlT(F_,e); if("sfk"[scls(px,0,1)/3]!=ty||scls(px,0,1)%3!=j)die("class"); }
  i64*e1=malloc(8*N4); memcpy(e1,e,8*N4);
  if(link){ /* flow lambda_v on internal links that makes the current divergence free away from the centres */
    i64 t=4*ps; tmp[ps]+=e[t]; tmp[ps+str[0]]-=e[t]; blocksolve(tmp,lv,4000);
    FORX{ i64 s=AT_; if(!inb[s])continue; for(int a=0;a<4;a++) if(cr3(x[a]+off[a])<1) e1[4*s+a]-=lv[s]-lv[s+str[a]]; } }
  /* conjugate gradients */
  memcpy(r,e1,8*N4); projT(r); memcpy(p,r,8*N4); i128 rr=dot(r,r),r00=rr; int it; i64*v=w;
  for(it=0;it<400;it++){ applyA(p,q); i128 pq=dot(p,q); i64 al=ratio(rr,pq);
    for(i64 l=0;l<N4;l++) if(p[l]||q[l]){ v[l]+=(i64)(((i128)al*p[l])>>30); r[l]-=(i64)(((i128)al*q[l])>>30); }
    i128 r2=dot(r,r); if(r2<(r00>>54)||(it>60&&r2>rr&&rr<(r00>>44))) break;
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
  signed char*lc=malloc(N4),*sc=malloc(6*V); { FORX{ i64 s=AT_; int c[4]; for(int a=0;a<4;a++)c[a]=x[a]+off[a]; for(int a=0;a<4;a++)lc[4*s+a]=lcls(c,a); for(int k=0;k<6;k++)sc[6*s+k]=scls(c,PA[k],PB[k]); } }
  const i128 HU=(i128)1<<HS;
  if(argc>4){ FILE*o=fopen(argv[4],"wb"); if(!o)die("file"); i64 hd[16]={V,nf,n_[0],n_[1],n_[2],n_[3],off[0],off[1],off[2],off[3],ps,B,D,0,0,0}; fwrite(hd,8,16,o); fwrite(w,8,N4,o); fwrite(lam,8,nf,o);   /* the witness in units 2^-32 */
    for(int f=0;f<nf;f++){ i64 z[6]={fa[f].c[0],fa[f].c[1],fa[f].c[2],fa[f].c[3],fa[f].mu,fa[f].full}; fwrite(z,8,6,o); } fclose(o); }
  /* incidence of links and faces with a nonzero multiplier */
  int*cn=calloc(N4+1,4); for(int f=0;f<nf;f++) if(lam[f]) for(int u=0;u<na;u++) cn[fl[f][act[u]]+1]++;
  for(i64 l=0;l<N4;l++) cn[l+1]+=cn[l];
  int*inf_=malloc(4*(i64)(cn[N4]+1)); short*ine=malloc(2*(i64)(cn[N4]+1)); { int*at=malloc(4*N4); memcpy(at,cn,4*N4); for(int f=0;f<nf;f++) if(lam[f]) for(int u=0;u<na;u++){ i64 l=fl[f][act[u]]; inf_[at[l]]=f; ine[at[l]++]=act[u]; } free(at); }
  static i64 KQ[NE][NE],KQe; for(int i=0;i<NE;i++)for(int m=0;m<NE;m++) KQ[i][m]=rdiv(((i128)KS[i][m]*DEN-(i128)G0[i]*G0[m])*((i64)1<<20)/DEN,DEN);   /* K in units 2^-20, error below 1 unit */
  KQe=1;
  /* the grounded block: a bound of |K|, K = (B*B)^-1 B*, in units 2^-24 */
  static i64 GR[81][81],SS[81],KB[81][81][4]; { /* green function in units 2^-40 by Gauss-Seidel, error from the exact residual and a supersolution */
    int vc[81][4],nb[81][4][2]; for(int i=0;i<81;i++){int u=i; for(int a=3;a>=0;a--){vc[i][a]=u%3-1;u/=3;}} int p3[4]={27,9,3,1};
    for(int i=0;i<81;i++)for(int a=0;a<4;a++){ nb[i][a][0]=vc[i][a]>-1?i-p3[a]:-1; nb[i][a][1]=vc[i][a]<1?i+p3[a]:-1; }
    i64 mr=0; for(int u=0;u<=81;u++){ if(u==40)continue; i64 g_[81]={0}; i64 sc_=u==81?((i64)1<<20):((i64)1<<40);
      for(int k=0;k<20000;k++){ i64 ch=0; for(int i=0;i<81;i++){ if(i==40)continue; i128 t=(u==81||u==i)?sc_:0; int d=0; for(int a=0;a<4;a++)for(int z=0;z<2;z++) if(nb[i][a][z]>=0){t+=g_[nb[i][a][z]];d++;} i64 v_=rdiv(t,d); if(v_!=g_[i]){g_[i]=v_;ch=1;} } if(!ch)break; }
      if(u==81){ for(int i=0;i<81;i++) g_[i]+=g_[i]/1000+(i!=40); for(int i=0;i<81;i++){ if(i==40)continue; i64 t=0; for(int a=0;a<4;a++)for(int z=0;z<2;z++) if(nb[i][a][z]>=0) t+=g_[i]-g_[nb[i][a][z]]; if(t<((i64)1<<20))die("supersolution"); SS[i]=g_[i]; } }
      else for(int i=0;i<81;i++){ if(i==40)continue; i64 t=u==i?sc_:0; for(int a=0;a<4;a++)for(int z=0;z<2;z++) if(nb[i][a][z]>=0) t-=g_[i]-g_[nb[i][a][z]]; mr=mx(mr,iabs(t)); GR[i][u]=g_[i]; } }
    for(int i=0;i<81;i++)for(int v_=0;v_<81;v_++)for(int a=0;a<4;a++){ KB[i][v_][a]=0; if(nb[v_][a][1]<0||i==40)continue; i64 er=2*updiv((i128)mr*SS[i],(i128)1<<20)+2; KB[i][v_][a]=updiv(iabs(GR[i][v_]-GR[i][nb[v_][a][1]])+er,(i64)1<<16); } }
  i64 smax=0; for(int i=0;i<81;i++) smax=mx(smax,SS[i]);
  static const i64 EST_M[8]={30,30,36,45,50,80,110,140}, EST_N[9]={50,48,50,65,68,74,85,88,92};
  static const i64 sg_[8]={44,40,43,47,74,98,125,150}; static const i64 sp=118; static const int sn[4]={1,1,-1,-1};
  int xc[4]={ty=='c'||ty=='f'||ty=='k'||ty=='s',ty=='k'||ty=='s',0,0};        /* centre of the frames */
  i64*h=malloc(8*N4),*acc=calloc(N4,8),*aw2=malloc(8*N4); i64*cutof=malloc(8*6*V);
  {
    { FORX{ i64 s=AT_; for(int a=0;a<4;a++){ i64 d[4],t=0,a2=0;
          for(int k=0;k<4;k++){d[k]=iabs(x[k]+off[k]-xc[k]); if(k==a) d[k]=mx(d[k],iabs(x[k]+1+off[k]-xc[k]));}
          for(int k=0;k<4;k++){ if(k!=a)t+=d[k]; for(int m=0;m<k;m++)a2+=d[k]*d[m]; }
          i64 de=2*B*B-a2*a2; if(de<=0)die("frames");  /* h = t/(2B) * 1001/1000 / (1 - a2^2/(2B^2)) */
          h[4*s+a]=updiv(((i128)t*1001*2*B*B)<<HS,(i128)2*B*1000*de); } } }
    i128 A[8]={0},p1=0,p2_=0,pc=0,pm=0,pt=0,pg=0; i128 T1[8][8]={{0}},T2[8][9]={{0}},SW[9]={0},SF[9]={0};
    i64 th=updiv(HU,B);
    /* squares: choice of the cut, second-order terms, curvature */
    { FORX{ i64 s=AT_; for(int k=0;k<6;k++){ int a=PA[k],b=PB[k]; cutof[6*s+k]=-1; if(x[a]+1>=n_[a]||x[b]+1>=n_[b])continue;
        i64 L[4]={4*s+a,4*(s+str[a])+b,4*(s+str[b])+a,4*s+b}; i64 Wa[4],H[4]; int C[4]; i64 any=0;
        for(int i=0;i<4;i++){Wa[i]=iabs(w[L[i]]);H[i]=h[L[i]];C[i]=lc[L[i]];any|=Wa[i];}
        if(!any)continue;
        i64 F=iabs(F_[6*s+k]); int cp=sc[6*s+k]; i128 bc=-1; i64 bk[4]={0}; int bo[4]={0},bcut=0;
        for(int cut=0;cut<4;cut++){ int o[4]; i64 pos[4],ac=0; for(int i=0;i<4;i++)o[i]=(i+cut)%4;
          for(int i=0;i<4;i++){pos[i]=ac+H[o[i]];ac+=2*H[o[i]];}
          for(int m=0;m<4;m++){ i64 kk[4]; i128 co=0,qq=0;
            for(int i=0;i<4;i++){ kk[i]=iabs(pos[i]-pos[m]); qq+=(i128)Wa[o[i]]*kk[i]; co+=(i128)F*kk[i]*EST_M[C[o[i]]]; }
            co+=qq*EST_N[cp]; for(int q_=0;q_<4;q_++){ i64 t=0; for(int i=0;i<4;i++) if(i!=q_) t+=(i>q_?1:-1)*sn[o[i]]*w[L[o[i]]]; co+=(i128)th*iabs(t)*EST_M[C[o[q_]]]; }
            if(bc<0||co<bc){bc=co;bcut=cut;for(int i=0;i<4;i++){bo[i]=o[i];bk[i]=kk[i];}} } }
        cutof[6*s+k]=bcut;
        /* second order: F k_i^2/2 + sum_k k_k^2/2 |w_k| + k_i sum_k k_k |w_k| + th^2/2 (F + 4 th..) + 2 th k_max sum |w|, all times 1 + k_max */
        i128 a1=0,a2=0; i64 km=0,sw=0; for(int i=0;i<4;i++){ a1+=(i128)bk[i]*Wa[bo[i]]; a2+=(((i128)bk[i]*bk[i]+1)>>1)*Wa[bo[i]]; km=mx(km,bk[i]); sw+=Wa[bo[i]]; }
        for(int i=0;i<4;i++){ i128 t=((((i128)F*bk[i])>>1)*bk[i]+a2+(i128)bk[i]*a1)>>HS; t+=((((((i128)th*th+HU-1)>>HS)*(F+sw))+1)>>1)+((((i128)2*th*km+HU-1)>>HS)*sw)+8; t+=((3*t*km+HU-1)>>HS)+1; A[C[bo[i]]]+=t; pt+=t;
          i64 cu=0; for(int m=0;m<4;m++) if(m!=i) cu+=(m>i?1:-1)*sn[bo[m]]*w[L[bo[m]]]; A[C[bo[i]]]+=(i128)th*iabs(cu); pc+=(i128)th*iabs(cu); } } } }
    /* first order with signs: the coefficient of (u_m x m_l).n for every pair of links */
    { FORX{ i64 s=AT_; for(int a=0;a<4;a++){ i64 l=4*s+a; if(x[a]+1>=n_[a])continue; int nt=0; static i64 tl[8000]; static i64 vl[8000];
        for(int b=0;b<4;b++) if(b!=a) for(int sh=0;sh<2;sh++){ if(sh&&x[b]==0)continue; if(!sh&&x[b]+1>=n_[b])continue; i64 s0=s-sh*str[b]; int A_=mn(a,b),B_=mx(a,b); int k=A_==0?B_-1:A_+B_; i64 cu=cutof[6*s0+k]; if(cu<0)continue;
            i64 L[4]={4*s0+A_,4*(s0+str[A_])+B_,4*(s0+str[B_])+A_,4*s0+B_}; i64 F=F_[6*s0+k]; int o[4],q_=0; for(int i=0;i<4;i++){o[i]=(i+cu)%4; if(L[o[i]]==l)q_=i;}
            for(int m=0;m<4;m++){ /* 2 sigma_im s_m: 2 if m before i, 1 if m = i */
              i64 v_=sn[o[q_]]*sn[o[m]]*((m<q_?2:m==q_?1:0)*F); for(int i=0;i<4;i++) v_-=sn[o[q_]]*sn[o[i]]*sn[o[m]]*(m<i?2:m==i?1:0)*w[L[o[i]]];
              tl[nt]=L[o[m]]; vl[nt++]=v_; } }
        i128 er=0; i128 su=0; int cl=lc[l];
        for(int t=0;t<nt;t++) acc[tl[t]]+=vl[t]*((i64)1<<20);
        for(int z=cn[l];z<cn[l+1];z++){ int f=inf_[z]; const i64*kq=KQ[ine[z]],*fz=fl[f]; i64 la=lam[f]; for(int u=0;u<na;u++){int m=act[u]; acc[fz[m]]-=la*kq[m];} er+=iabs(la); }
        for(int t=0;t<nt;t++){ i64 v_=acc[tl[t]]; if(v_){ su+=(i128)iabs(v_)*h[tl[t]]; acc[tl[t]]=0; } }
        for(int z=cn[l];z<cn[l+1];z++){ const i64*fz=fl[inf_[z]]; for(int u=0;u<na;u++){ i64 m=fz[act[u]],v_=acc[m]; if(v_){ su+=(i128)iabs(v_)*h[m]; acc[m]=0; } } }
        if(er){ i64 hs=0; for(int z=cn[l];z<cn[l+1];z++){ const i64*fz=fl[inf_[z]]; i64 t=0; for(int u=0;u<na;u++)t=mx(t,h[fz[act[u]]]); hs=mx(hs,t); } su+=er*hs*na*KQe; }
        if(su){ i128 t=(su>>20)+1; A[cl]+=t; p1+=t; } } } }
    /* words */
    i64 mu; { /* |mu_U| <= (54 th + 99 th D + 24 th D^2)/(1 - 3 (1057/54) D^2), D = 101/(100 B); units 2^-30, up */
      i128 b=B; i128 nu=(i128)540000*b*b+(i128)9900*101*b+(i128)24*101*101; i128 de=(i128)10000*54*b*b-(i128)3*1057*101*101; mu=updiv((nu*54)<<HS,de*b); }
    i64*kf=malloc(8*nf),*t2f=malloc(8*nf),*vf=calloc(nf,8); i128 LAM=0,LAMk=0,VS=0,VS1=0,VS2=0,Wc[8]={0},RS[8]={0};
    for(int f=0;f<nf;f++){ i64*l=fl[f]; int any=lam[f]!=0; for(int u=0;u<na;u++) if(w[l[act[u]]])any=1;
      kf[f]=-1; if(!any)continue;
      /* t = twice the largest sum of h along a path of the face */
      i64 best_=0; { static i64 S1[81],S2_[81]; for(int side=0;side<2;side++){ i64*S=side?S2_:S1; for(int i=0;i<81;i++)S[i]=0; for(int sh=1;sh<=4;sh++)for(int i=0;i<81;i++){ int c[4],u=i,n=0; for(int a=3;a>=0;a--){c[a]=u%3-1;u/=3;n+=c[a]!=0;} if(n!=sh)continue; static const int p3[4]={27,9,3,1}; i64 b=0; for(int a=0;a<4;a++) if(c[a]){ int o=i-c[a]*p3[a]; int lo[4]; memcpy(lo,c,sizeof lo); if(c[a]>0)lo[a]-=1; int id=Eidx[lo[0]+1+3*side][lo[1]+1][lo[2]+1][lo[3]+1][a]; if(id<0)die("dp"); b=mx(b,S[o]+h[l[id]]); } S[i]=b; } }
        for(int i=0;i<81;i++){ int c[4],u=i; for(int a=3;a>=0;a--){c[a]=u%3-1;u/=3;} i64 t=S1[i]+S2_[i]; for(int m=0;m<3;m++) t+=h[l[Eidx[c[0]+m+1][c[1]+1][c[2]+1][c[3]+1][0]]]; best_=mx(best_,t); } }
      i64 t=2*best_; if(t>((i64)1<<(HS-1)))die("t");
      i64 t2=updiv((i128)t*t,HU); kf[f]=t+t2; t2f[f]=t2; LAM+=iabs(lam[f]); LAMk+=(i128)iabs(lam[f])*kf[f];
      i128 eta=(i128)(iabs(Gf(w,f))+1)<<HS; i128 e2=0; for(int u=0;u<na;u++) e2+=(i128)MM[act[u]]*iabs(w[l[act[u]]]); eta+=updiv(e2,DEN)*(i128)t2; VS2+=updiv(e2,DEN)*(i128)t2;
      static i128 z[NE]; for(int u=0;u<na;u++)z[act[u]]=0; i64 sw=0,hm=0; for(int v_=0;v_<na;v_++){ int i=act[v_]; i64 wi=w[l[i]]; if(!wi)continue; sw+=iabs(wi); const i64*kq=KQ[i]; for(int u=0;u<na;u++){int m=act[u]; z[m]+=(i128)wi*kq[m];} }
      i128 e1_=0; for(int u=0;u<na;u++){ int m=act[u]; e1_+=(z[m]<0?-z[m]:z[m])*h[l[m]]; hm=mx(hm,h[l[m]]); } e1_+=(i128)sw*hm*na*KQe; e1_=(e1_>>20)+1; VS1+=e1_; eta+=e1_;
      vf[f]=updiv((eta>>HS)*101+101,100); VS+=vf[f]; }
    /* gauge multiplier of the block conditions; violation of the block condition by the carried field and its repair */
    i128 VI=0; i64 dvm=0; i64*S=calloc(V,8),*om=calloc(V,8);
    { for(int sh=1;sh<=4;sh++){ FORX{ i64 s=AT_; if(!inb[s])continue; int c[4],n=0; for(int a=0;a<4;a++){c[a]=cr3(x[a]+off[a]);n+=c[a]!=0;} if(n!=sh)continue;
          i64 b=0; for(int a=0;a<4;a++) if(c[a]){ i64 o=c[a]>0?s-str[a]:s+str[a]; i64 li=4*(c[a]>0?o:s)+a; b=mx(b,S[o]+h[li]); } S[s]=b; } }
      FORX{ i64 s=AT_; if(!inb[s])continue; i64 dv=0;
        for(int a=0;a<4;a++){ int c=cr3(x[a]+off[a]); if(c>-1) dv-=w[4*(s-str[a])+a];
          if(c<1){ dv+=w[4*s+a]; i64 l=4*s+a,o=s+str[a]; i64 kb=2*mx(S[s]+h[l],S[o])+h[l]; i64 fl_=iabs(lv[s]-lv[o]); fl_=(fl_+255)>>8; i128 z=(i128)fl_*kb; A[(int)lc[l]]+=z; pg+=z; VI+=(i128)iabs(w[l])*kb; } }
        if(!isc[s]){ dvm=mx(dvm,iabs(dv)); } }
      /* |omega| <= a + q/(1-q) max a on every block, a = |K| violation + (flat divergence) */
      i64 q_=0; for(int i=0;i<81;i++){ i128 t=0; for(int v_=0;v_<81;v_++)for(int a=0;a<4;a++)t+=KB[i][v_][a]; q_=mx(q_,updiv(t*2*250*3*(((i128)1)<<6),(i128)249*2*B)); }   /* units 2^-30 */
      if(q_>=((i64)1<<29))die("block frames"); 
      i64 dc=updiv((i128)smax*dvm,(i128)1<<20)+1;
      { FORX{ int ok=1; for(int a=0;a<4;a++) if(cr3(x[a]+off[a]))ok=0; i64 s=AT_; if(!ok||!inb[s])continue; i64 vi[81][4],si[81],a_[81],ma=0;
        for(int i=0;i<81;i++){ int u=i; si[i]=s; for(int a=3;a>=0;a--){si[i]+=(u%3-1)*str[a];u/=3;} }
        int any=0; for(int i=0;i<81;i++)for(int a=0;a<4;a++){ vi[i][a]=0; { static const int d3[4]={27,9,3,1}; if(i/d3[a]%3==2)continue; } i64 l=4*si[i]+a,o=si[i]+str[a]; i64 kb=2*mx(S[si[i]]+h[l],S[o])+h[l]; if(w[l]){vi[i][a]=updiv((i128)iabs(w[l])*kb,HU);any=1;} }
        if(!any)continue;
        for(int i=0;i<81;i++){ i128 t=0; if(i!=40) for(int v_=0;v_<81;v_++)for(int a=0;a<4;a++) t+=(i128)KB[i][v_][a]*vi[v_][a]; a_[i]=i==40?0:updiv(t,(i64)1<<24)+dc; ma=mx(ma,a_[i]); }
        for(int i=0;i<81;i++) if(i!=40) om[si[i]]=a_[i]+updiv((i128)ma*q_,HU-q_); } } }
    free(S);
    { FORX{ i64 s=AT_; for(int a=0;a<4;a++){ i64 l=4*s+a; aw2[l]=iabs(w[l]); if(x[a]+1<n_[a]) aw2[l]+=om[s]+om[s+str[a]]; } } }
    for(int f=0;f<nf;f++) if(vf[f]) for(int k=0;k<27;k++) aw2[fl[f][crl[k]]]+=vf[f];
    free(om);
    /* ---- sums for the nonlinear terms, with |w| + repairs ---- */
    { FORX{ i64 s=AT_; for(int k=0;k<6;k++){ int a=PA[k],b=PB[k]; if(x[a]+1>=n_[a]||x[b]+1>=n_[b])continue;
        i64 L[4]={4*s+a,4*(s+str[a])+b,4*(s+str[b])+a,4*s+b}; i64 Wb[4],H[4],ex=0; int C[4]; for(int i=0;i<4;i++){Wb[i]=aw2[L[i]];H[i]=h[L[i]];C[i]=lc[L[i]];ex+=Wb[i]-iabs(w[L[i]]);}
        if(!(Wb[0]|Wb[1]|Wb[2]|Wb[3]))continue;
        int cp=sc[6*s+k]; i64 F=iabs(F_[6*s+k])+ex; i128 bcT=-1; i64 bqT=0,qworst=0; int boT[4]={0};
        for(int cut=0;cut<4;cut++){ int o[4]; i64 pos[4],ac=0,qmin=-1; for(int i=0;i<4;i++)o[i]=(i+cut)%4;
          for(int i=0;i<4;i++){pos[i]=ac+H[o[i]];ac+=2*H[o[i]];}
          for(int m=0;m<4;m++){ i128 qq=0; for(int i=0;i<4;i++) qq+=(i128)iabs(w[L[o[i]]])*iabs(pos[i]-pos[m]); i64 qi=updiv(qq,HU); if(qmin<0||qi<qmin)qmin=qi; } qworst=mx(qworst,qmin);
          i128 ct=(i128)(F+qmin)*(sg_[C[o[0]]]*sg_[C[o[1]]]+sg_[C[o[2]]]*sg_[C[o[3]]]);
          ct+=(i128)sp*((i128)Wb[o[0]]*sg_[C[o[1]]]+(i128)Wb[o[1]]*sg_[C[o[0]]]+(i128)Wb[o[2]]*sg_[C[o[3]]]+(i128)Wb[o[3]]*sg_[C[o[2]]]);
          if(bcT<0||ct<bcT){bcT=ct;bqT=qmin;memcpy(boT,o,sizeof o);} }
        i64 FT=F+bqT;
        for(int i=0;i<4;i+=2){ int u=C[boT[i]],v_=C[boT[i+1]]; T1[mn(u,v_)][mx(u,v_)]+=FT; T2[v_][cp]+=Wb[boT[i]]; T2[u][cp]+=Wb[boT[i+1]]; }
        SW[cp]+=Wb[0]+Wb[1]+Wb[2]+Wb[3]; SF[cp]+=F+qworst; } } }
    i128 E1[8]={0},E1s[8]={0},E1k[8]={0},TR[8][8]={{0}},MW=0; i64 tmax=0;
    for(int f=0;f<nf;f++){ if(kf[f]<0)continue; i64*l=fl[f]; i64 kap=kf[f]; tmax=mx(tmax,kap); { i128 e2=0; for(int u=0;u<na;u++) e2+=(i128)MM[act[u]]*aw2[l[act[u]]]; MW+=updiv(e2,DEN); }
      for(int u=0;u<na;u++){ int i=act[u]; i128 y1=0,ys=0,y0=0; const i64*p2=P2[i],*ks=KS[i]; int c=ccl[i];
        for(int v_=0;v_<na;v_++){int m=act[v_]; i64 a_=aw2[l[m]]; if(a_){ y1+=(i128)p2[m]*a_; ys+=(i128)ks[m]*w[l[m]]; y0+=(i128)iabs(ks[m])*(a_-iabs(w[l[m]])); } }
        i64 Y1=updiv(y1,DEN),Ys=updiv(ys<0?-ys:ys,DEN); E1[c]+=Y1; E1s[c]+=Ys+updiv(y0,DEN); E1k[c]+=(i128)Y1*kap;
        i128 z=(i128)mu*(Ys+updiv((i128)Y1*kap,HU)); A[c]+=z; pm+=z;
        i64 a_=aw2[l[i]]; if(a_) for(int c1=0;c1<8;c1++)for(int c2=0;c2<8;c2++) TR[c1][c2]+=(i128)P3[64*i+8*c1+c2]*a_;
        if(lam[f]){ i128 t=(i128)iabs(lam[f])*updiv((i128)MM[i]*t2f[f],DEN); A[c]+=t; p2_+=t; } } }
    for(i64 l=0;l<N4;l++){ Wc[(int)lc[l]]+=aw2[l]; i64 z=(res[l]+255)>>8; RS[(int)lc[l]]+=z; A[(int)lc[l]]+=(i128)z<<HS; }
    if(!link){ /* frames around the observed square itself: each of its four corners as the reading point */
      i64 L[4]={4*ps,4*(ps+str[0])+1,4*(ps+str[1]),4*ps+1}; i64 bk[4]={0};
      for(int cut=0;cut<4;cut++){ i64 pos[4],ac=0; int o[4]; for(int i=0;i<4;i++){o[i]=(i+cut)%4;pos[i]=ac+h[L[o[i]]];ac+=2*h[L[o[i]]];}
        i128 bo=-1; i64 kb[4]={0}; for(int m=0;m<4;m++){ i128 co=0; for(int i=0;i<4;i++)co+=(i128)iabs(pos[i]-pos[m])*EST_M[(int)lc[L[o[i]]]]; if(bo<0||co<bo){bo=co;for(int i=0;i<4;i++)kb[o[i]]=iabs(pos[i]-pos[m]);} }
        for(int i=0;i<4;i++)bk[i]=mx(bk[i],kb[i]); }
      for(int i=0;i<4;i++) A[(int)lc[L[i]]]+=(i128)bk[i]<<32; }
    { i128 rs=0,s0_=0,s1_=0; for(int c=0;c<8;c++)rs+=RS[c]; for(i64 l=0;l<N4;l++){s0_+=iabs(w[l]);s1_+=aw2[l];} printf("NAME %s B %lld D %d centre %d %d %d %d steps %d\n",nm,B,D,xc[0],xc[1],xc[2],xc[3],it);
      pr("NORM",s0_); pr("NORM2",s1_); pr("RESIDUAL",rs); pr("PARTS first",p1); pr("PARTS second",pt); pr("PARTS curvature",pc); pr("PARTS multiplier",pm); pr("PARTS means",p2_); pr("PARTS gauge",pg); pr("PARTS vfirst",VS1); pr("PARTS vsecond",VS2); pr("PARTS block",VI); }
    { char k_[32]; pr("MU",mu);
      for(int c=0;c<8;c++){sprintf(k_,"A %d",c);pr(k_,A[c]);}
      pr("VS",VS); pr("MW",MW); pr("TMAX",tmax); pr("LAM",LAM); pr("LAMk",LAMk);
      for(int c=0;c<8;c++){sprintf(k_,"W %d",c);pr(k_,Wc[c]);}
      for(int c=0;c<8;c++){sprintf(k_,"E1 %d",c);pr(k_,E1[c]);sprintf(k_,"E1s %d",c);pr(k_,E1s[c]);sprintf(k_,"E1k %d",c);pr(k_,E1k[c]);}
      for(int c=0;c<9;c++){sprintf(k_,"SW %d",c);pr(k_,SW[c]);sprintf(k_,"SF %d",c);pr(k_,SF[c]);}
      for(int c=0;c<8;c++)for(int d=c;d<8;d++) if(T1[c][d]){sprintf(k_,"T1 %d %d",c,d);pr(k_,T1[c][d]);}
      for(int c=0;c<8;c++)for(int d=0;d<9;d++) if(T2[c][d]){sprintf(k_,"T2 %d %d",c,d);pr(k_,T2[c][d]);}
      for(int c=0;c<8;c++)for(int d=0;d<8;d++) if(TR[c][d]){sprintf(k_,"TR %d %d",c,d);pr(k_,TR[c][d]);}
      printf("END %d\n",rows); }
    free(kf); free(t2f); free(vf);
  }
  return 0; }
