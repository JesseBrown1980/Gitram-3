/* Draft 8, first program for the sums over a witness.  Whole numbers only.
   usage: sums145 name FILE        (FILE from witness145)
   The witness is a scalar field w on the links of a box of blocks, and numbers lambda on faces, both in units 2^-32.  Everything printed is computed from these whole numbers; the remainder of
       curl^T curl w = e - d(flow) + G^T lambda + rest
   is exact.  Squares are read from one fixed corner, which is not invariant under reflections; so WAY, TURNW and TURNB are given for all 16 orientations: bit a says that the corner is at the upper end in the direction a.
   Kinds of links 0..7 = i0..i3, c0..c3; kinds of squares 0..8 = s0..s2, f0..f2, k0..k2.  Units of all sums 2^-32, rounded up. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef long long i64; typedef __int128 i128;
#define DEN 46656
static void die(const char*s){ fprintf(stderr,"FAIL %s\n",s); exit(1); }
static i64 iabs(i64 x){ return x<0?-x:x; }
static i64 up(i128 a,i64 b){ if(a<0) die("sign"); return (i64)((a+b-1)/b); }
static int rem3(int v){ int r=((v%3)+3)%3; return r==2?-1:r; }                     /* -1, 0, 1: place in the block */
static int block(int v){ return (v-rem3(v))/3; }
static int link_kind(const int*x,int a){ int k=rem3(x[a])==1?4:0; for(int j=0;j<4;j++) if(j!=a&&rem3(x[j])) k++; return k; }
static int square_kind(const int*x,int a,int b){ int k=3*((rem3(x[a])==1)+(rem3(x[b])==1)); for(int j=0;j<4;j++) if(j!=a&&j!=b&&rem3(x[j])) k++; return k; }
static void row(const char*n,const i128*v,int k){ printf("%s",n); for(int i=0;i<k;i++){ char b[48]; int m=0; i128 t=v[i]; if(t<0) die("negative"); if(!t) b[m++]='0'; while(t){ b[m++]='0'+(int)(t%10); t/=10; } putchar(' '); while(m) putchar(b[--m]); } putchar('\n'); }

/* the paths of a face in direction 0: signed mean visits G0, and together[i][k] = sum over the paths through link i of the number of their links of kind k; over DEN */
static i64 G0[6][3][3][3][4],together[6][3][3][3][4][8];
static void paths(void){ static const int P[24][4]={{0,1,2,3},{0,1,3,2},{0,2,1,3},{0,2,3,1},{0,3,1,2},{0,3,2,1},{1,0,2,3},{1,0,3,2},{1,2,0,3},{1,2,3,0},{1,3,0,2},{1,3,2,0},{2,0,1,3},{2,0,3,1},{2,1,0,3},{2,1,3,0},{2,3,0,1},{2,3,1,0},{3,0,1,2},{3,0,2,1},{3,1,0,2},{3,1,2,0},{3,2,0,1},{3,2,1,0}};
  i64 tot=0,len=0,len2=0;
  for(int d=0;d<81;d++) for(int p=0;p<24;p++) for(int q=0;q<24;q++){ int z[4]={d%3-1,d/3%3-1,d/9%3-1,d/27-1}; int x[4]={0,0,0,0},L[11][5],s[11],n=0;
    for(int t=0;t<11;t++){ int a=t<4?P[p][t]:t<7?0:P[q][10-t]; int m=t<4?z[a]:t<7?1:-z[a]; if(!m) continue;
      int lo[5]={x[0],x[1],x[2],x[3],a}; if(m<0) lo[a]--;
      x[a]+=m;
      if(n&&!memcmp(L[n-1],lo,sizeof lo)&&s[n-1]==-m) n--; else { memcpy(L[n],lo,sizeof lo); s[n++]=m; } }
    if(x[0]!=3||x[1]||x[2]||x[3]) die("end of a path");
    int cnt[8]={0}; for(int i=0;i<n;i++) cnt[link_kind(L[i],L[i][4])]++;
    for(int i=0;i<n;i++){ int*l=L[i]; G0[l[0]+1][l[1]+1][l[2]+1][l[3]+1][l[4]]+=s[i]; for(int k=0;k<8;k++) together[l[0]+1][l[1]+1][l[2]+1][l[3]+1][l[4]][k]+=cnt[k]; }
    tot++; len+=n; len2+=n*n; }
  if(tot!=DEN||len!=365760||len2!=3064896) die("paths"); }

static int n_[4],off[4]; static i64 str[4],V;
static i64 site(const int*c){ i64 s=0; for(int a=0;a<4;a++){ int i=c[a]-off[a]; if(i<0||i>=n_[a]) return -1; s+=i*str[a]; } return s; }
static i64*w,*F; static const int PA[6]={0,0,0,1,1,2},PB[6]={1,2,3,2,3,3};
#define SITES int i_[4],c[4]; for(i_[0]=0;i_[0]<n_[0];i_[0]++)for(i_[1]=0;i_[1]<n_[1];i_[1]++)for(i_[2]=0;i_[2]<n_[2];i_[2]++)for(i_[3]=0;i_[3]<n_[3];i_[3]++)
#define HERE i64 s=0; for(int a_=0;a_<4;a_++){ s+=i_[a_]*str[a_]; c[a_]=i_[a_]+off[a_]; }

int main(int argc,char**argv){
  if(argc<3) die("usage"); const char*nm=argv[1]; int ty=nm[0],j=nm[1]-'0',link=ty=='i'||ty=='c';
  paths();
  FILE*o=fopen(argv[2],"rb"); i64 hd[16]; if(!o||fread(hd,8,16,o)!=16) die("file");
  V=hd[0]; i64 nf=hd[1]; for(int a=0;a<4;a++){ n_[a]=(int)hd[2+a]; off[a]=(int)hd[6+a]; }
  { i64 t=1; for(int a=3;a>=0;a--){ str[a]=t; t*=n_[a]; } if(t!=V) die("size"); }
  w=malloc(32*V); i64*lam=malloc(8*nf); int (*fa)[6]=malloc(sizeof(int)*6*nf);
  if(fread(w,8,4*V,o)!=(size_t)(4*V)||fread(lam,8,nf,o)!=(size_t)nf) die("witness");
  for(i64 f=0;f<nf;f++){ i64 z[6]; if(fread(z,8,6,o)!=6) die("faces"); for(int k=0;k<6;k++) fa[f][k]=(int)z[k]; } fclose(o);
  /* the observed link or square */
  int p0[4]={ty!='i'&&ty!='s',ty=='k',0,0}; for(int k=0;k<j;k++) p0[(link?1:2)+k]=1;
  if(link?link_kind(p0,0)!=(ty=='c')*4+j:square_kind(p0,0,1)!=(ty=='s'?0:ty=='f'?3:6)+j) die("kind");
  i64 s0=site(p0); const i64 ONE=(i64)1<<32;
  /* w vanishes on a rim of two sites, so that no square is lost */
  { SITES{ HERE int rim=0; for(int a=0;a<4;a++) if(i_[a]<2||i_[a]>=n_[a]-3) rim=1; if(rim) for(int a=0;a<4;a++) if(w[4*s+a]) die("rim"); } }
  F=calloc(6*V,8); i64*g=calloc(4*V,8);
  { SITES{ HERE for(int k=0;k<6;k++){ int a=PA[k],b=PB[k]; if(i_[a]+1>=n_[a]||i_[b]+1>=n_[b]) continue; F[6*s+k]=w[4*s+a]+w[4*(s+str[a])+b]-w[4*(s+str[b])+a]-w[4*s+b]; } } }
  if(!link) F[6*s0]-=ONE;                                              /* curl^T(curl w - delta) = curl^T curl w - e */
  { SITES{ HERE for(int k=0;k<6;k++){ i64 f=F[6*s+k]; if(!f) continue; int a=PA[k],b=PB[k]; g[4*s+a]+=f; g[4*(s+str[a])+b]+=f; g[4*(s+str[b])+a]-=f; g[4*s+b]-=f; } } }
  if(!link) F[6*s0]+=ONE; else {
    g[4*s0]-=ONE;
    /* the flow: on the internal links of the one or two blocks at e, so that e - d(flow) has no divergence at sites that are not centres; found by relaxation in units 2^-44 */
    i64*fl=calloc(V,8),*in=calloc(V,8); int lo[4],hi[4]; for(int a=0;a<4;a++){ lo[a]=3*block(p0[a])-1; hi[a]=lo[a]+2; } hi[0]+=3*(ty=='c');
    in[s0]+=(i64)1<<44; in[s0+str[0]]-=(i64)1<<44;
    for(int it=0;it<40000;it++){ int ch=0; for(int x0=lo[0];x0<=hi[0];x0++)for(int x1=lo[1];x1<=hi[1];x1++)for(int x2=lo[2];x2<=hi[2];x2++)for(int x3=lo[3];x3<=hi[3];x3++){ int x[4]={x0,x1,x2,x3}; if(!rem3(x0)&&!rem3(x1)&&!rem3(x2)&&!rem3(x3)) continue; i64 s=site(x); i128 t=in[s]; int d=0;
        for(int a=0;a<4;a++){ if(rem3(x[a])<1){ t+=fl[s+str[a]]; d++; } if(rem3(x[a])>-1){ t+=fl[s-str[a]]; d++; } }
        i64 v=(i64)(t>=0?(t+d/2)/d:-((-t+d/2)/d)); if(v!=fl[s]){ fl[s]=v; ch=1; } } if(!ch) break; }
    { SITES{ HERE for(int a=0;a<4;a++) if(rem3(c[a])<1&&i_[a]+1<n_[a]&&(fl[s]||fl[s+str[a]])) g[4*s+a]+=(fl[s]>>12)-(fl[s+str[a]]>>12); } }
    free(fl); free(in); }
  /* remainder */
  i128 RES[8]={0}; { i128*z=malloc(16*4*V); for(i64 l=0;l<4*V;l++) z[l]=(i128)g[l]*DEN;
    for(i64 f=0;f<nf;f++) if(lam[f]) for(int y0=-1;y0<5;y0++)for(int y1=-1;y1<2;y1++)for(int y2=-1;y2<2;y2++)for(int y3=-1;y3<2;y3++)for(int e=0;e<4;e++){ i64 v=G0[y0+1][y1+1][y2+1][y3+1][e]; if(!v) continue;
      int mu=fa[f][4],y[4]={y0,y1,y2,y3},x[4]; for(int k=0;k<4;k++) x[k==0?mu:k==mu?0:k]=y[k];
      for(int k=0;k<4;k++) x[k]+=3*fa[f][k];
      i64 s=site(x); if(s<0) die("face"); z[4*s+(e==0?mu:e==mu?0:e)]-=(i128)v*lam[f]; }
    SITES{ HERE for(int a=0;a<4;a++){ i128 t=z[4*s+a]; if(t) RES[link_kind(c,a)]+=up(t<0?-t:t,DEN); } } free(z); }
  /* how far w is from a field without divergence inside the blocks and with sum 0 on every face */
  i128 DIV[1]={0},SUM[1]={0}; { i64*fs=calloc(4*V,8); SITES{ HERE int ce=1; i64 d=0; for(int a=0;a<4;a++){ int r=rem3(c[a]); if(r) ce=0; if(r<1) d+=w[4*s+a]; if(r>-1&&i_[a]) d-=w[4*(s-str[a])+a];
        if(r==1&&w[4*s+a]){ int x[4]; for(int k=0;k<4;k++) x[k]=3*block(c[k]); i64 q=site(x); if(q<0) die("face sum"); fs[4*q+a]+=w[4*s+a]; } }
      if(!ce) DIV[0]+=iabs(d); }
    for(i64 l=0;l<4*V;l++) SUM[0]+=iabs(fs[l]); free(fs); }
  /* squares */
  static i128 OWN[16][9][8],TURNW[16][9],TURNB[16][8]; i128 CURL[9]={0},PAIR[8][8]={{0}},EDGE[8]={0},WW[8]={0}; i128 GROUP[1]={0},DEFECT[1]={0}; i64*gr=calloc(6*V,8); int b0[4],home[16][4]; for(int a=0;a<4;a++) b0[a]=block(p0[a]);
  for(int o=0;o<16;o++) for(int a=0;a<4;a++) home[o][a]=block(p0[a]+((o>>a&1)&&(a==0||(a==1&&!link))));             /* block of the corner of the observed square, or of the source of the observed link */
  { SITES{ HERE for(int a=0;a<4;a++) WW[link_kind(c,a)]+=iabs(w[4*s+a]);
      for(int k=0;k<6;k++){ int a=PA[k],b=PB[k]; if(i_[a]+1>=n_[a]||i_[b]+1>=n_[b]) continue;
        int xa[4],xb[4]; memcpy(xa,c,sizeof xa); memcpy(xb,c,sizeof xb); xa[a]++; xb[b]++;
        i64 W[4]={iabs(w[4*s+a]),iabs(w[4*(s+str[a])+b]),iabs(w[4*(s+str[b])+a]),iabs(w[4*s+b])}; i64 f=F[6*s+k],af=iabs(f); if(!(W[0]|W[1]|W[2]|W[3])) continue;
        int K[4]={link_kind(c,a),link_kind(xa,b),link_kind(xb,a),link_kind(c,b)},q=square_kind(c,a,b);
        CURL[q]+=af;
        for(int o=0;o<16;o++){ int sa=o>>a&1,sb=o>>b&1;
          int na=sb?2:0,fa_=sb?0:2,nb=sa?1:3,fb=sa?3:1;                  /* links along a and b: at the corner, and opposite */
          /* twice the way from the corner to the middle of each link: itself, or the link before it twice and itself */
          OWN[o][q][K[na]]+=W[na]; OWN[o][q][K[nb]]+=W[nb]; OWN[o][q][K[fb]]+=W[fb]; OWN[o][q][K[na]]+=2*W[fb]; OWN[o][q][K[fa_]]+=W[fa_]; OWN[o][q][K[nb]]+=2*W[fa_];
          /* an opposite link is turned by the link before it, if this crosses a face: twice the turn = sum of the transverse distances of its block from home */
          int y[4]; memcpy(y,c,sizeof y); y[a]+=sa; y[b]+=sb; i64 ta=0,tb=0;
          if(K[na]>3) for(int m=0;m<4;m++) if(m!=a) ta+=iabs(block(y[m])-home[o][m]);
          if(K[nb]>3) for(int m=0;m<4;m++) if(m!=b) tb+=iabs(block(y[m])-home[o][m]);
          TURNW[o][q]+=ta*W[fb]+tb*W[fa_]; TURNB[o][K[fb]]+=ta*af; TURNB[o][K[fa_]]+=tb*af; }
        for(int u=0;u<4;u++) for(int v=u+1;v<4;v++) PAIR[K[u]<K[v]?K[u]:K[v]][K[u]<K[v]?K[v]:K[u]]+=af;
        if(q>=6) for(int u=0;u<4;u++) EDGE[K[u]]+=af;
        if(q>=6){ int x[4]; for(int m=0;m<4;m++) x[m]=3*block(c[m]); i64 h=site(x); if(h<0) die("coarse square"); gr[6*h+k]+=f; } } } }
  if(ty=='k'){ int x[4]; for(int m=0;m<4;m++) x[m]=3*b0[m]; i64 h=6*site(x); for(i64 l=0;l<6*V;l++){ GROUP[0]+=iabs(gr[l]); DEFECT[0]+=iabs(gr[l]-(l==h?ONE:0)); } } else for(i64 l=0;l<6*V;l++) GROUP[0]+=iabs(gr[l]);
  /* paths: sum over links, faces and paths through the link of |w| times the number of links of each kind on the path */
  i128 WORD[8]={0}; for(int mu=0;mu<4;mu++) for(int y0=-1;y0<5;y0++)for(int y1=-1;y1<2;y1++)for(int y2=-1;y2<2;y2++)for(int y3=-1;y3<2;y3++)for(int e=0;e<4;e++){ i64*t=together[y0+1][y1+1][y2+1][y3+1][e]; i64 any=0; for(int k=0;k<8;k++) any|=t[k]; if(!any) continue;
      int y[4]={y0,y1,y2,y3},x[4],r[4]; for(int k=0;k<4;k++) x[k==0?mu:k==mu?0:k]=y[k];
      int a=e==0?mu:e==mu?0:e; i128 su=0; for(int k=0;k<4;k++) r[k]=((x[k]-off[k])%3+3)%3;
      for(int q0=r[0];q0<n_[0];q0+=3)for(int q1=r[1];q1<n_[1];q1+=3)for(int q2=r[2];q2<n_[2];q2+=3)for(int q3=r[3];q3<n_[3];q3+=3) su+=iabs(w[4*(q0*str[0]+q1*str[1]+q2*str[2]+q3)+a]);
      for(int k=0;k<8;k++) WORD[k]+=su*t[k]; }
  for(int k=0;k<8;k++) WORD[k]=up(WORD[k],DEN);
  printf("NAME %s\n",nm); row("LINKS",WW,8); row("REST",RES,8); row("DIVERGENCE",DIV,1); row("FACESUM",SUM,1); row("CURL",CURL,9); row("GROUP",GROUP,1); if(ty=='k') row("DEFECT",DEFECT,1);
  for(int o=0;o<16;o++) for(int q=0;q<9;q++){ char b[16]; snprintf(b,16,"WAY %d %d",o,q); row(b,OWN[o][q],8); }
  for(int u=0;u<8;u++){ char b[12]; snprintf(b,12,"PAIR %d",u); row(b,PAIR[u],8); }
  row("EDGE",EDGE,8); row("WORD",WORD,8); for(int o=0;o<16;o++){ char b[16]; snprintf(b,16,"TURNW %d",o); row(b,TURNW[o],9); snprintf(b,16,"TURNB %d",o); row(b,TURNB[o],8); } printf("END\n");
  return 0; }
