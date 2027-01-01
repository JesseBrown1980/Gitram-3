/* Draft 4, second program, part 2: the sums of one class, from the witness of the first program and nothing else of it.  Whole numbers only.
   usage: own_sums B name WITNESS TABLES
   Different from the first program: exact fractions over 46656^2 for the signed first order; one row per link with its own list of columns;
   sums over the paths of a face path by path; the first-order table of a square from ordered products of quaternion units; the flow from the exact Green function. */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef int64_t Z; typedef __int128 Y;
#define PATHW 46656
#define UH 34                   /* frame angles in units 2^-34 */
#define UW 32                   /* witness in units 2^-32 */
#define UO 60                   /* output in units 2^-60 */
static void stop(const char*t){ fprintf(stderr,"own_sums: %s\n",t); exit(2); }
static Y ceilq(Y p,Y q){ if(p<0||q<=0) stop("sign"); return p/q+(p%q!=0); }
static Z ab(Z v){ return v<0?-v:v; }
static Y aby(Y v){ return v<0?-v:v; }
static Z big(Z a,Z b){ return a>b?a:b; }
static int rows_out=0;
static void put(const char*name,int i,int j,Y v){ char d[50]; int n=0; if(v<0) stop("negative"); if(v==0) d[n++]='0'; while(v){ d[n++]=(char)('0'+(int)(v%10)); v/=10; } printf("%s",name); if(i>=0)printf(" %d",i); if(j>=0)printf(" %d",j); putchar(' '); while(n)putchar(d[--n]); putchar('\n'); rows_out++; }
/* out of units 2^-(UW+UH) into 2^-60 */
static Y unit(Y v){ return ceilq(v,(Y)1<<(UW+UH-UO)); }

/* ---- grid: sites of the witness and a rim of 6 */
static int lo[4],len[4]; static Z st[4],NS; static Z*w,*aw; static int32_t*lamb;     /* lamb: face number by (block,direction), -1 if absent */
static Z at(int a0,int a1,int a2,int a3){ return (a0-lo[0])*st[0]+(a1-lo[1])*st[1]+(a2-lo[2])*st[2]+(a3-lo[3]); }
static int res3(int c){ return ((c+1)%3+3)%3-1; }
static int blk(int c){ return (c-res3(c))/3; }
static int kind_link(const int*x,int a){ int n=0; for(int j=0;j<4;j++) n+= j!=a && res3(x[j]); return n+4*(res3(x[a])==1); }
static int kind_square(const int*x,int a,int b){ int n=0; for(int j=0;j<4;j++) n+= j!=a && j!=b && res3(x[j]); return n+3*((res3(x[a])==1)+(res3(x[b])==1)); }

/* ---- paths of a face in direction 0 from block 0 */
typedef struct { int n,wt; short l[11]; signed char s[11]; int c[8]; } path; static path*PT; static int NP=0;
static int wl[459][5],wn=0,wkind[459]; static int find(const int*x,int a){ for(int i=0;i<wn;i++) if(wl[i][0]==x[0]&&wl[i][1]==x[1]&&wl[i][2]==x[2]&&wl[i][3]==x[3]&&wl[i][4]==a) return i; stop("window link"); return -1; }
static Z flow[459],visit[459]; static Z pairs[459][459],order[459][459];          /* visits together; with signs and order */
static void paths(void){
  for(int a=0;a<4;a++)for(int p=-1;p<5;p++)for(int q=-1;q<2;q++)for(int r=-1;r<2;r++)for(int t=-1;t<2;t++){ int x[5]={p,q,r,t,a}; if(x[a]+1>(a?1:4)) continue; memcpy(wl[wn++],x,sizeof x); }
  if(wn!=459) stop("window"); for(int i=0;i<459;i++) wkind[i]=kind_link(wl[i],wl[i][4]);
  PT=calloc(12000,sizeof(path)); static const int P4[24][4]={{0,1,2,3},{0,1,3,2},{0,2,1,3},{0,2,3,1},{0,3,1,2},{0,3,2,1},{1,0,2,3},{1,0,3,2},{1,2,0,3},{1,2,3,0},{1,3,0,2},{1,3,2,0},{2,0,1,3},{2,0,3,1},{2,1,0,3},{2,1,3,0},{2,3,0,1},{2,3,1,0},{3,0,1,2},{3,0,2,1},{3,1,0,2},{3,1,2,0},{3,2,0,1},{3,2,1,0}};
  /* all 24 x 24 orders of the four axes, axes with displacement 0 skipped: every path appears with the right total weight; equal paths are merged */
  Z tot=0; for(int d=0;d<81;d++){ int z[4]={d/27-1,d/9%3-1,d/3%3-1,d%3-1}; int first=NP;
    for(int p=0;p<24;p++)for(int q=0;q<24;q++){ int step[11],n=0;             /* +-(axis+1) */
      for(int k=0;k<4;k++) if(z[P4[p][k]]) step[n++]=z[P4[p][k]]*(P4[p][k]+1);
      step[n++]=1;step[n++]=1;step[n++]=1;
      for(int k=3;k>=0;k--) if(z[P4[q][k]]) step[n++]=-z[P4[q][k]]*(P4[q][k]+1);
      int again=1; while(again){ again=0; for(int k=0;k+1<n;k++) if(step[k]+step[k+1]==0){ for(int m=k;m+2<n;m++)step[m]=step[m+2]; n-=2; again=1; break; } }
      path t; memset(&t,0,sizeof t); t.n=n; t.wt=1; int x[4]={0,0,0,0};
      for(int k=0;k<n;k++){ int a=abs(step[k])-1,s=step[k]>0?1:-1; int y[4]; memcpy(y,x,sizeof y); if(s<0)y[a]--; x[a]+=s; t.l[k]=(short)find(y,a); t.s[k]=(signed char)s; t.c[wkind[t.l[k]]]++; }
      if(x[0]!=3||x[1]||x[2]||x[3]) stop("path end");
      int hit=0; for(int m=first;m<NP&&!hit;m++) if(PT[m].n==n&&!memcmp(PT[m].l,t.l,sizeof t.l)&&!memcmp(PT[m].s,t.s,sizeof t.s)){ PT[m].wt++; hit=1; }
      if(!hit){ if(NP>=12000)stop("paths"); PT[NP++]=t; } tot++; } }
  if(tot!=PATHW) stop("weight");
  for(int m=0;m<NP;m++) for(int i=0;i<PT[m].n;i++){ int a=PT[m].l[i]; flow[a]+=PT[m].wt*PT[m].s[i]; visit[a]+=PT[m].wt; for(int j=0;j<PT[m].n;j++){ int b=PT[m].l[j]; pairs[a][b]+=PT[m].wt; if(i!=j) order[a][b]+=(j<i?1:-1)*PT[m].wt*PT[m].s[i]*PT[m].s[j]; } } }
static Z Koef(int i,int j){ return order[i][j]*PATHW-flow[i]*flow[j]; }                 /* over PATHW^2 */

/* ---- one square: coefficient of w_i (u_l x m_k).n in the mixed second derivative of 1 - Re(product), twice, from quaternion units */
static int ROT[4][4][4],CUR[4][4];            /* ROT: without the loop term.  CUR[k][i]: coefficient of w_i (h x m_k).n.  Positions along the loop, signs not included */
static int times_unit(int a,int b,int*sg){ /* units 0..3 = 1,i,j,k */ static const int T[4][4]={{0,1,2,3},{1,0,3,2},{2,3,0,1},{3,2,1,0}}; static const int S[4][4]={{1,1,1,1},{1,-1,1,-1},{1,-1,-1,1},{1,1,-1,-1}}; *sg*=S[a][b]; return T[a][b]; }
static int minus_re(int a,int b,int c){ int s=1,t=times_unit(a,b,&s); t=times_unit(t,c,&s); return t==0?-s:0; }
static void square_table(void){
  /* u = i, m = j, n = k: (u x m).n = 1.  Link q of the loop is e^{u/2} e^{z} e^{u/2}; times 2 to have whole numbers; equal links: e^z to second order is (mw+wm)/2 */
  for(int l=0;l<4;l++)for(int k=0;k<4;k++)for(int i=0;i<4;i++){ int sum4=0;      /* times 4 */
    for(int half=0;half<2;half++){ int pu=4*l+(half?3:0); /* slots: 4q, 4q+1, 4q+2, 4q+3 */
      if(k!=i){ int pm=4*k+1,pw=4*i+1; int ord[3][2]={{pu,1},{pm,2},{pw,3}}; for(int a=0;a<3;a++)for(int b=0;b<2;b++) if(ord[b][0]>ord[b+1][0]){int t0=ord[b][0],t1=ord[b][1];ord[b][0]=ord[b+1][0];ord[b][1]=ord[b+1][1];ord[b+1][0]=t0;ord[b+1][1]=t1;} sum4+=2*minus_re(ord[0][1],ord[1][1],ord[2][1]); }
      else for(int sw=0;sw<2;sw++){ int pm=4*k+1+sw,pw=4*k+2-sw; int ord[3][2]={{pu,1},{pm,2},{pw,3}}; for(int a=0;a<3;a++)for(int b=0;b<2;b++) if(ord[b][0]>ord[b+1][0]){int t0=ord[b][0],t1=ord[b][1];ord[b][0]=ord[b+1][0];ord[b][1]=ord[b+1][1];ord[b+1][0]=t0;ord[b+1][1]=t1;} sum4+=minus_re(ord[0][1],ord[1][1],ord[2][1]); } }
    int cur=0; if(k!=i) cur=minus_re(k<i?2:3,k<i?3:2,1);           /* the loop at the end: h = sum of the u */
    else cur=0; CUR[k][i]=cur; if((sum4-4*cur)%2) stop("halves"); ROT[l][k][i]=(sum4-4*cur)/2; /* twice the coefficient */ } }

int main(int argc,char**argv){
  if(argc!=5) stop("usage"); const Z B=atoll(argv[1]); const char*name=argv[2]; if(B<360) stop("background angle");
  paths(); square_table();
  /* the witness */
  FILE*f=fopen(argv[3],"rb"); if(!f) stop("witness"); Z hd[16]; if(fread(hd,8,16,f)!=16) stop("head"); int od[4],oo[4]; for(int k=0;k<4;k++){od[k]=(int)hd[2+k];oo[k]=(int)hd[6+k];} Z V0=hd[0],nf=hd[1];
  if(V0!=(Z)od[0]*od[1]*od[2]*od[3]||hd[11]!=B) stop("witness for something else");
  for(int k=0;k<4;k++){ lo[k]=oo[k]-6; len[k]=od[k]+12; } st[3]=1; for(int k=2;k>=0;k--) st[k]=st[k+1]*len[k+1]; NS=st[0]*len[0];
  w=calloc(4*NS,8); { Z*b=malloc(8*4*(size_t)od[3]); for(int p=0;p<od[0];p++)for(int q=0;q<od[1];q++)for(int r=0;r<od[2];r++){ if(fread(b,8,4*od[3],f)!=(size_t)(4*od[3])) stop("short"); memcpy(w+4*at(p+oo[0],q+oo[1],r+oo[2],oo[3]),b,8*4*(size_t)od[3]); } free(b); }
  Z*lam=malloc(8*nf),*fc=malloc(48*nf); if(fread(lam,8,nf,f)!=(size_t)nf||fread(fc,8,6*nf,f)!=(size_t)(6*nf)||fgetc(f)!=EOF) stop("short"); fclose(f);
  /* tables of the grounded block */
  static Z ABSK[81][81][4],GREEN[81][81]; { f=fopen(argv[4],"r"); if(!f) stop("tables"); char t[40]; int done=0; int ls[216],la[216],n=0; for(int v=0;v<81;v++)for(int a=0;a<4;a++){ int d[4]={v/27,v/9%3,v/3%3,v%3}; if(d[a]<2){ls[n]=v;la[n++]=a;} } if(n!=216) stop("links of a block");
    Z seen=0; while(fscanf(f,"%39s",t)==1){ if(!strcmp(t,"DONE")){done=1;break;} if(!strcmp(t,"CONST")){ char u[40]; long long v; if(fscanf(f,"%39s %lld",u,&v)!=2) stop("table"); continue; } int i,j; long long v; if(fscanf(f,"%d %d %lld",&i,&j,&v)!=3) stop("table"); int si=i+(i>=40); seen++; if(!strcmp(t,"ABSK")) ABSK[si][ls[j]][la[j]]=v; else if(!strcmp(t,"GREEN")) GREEN[si][j+(j>=40)]=v; else stop("table row"); } fclose(f); if(!done||seen!=80*216+80*80) stop("tables incomplete"); }
  /* the observed link or square */
  const int num=name[1]-'0'; int px[4]={0,0,0,0},is_link=name[0]=='i'||name[0]=='c',centre[4]={0,0,0,0}; if(name[0]=='c'||name[0]=='f'||name[0]=='k')px[0]=1; if(name[0]=='k')px[1]=1; for(int k=0;k<num;k++)px[(is_link?1:2)+k]=1;
  if(name[0]!='i')centre[0]=1; if(name[0]=='k'||name[0]=='s')centre[1]=1;
  if((is_link?kind_link(px,0)!=num+4*(name[0]=='c'):kind_square(px,0,1)!=num+3*(name[0]=='f')+6*(name[0]=='k'))) stop("kind");
  Z ps=at(px[0],px[1],px[2],px[3]);
  /* equation (2): flow, and the remainder */
  Z*phi=calloc(NS,8); if(is_link) for(int end=0;end<2;end++){ int y[4]; memcpy(y,px,sizeof y); y[0]+=end; int id=0; for(int k=0;k<4;k++) id=3*id+res3(y[k])+1; for(int v=0;v<81;v++){ int x[4]={3*blk(y[0])+v/27-1,3*blk(y[1])+v/9%3-1,3*blk(y[2])+v/3%3-1,3*blk(y[3])+v%3-1}; phi[at(x[0],x[1],x[2],x[3])]+=(end?-1:1)*GREEN[v][id]; } }
  #define SITES(r_) for(int x0=lo[0]+(r_);x0<lo[0]+len[0]-(r_);x0++)for(int x1=lo[1]+(r_);x1<lo[1]+len[1]-(r_);x1++)for(int x2=lo[2]+(r_);x2<lo[2]+len[2]-(r_);x2++)for(int x3=lo[3]+(r_);x3<lo[3]+len[3]-(r_);x3++)
  const Z E40=(Z)1<<40; Y*rem=calloc(4*NS,16); Z shift[4][459]; for(int mu=0;mu<4;mu++)for(int e=0;e<459;e++){ int y[4]; for(int k=0;k<4;k++) y[k==0?mu:(k==mu?0:k)]=wl[e][k]; int a=wl[e][4]; a=a==0?mu:(a==mu?0:a); shift[mu][e]=4*(y[0]*st[0]+y[1]*st[1]+y[2]*st[2]+y[3])+a; }
  SITES(2){ Z s=at(x0,x1,x2,x3); int x[4]={x0,x1,x2,x3}; for(int a=0;a<4;a++){ Z t=0; for(int b=0;b<4;b++) if(b!=a) t+=2*w[4*s+a]-w[4*(s+st[b])+a]-w[4*(s-st[b])+a]+w[4*(s+st[a])+b]-w[4*s+b]-w[4*(s+st[a]-st[b])+b]+w[4*(s-st[b])+b]; t*=256; if(res3(x[a])<1) t+=phi[s]-phi[s+st[a]]; rem[4*s+a]=(Y)t*PATHW; } }
  if(is_link) rem[4*ps]-=(Y)E40*PATHW; else { rem[4*ps]-=(Y)E40*PATHW; rem[4*(ps+st[0])+1]-=(Y)E40*PATHW; rem[4*(ps+st[1])]+=(Y)E40*PATHW; rem[4*ps+1]+=(Y)E40*PATHW; }
  for(Z k=0;k<nf;k++) if(lam[k]){ Z b=4*at(3*(int)fc[6*k],3*(int)fc[6*k+1],3*(int)fc[6*k+2],3*(int)fc[6*k+3]); for(int e=0;e<459;e++) rem[b+shift[fc[6*k+4]][e]]-=(Y)flow[e]*lam[k]*256; }
  /* frames */
  Z*h=malloc(8*4*NS); { SITES(0){ int x[4]={x0,x1,x2,x3}; for(int a=0;a<4;a++){ Z d[4],s1=0,s2=0; for(int k=0;k<4;k++) d[k]=ab(x[k]-centre[k]); d[a]=big(d[a],ab(x[a]+1-centre[a])); for(int k=0;k<4;k++) s1+=d[k]; s2=(s1*s1-d[0]*d[0]-d[1]*d[1]-d[2]*d[2]-d[3]*d[3])/2; s1-=d[a];
        /* (s1/2B)(1001/1000)/(1 - s2^2/2B^2) = 1001 s1 B / (1000 (2B^2 - s2^2)) */
        Z q=2*B*B-s2*s2; if(q<=0) stop("frames"); h[4*at(x0,x1,x2,x3)+a]=(Z)ceilq(((Y)1001*s1*B)<<UH,(Y)1000*q); } } }
  const Z th=(Z)ceilq((Y)1<<UH,B);
  const Y ONEH=(Y)1<<UH;
  Y A[8]={0}; Y part[7]={0};
  /* kinds */
  signed char*kl=malloc(4*NS),*ks=malloc(6*NS); static const int da[6]={0,0,0,1,1,2},db[6]={1,2,3,2,3,3}; SITES(0){ int x[4]={x0,x1,x2,x3}; Z s=at(x0,x1,x2,x3); for(int a=0;a<4;a++)kl[4*s+a]=(signed char)kind_link(x,a); for(int k=0;k<6;k++)ks[6*s+k]=(signed char)kind_square(x,da[k],db[k]); }
  for(Z l=0;l<4*NS;l++) if(rem[l]){ Y t=ceilq(aby(rem[l]),PATHW); part[0]+=t; A[(int)kl[l]]+=ceilq(t<<(UO-40),1); }
  free(rem);
  /* squares: choice of corner and base by expected size of the averages; second order and curvature */
  static const Z guess[8]={14,13,15,18,24,36,50,64}; static const int SG[4]={1,1,-1,-1}; signed char*cutat=malloc(6*NS); memset(cutat,-1,6*NS); Y second[8]={0},curved[8]={0};
  SITES(1){ Z s=at(x0,x1,x2,x3); for(int k=0;k<6;k++){ Z a=da[k],b=db[k],L[4]={4*s+a,4*(s+st[a])+b,4*(s+st[b])+a,4*s+b}; if(!(w[L[0]]|w[L[1]]|w[L[2]]|w[L[3]])) continue; Z F=ab(w[L[0]]+w[L[1]]-w[L[2]]-w[L[3]]); Y best=-1; int bc=0,bm=0;
      for(int cut=0;cut<4;cut++)for(int base=0;base<4;base++){ Y cost=0; for(int q=0;q<4;q++){ Z r=0; int i0=q<base?q:base,i1=q<base?base:q; for(int i=i0;i<=i1;i++) r+=(i==i0||i==i1?1:2)*h[L[(i+cut)%4]]; if(i0==i1) r=0; cost+=(Y)r*(F*guess[(int)kl[L[(q+cut)%4]]]+ab(w[L[(q+cut)%4]])*55); Z cu=0; for(int i=0;i<4;i++) cu+=CUR[q][i]*SG[(i+cut)%4]*w[L[(i+cut)%4]]; cost+=(Y)th*ab(cu)*guess[(int)kl[L[(q+cut)%4]]]; } if(best<0||cost<best){best=cost;bc=cut;bm=base;} }
      cutat[6*s+k]=(signed char)bc; Z r[4]; Z rm=0; Y p1=0,p2=0,sw=0; for(int q=0;q<4;q++){ int i0=q<bm?q:bm,i1=q<bm?bm:q; r[q]=0; if(i0!=i1) for(int i=i0;i<=i1;i++) r[q]+=(i==i0||i==i1?1:2)*h[L[(i+bc)%4]]; rm=big(rm,r[q]); Z aw_=ab(w[L[(q+bc)%4]]); p1+=(Y)r[q]*aw_; p2+=(Y)r[q]*r[q]*aw_; sw+=aw_; }
      if(rm>ONEH/10) stop("rotation"); 
      for(int q=0;q<4;q++){ int c=kl[L[(q+bc)%4]]; /* rotations r: e^r - 1 - r <= (r^2/2)(1 + r), e^r - 1 <= r(1 + r), r <= 1/10 */
        Y t=(Y)F*r[q]*r[q]/2+p2/2+(Y)r[q]*p1+(Y)th*th*(F+sw)/2+2*(Y)th*rm*sw+4; t=ceilq(t,ONEH); t+=ceilq(t*rm*21,10*ONEH); second[c]+=t; Z cu=0; for(int i=0;i<4;i++) cu+=CUR[q][i]*SG[(i+bc)%4]*w[L[(i+bc)%4]]; curved[c]+=(Y)th*ab(cu); } } }
  for(int c=0;c<8;c++){ A[c]+=unit(second[c])+unit(curved[c]); part[2]+=second[c]; part[3]+=curved[c]; }
  /* first order, one row for each link.  Rows are of 324 types: site of the block and direction */
  { int nb=0; int B0[4],B1[4]; for(int k=0;k<4;k++){ B0[k]=blk(lo[k]+7); B1[k]=blk(lo[k]+len[k]-8); nb=0; }
    (void)nb; Z span=1,sb[4]; for(int k=3;k>=0;k--){ sb[k]=span; span*=B1[k]-B0[k]+3; } lamb=malloc(4*4*span); for(Z i=0;i<4*span;i++) lamb[i]=-1;
    for(Z k=0;k<nf;k++) if(lam[k]){ Z i=0; for(int j=0;j<4;j++) i+=(fc[6*k+j]-B0[j]+1)*sb[j]; lamb[4*i+fc[6*k+4]]=(int32_t)k; }
    Y*acc=malloc(16*6000); const Y D2=(Y)PATHW*PATHW; Y first[8]={0};
    for(int v=0;v<81;v++)for(int a=0;a<4;a++){ int y[4]={v/27-1,v/9%3-1,v/3%3-1,v%3-1}; Z self=4*(y[0]*st[0]+y[1]*st[1]+y[2]*st[2]+y[3])+a; /* relative to the centre of the block */
        static Z col[6000]; int nc=0; int nfa=0; int fb[8][4],fm[8],fe[8]; static int pos[8][459];
        for(int mu=0;mu<4;mu++)for(int side=0;side<2;side++){ int c[4]={0,0,0,0}; if(side)c[mu]=-1; /* is the link in the window of the face (c,mu)? */
            int hit=-1; Z off=12*(c[0]*st[0]+c[1]*st[1]+c[2]*st[2]+c[3]); for(int e=0;e<459;e++) if(off+shift[mu][e]==self) hit=e; if(hit<0)continue; memcpy(fb[nfa],c,sizeof c); fm[nfa]=mu; fe[nfa]=hit;
            for(int e=0;e<459;e++){ Z t=off+shift[mu][e]; int i=0; while(i<nc&&col[i]!=t)i++; if(i==nc){ if(nc>=5900)stop("columns"); col[nc++]=t; } pos[nfa][e]=i; } nfa++; }
        if(nfa!=(y[a]==1?1:8)) stop("faces of a link");
        int sqp[6][4],sqk[6],sqq[6]; Z sqs[6]; int ns=0; for(int b=0;b<4;b++) if(b!=a) for(int back=0;back<2;back++){ int p=a<b?a:b,q=a<b?b:a,k=0; while(da[k]!=p||db[k]!=q)k++; Z s=(self-a)/4-(back?st[b]:0); Z L[4]={4*s+p,4*(s+st[p])+q,4*(s+st[q])+p,4*s+q}; sqs[ns]=s; sqk[ns]=k; sqq[ns]=-1; for(int i=0;i<4;i++){ if(L[i]==self)sqq[ns]=i; int j=0; while(j<nc&&col[j]!=L[i])j++; if(j==nc)col[nc++]=L[i]; sqp[ns][i]=j; } if(sqq[ns]<0)stop("square of a link"); ns++; }
        int c=kind_link(y,a); int b[4]; for(b[0]=B0[0];b[0]<=B1[0];b[0]++)for(b[1]=B0[1];b[1]<=B1[1];b[1]++)for(b[2]=B0[2];b[2]<=B1[2];b[2]++)for(b[3]=B0[3];b[3]<=B1[3];b[3]++){
            Z o=at(3*b[0],3*b[1],3*b[2],3*b[3]); int used=0;
            for(int g=0;g<nfa;g++){ Z i=0; for(int j=0;j<4;j++) i+=(b[j]+fb[g][j]-B0[j]+1)*sb[j]; int k=lamb[4*i+fm[g]]; if(k<0)continue; if(!used){ memset(acc,0,16*(size_t)nc); used=1; } Z la=lam[k]; for(int e=0;e<459;e++) acc[pos[g][e]]-=(Y)la*Koef(fe[g],e); }
            for(int g=0;g<ns;g++){ int cu=cutat[6*(o+sqs[g])+sqk[g]]; if(cu<0)continue; if(!used){ memset(acc,0,16*(size_t)nc); used=1; } Z s=o+sqs[g]; int p=da[sqk[g]],q=db[sqk[g]]; Z L[4]={4*s+p,4*(s+st[p])+q,4*(s+st[q])+p,4*s+q}; int kq=(sqq[g]-cu+4)%4;
              for(int l=0;l<4;l++){ Z t=0; for(int i=0;i<4;i++) t+=ROT[l][kq][i]*SG[(i+cu)%4]*w[L[(i+cu)%4]]; t*=SG[(l+cu)%4]*SG[sqq[g]]; if(t&1)stop("parity"); acc[sqp[g][(l+cu)%4]]+=(Y)(t/2)*D2; } }
            if(!used)continue; Y sum=0; for(int i=0;i<nc;i++) if(acc[i]) sum+=ceilq(aby(acc[i]),D2>>20)*h[4*o+col[i]]; first[c]+=ceilq(sum,(Y)1<<20); } }
    for(int c=0;c<8;c++){ A[c]+=unit(first[c]); part[1]+=first[c]; } free(acc); }
  /* flow against the block frames; violation of the block condition */
  Z*reach=calloc(NS,8),*om=calloc(NS,8); Y flowcost=0,viol=0;
  for(int n=1;n<5;n++) SITES(1){ int x[4]={x0,x1,x2,x3},d=0; for(int k=0;k<4;k++) d+=ab(res3(x[k])); if(d!=n) continue; Z s=at(x0,x1,x2,x3),m=0; for(int k=0;k<4;k++){ int r=res3(x[k]); if(r==1) m=big(m,reach[s-st[k]]+h[4*(s-st[k])+k]); if(r==-1) m=big(m,reach[s+st[k]]+h[4*s+k]); } reach[s]=m; }
  { const Y T15=1000000000000000LL; Z rowmax=0; static Z EK[81][81]; /* |K| (frame error on both ends): |G - B| <= (250/249)(j-1)/(2B), j the shell of the far end */
    for(int i=0;i<81;i++) for(int v=0;v<81;v++)for(int a=0;a<4;a++) if(ABSK[i][v][a]){ static const int s3[4]={27,9,3,1}; int y[4]={v/27-1,v/9%3-1,v/3%3-1,v%3-1}; int j0=0,j1=0; for(int k=0;k<4;k++){ j0+=(int)ab(y[k]); j1+=(int)ab(y[k]+(k==a)); } int j=j0>j1?j0:j1; Z t=(Z)ceilq((Y)ABSK[i][v][a]*250*(j-1),(Y)498*B); EK[i][v]+=t; EK[i][v+s3[a]]+=t; }
    for(int i=0;i<81;i++){ EK[i][40]=0; Z r=0; for(int p=0;p<81;p++) r+=EK[i][p]; rowmax=big(rowmax,r); } if(rowmax>T15/4) stop("block frames");
    int b[4]; for(b[0]=blk(lo[0]+7);b[0]<=blk(lo[0]+len[0]-8);b[0]++)for(b[1]=blk(lo[1]+7);b[1]<=blk(lo[1]+len[1]-8);b[1]++)for(b[2]=blk(lo[2]+7);b[2]<=blk(lo[2]+len[2]-8);b[2]++)for(b[3]=blk(lo[3]+7);b[3]<=blk(lo[3]+len[3]-8);b[3]++){
      Z o=at(3*b[0],3*b[1],3*b[2],3*b[3]); Z vio[81][4],si[81]; int any=0; Z dv=0;
      for(int v=0;v<81;v++) si[v]=o+(v/27-1)*st[0]+(v/9%3-1)*st[1]+(v/3%3-1)*st[2]+(v%3-1);
      for(int v=0;v<81;v++){ int y[4]={v/27-1,v/9%3-1,v/3%3-1,v%3-1}; Z d=0; for(int a=0;a<4;a++){ vio[v][a]=0; if(y[a]>-1) d-=w[4*(si[v]-st[a])+a]; if(y[a]==1) continue; Z l=4*si[v]+a,q=si[v]+st[a]; d+=w[l]; Z rot=2*big(reach[si[v]]+h[l],reach[q])+h[l]; Z fl=ab(phi[si[v]]-phi[q]); if(fl){ Y t=ceilq((Y)fl*rot,(Y)1<<(40+UH-UO)); A[(int)kl[l]]+=t; flowcost+=t; } if(w[l]){ any=1; Y t=(Y)ab(w[l])*rot; viol+=t; vio[v][a]=(Z)ceilq(t,ONEH); } } if(v!=40) dv=big(dv,ab(d)); }
      if(!any) continue; Z first[81],cur[81]; Z top=0; for(int i=0;i<81;i++){ Y t=0; if(i!=40){ for(int v=0;v<81;v++)for(int a=0;a<4;a++) if(vio[v][a]) t+=(Y)ABSK[i][v][a]*vio[v][a]; t=ceilq(t,T15)+(dv?40*(Y)dv:0); } first[i]=(Z)t; cur[i]=first[i]; top=big(top,first[i]); } /* 40 > largest row sum of the Green function, tested below */
      for(int k=0;k<4;k++){ Z nx[81]; for(int i=0;i<81;i++){ Y t=0; for(int p=0;p<81;p++) t+=(Y)EK[i][p]*cur[p]; nx[i]=first[i]+(Z)ceilq(t,T15); } memcpy(cur,nx,sizeof cur); }
      Y tail=top; for(int k=0;k<5;k++) tail=ceilq(tail*rowmax,T15); tail=ceilq(tail*4,3)+1; for(int i=0;i<81;i++) om[si[i]]=i==40?0:(Z)(cur[i]+tail); }
    Z gr=0; for(int i=0;i<81;i++){ Z r=0; for(int j=0;j<81;j++) r+=GREEN[i][j]; gr=big(gr,r); } if(gr>=40*E40) stop("Green function"); }
  part[4]=flowcost;
  /* faces, path by path: violation of the mean conditions, multiplier, second order */
  Z mu; { Y n=0,d=0; /* (54/B + 99 D/B + 24 D^2/B) / (1 - 3 (1057/54) D^2), D = 101/(100 B): over 10^4 B^3 */ Y b=B; n=540000*b*b+999900*b+244824; d=(10000*b*b*54-(Y)3*1057*10201); mu=(Z)ceilq((n*54)<<UH,d*b); }
  int nact=0,cap=0; { int nb=1; for(int k=0;k<4;k++) nb*=len[k]/3+2; cap=4*nb; } int(*fa)[5]=malloc(20*(size_t)cap); Z*tf=malloc(8*(size_t)cap),*vf=malloc(8*(size_t)cap),*lf=malloc(8*(size_t)cap); Y VS=0,LAM=0,LAMK=0,v1=0,v2=0;
  aw=malloc(8*4*NS); for(int mu_=0;mu_<4;mu_++){ int b[4]; for(b[0]=blk(lo[0]+7);b[0]<=blk(lo[0]+len[0]-8);b[0]++)for(b[1]=blk(lo[1]+7);b[1]<=blk(lo[1]+len[1]-8);b[1]++)for(b[2]=blk(lo[2]+7);b[2]<=blk(lo[2]+len[2]-8);b[2]++)for(b[3]=blk(lo[3]+7);b[3]<=blk(lo[3]+len[3]-8);b[3]++){ if(3*b[mu_]+4>=lo[mu_]+len[mu_]-1) continue;
      Z o=4*at(3*b[0],3*b[1],3*b[2],3*b[3]); const Z*sh=shift[mu_]; Z la=0; for(Z k=0;k<1;k++){ } 
      { Z i=0; int B0k[4],ok=1; Z span=1,sb[4]; for(int k=3;k>=0;k--){ B0k[k]=blk(lo[k]+7); int B1k=blk(lo[k]+len[k]-8); sb[k]=span; span*=B1k-B0k[k]+3; } for(int k=0;k<4;k++) i+=(b[k]-B0k[k]+1)*sb[k]; (void)ok; int k=lamb[4*i+mu_]; if(k>=0) la=lam[k]; }
      int any=la!=0; for(int e=0;e<459&&!any;e++) any=w[o+sh[e]]!=0; if(!any) continue;
      if(nact>=cap) stop("faces"); memcpy(fa[nact],b,16); fa[nact][4]=mu_; lf[nact]=la;
      Z top=0; static Y zj[459]; memset(zj,0,sizeof zj); Y gw=0,mw=0; for(int e=0;e<459;e++){ gw+=(Y)flow[e]*w[o+sh[e]]; mw+=(Y)visit[e]*ab(w[o+sh[e]]); }
      for(int m=0;m<NP;m++){ const path*P=&PT[m]; Z sh_=0,all=0,run=0; for(int i=0;i<P->n;i++){ sh_+=h[o+sh[P->l[i]]]; all+=P->s[i]*w[o+sh[P->l[i]]]; } top=big(top,sh_); for(int i=0;i<P->n;i++){ Z own=P->s[i]*w[o+sh[P->l[i]]]; /* link i is before the later ones and after the earlier ones */ zj[P->l[i]]+=(Y)P->wt*P->s[i]*((all-run-own)-run); run+=own; } }
      Z t=2*top; if(t>ONEH/2) stop("frames of a face"); Z t2=(Z)ceilq((Y)t*t,ONEH); tf[nact]=t; Y first=0; for(int e=0;e<459;e++) first+=ceilq(aby(zj[e]*PATHW-(Y)flow[e]*gw),(Y)PATHW*PATHW)*h[o+sh[e]];
      Y sec=ceilq(mw,PATHW)*t2; Y eta=first+sec+(ceilq(aby(gw),PATHW)<<UH); v1+=first; v2+=sec; vf[nact]=(Z)ceilq(ceilq(eta,ONEH)*101,100); VS+=vf[nact]; LAM+=ab(la); LAMK+=(Y)ab(la)*(t+t2);
      if(la) for(int e=0;e<459;e++) if(visit[e]){ Y q=(Y)ab(la)*ceilq((Y)visit[e]*t2,PATHW); part[5]+=q; A[wkind[e]]+=unit(q); } nact++; } }
  /* |w| with the repairs */
  SITES(1){ Z s=at(x0,x1,x2,x3); for(int a=0;a<4;a++) aw[4*s+a]=ab(w[4*s+a])+om[s]+om[s+st[a]]; }
  for(int k=0;k<nact;k++){ Z o=4*at(3*fa[k][0],3*fa[k][1],3*fa[k][2],3*fa[k][3]); for(int e=0;e<459;e++) if(wl[e][0]==1&&wl[e][4]==0) aw[o+shift[fa[k][4]][e]]+=vf[k]; }
  Y Y1[8]={0},YS[8]={0},YK[8]={0},TR[8][8]={{0}},MW=0; Z tmax=0;
  for(int k=0;k<nact;k++){ Z o=4*at(3*fa[k][0],3*fa[k][1],3*fa[k][2],3*fa[k][3]); const Z*sh=shift[fa[k][4]]; static Y a1[459],sg[459],ex[459]; memset(a1,0,sizeof a1); memset(sg,0,sizeof sg); memset(ex,0,sizeof ex); Z t=tf[k]; t+=(Z)ceilq((Y)t*t,ONEH); tmax=big(tmax,t);
      for(int m=0;m<NP;m++){ const path*P=&PT[m]; Z sum=0,all=0,run=0; for(int i=0;i<P->n;i++){ sum+=aw[o+sh[P->l[i]]]; all+=P->s[i]*w[o+sh[P->l[i]]]; } if(!sum)continue; MW+=(Y)P->wt*sum; for(int c=0;c<8;c++) if(P->c[c]) for(int d=0;d<8;d++) TR[c][d]+=(Y)P->wt*sum*P->c[c]*P->c[d];
        for(int i=0;i<P->n;i++){ int l=P->l[i]; Z own=P->s[i]*w[o+sh[l]]; a1[l]+=(Y)P->wt*sum; sg[l]+=(Y)P->wt*P->s[i]*(run-(all-run-own)); run+=own; } }
      /* the repairs are not parallel to n: pairs with them in absolute value */
      Z dl[459]; int na=0,li[459]; for(int e=0;e<459;e++){ dl[e]=aw[o+sh[e]]-ab(w[o+sh[e]]); if(dl[e])li[na++]=e; } for(int e=0;e<459;e++) for(int j=0;j<na;j++) ex[e]+=(Y)ab(order[e][li[j]])*dl[li[j]];
      for(int e=0;e<459;e++) if(visit[e]){ int c=wkind[e]; Y y1=ceilq(a1[e],PATHW),ys=ceilq(aby(sg[e])+ex[e],PATHW); Y1[c]+=y1; YS[c]+=ys; YK[c]+=y1*t; Y q=(ceilq(aby(sg[e]),PATHW)+ceilq(y1*t,ONEH))*mu;   /* only the carried field, not the repairs */ part[6]+=q; A[c]+=unit(q); } }
  /* squares with |w| and repairs: the cubic part */
  Y C1[8][8]={{0}},C2[8][9]={{0}},SW[9]={0},SF[9]={0}; static const Z dev[8]={44,40,43,47,74,98,125,150};
  SITES(1){ Z s=at(x0,x1,x2,x3); for(int k=0;k<6;k++){ Z a=da[k],b=db[k],L[4]={4*s+a,4*(s+st[a])+b,4*(s+st[b])+a,4*s+b}; Z sum=0; for(int i=0;i<4;i++) sum+=aw[L[i]]; if(!sum) continue; Z F=ab(w[L[0]]+w[L[1]]-w[L[2]]-w[L[3]]); for(int i=0;i<4;i++) F+=aw[L[i]]-ab(w[L[i]]); int p=ks[6*s+k]; Y best=-1; int bc=0; Z bf=0;
      for(int cut=0;cut<4;cut++){ Z turn=-1; for(int base=0;base<4;base++){ Y t=0; for(int q=0;q<4;q++) if(q!=base){ int i0=q<base?q:base,i1=q<base?base:q; Z r=0; for(int i=i0;i<=i1;i++) r+=(i==i0||i==i1?1:2)*h[L[(i+cut)%4]]; t+=(Y)r*ab(w[L[(q+cut)%4]]); } Z z=(Z)ceilq(t,ONEH); if(turn<0||z<turn)turn=z; }
        Y cost=0; for(int i=0;i<4;i+=2){ Z u=L[(i+cut)%4],v=L[(i+1+cut)%4]; cost+=(Y)(F+turn)*dev[(int)kl[u]]*dev[(int)kl[v]]+118*((Y)aw[u]*dev[(int)kl[v]]+(Y)aw[v]*dev[(int)kl[u]]); } if(best<0||cost<best){best=cost;bc=cut;bf=F+turn;} }
      for(int i=0;i<4;i+=2){ Z u=L[(i+bc)%4],v=L[(i+1+bc)%4]; int cu=kl[u],cv=kl[v]; C1[cu<cv?cu:cv][cu<cv?cv:cu]+=bf; C2[cv][p]+=aw[u]; C2[cu][p]+=aw[v]; } SW[p]+=sum; SF[p]+=bf; } }
  if(!is_link){ /* frames around the observed square, all four reading corners */
    Z L[4]={4*ps,4*(ps+st[0])+1,4*(ps+st[1]),4*ps+1}; Z worst[4]={0}; for(int cut=0;cut<4;cut++){ Y best=-1; Z keep[4]={0}; for(int base=0;base<4;base++){ Z r[4]; Y cost=0; for(int q=0;q<4;q++){ int i0=q<base?q:base,i1=q<base?base:q; r[q]=0; if(i0!=i1) for(int i=i0;i<=i1;i++) r[q]+=(i==i0||i==i1?1:2)*h[L[(i+cut)%4]]; cost+=(Y)r[q]*guess[(int)kl[L[(q+cut)%4]]]; } if(best<0||cost<best){best=cost;for(int q=0;q<4;q++)keep[(q+cut)%4]=r[q];} } for(int i=0;i<4;i++) worst[i]=big(worst[i],keep[i]); }
    for(int i=0;i<4;i++) A[(int)kl[L[i]]]+=unit((Y)worst[i]<<UW); }
  Y n0=0,n1=0,W8[8]={0}; SITES(1){ Z s=at(x0,x1,x2,x3); for(int a=0;a<4;a++){ n0+=ab(w[4*s+a]); n1+=aw[4*s+a]; W8[(int)kl[4*s+a]]+=aw[4*s+a]; } }
  const int up=UO-UW; printf("CLASS %s BACKGROUND %lld BOX %lld PATHS %d\n",name,(long long)B,(long long)hd[12],NP);
  put("norm",-1,-1,n0<<up); put("norm_repaired",-1,-1,n1<<up); put("remainder",-1,-1,part[0]<<(UO-40)); put("part_first",-1,-1,unit(part[1])); put("part_second",-1,-1,unit(part[2])); put("part_curvature",-1,-1,unit(part[3])); put("part_flow",-1,-1,part[4]); put("part_means",-1,-1,unit(part[5])); put("part_multiplier",-1,-1,unit(part[6])); put("violation_first",-1,-1,unit(v1)); put("violation_second",-1,-1,unit(v2)); put("violation_block",-1,-1,unit(viol));
  put("mu",-1,-1,ceilq((Y)mu<<(UO-UH),1)); put("kappa",-1,-1,(Y)tmax<<(UO-UH)); for(int c=0;c<8;c++) put("feedback",c,-1,A[c]); put("repair",-1,-1,VS<<up); put("visits",-1,-1,ceilq(MW<<up,PATHW)); put("lambda",-1,-1,LAM<<up); put("lambda_kappa",-1,-1,unit(LAMK));
  for(int c=0;c<8;c++) put("w",c,-1,W8[c]<<up);
  for(int c=0;c<8;c++){ put("pairs",c,-1,Y1[c]<<up); put("pairs_signed",c,-1,YS[c]<<up); put("pairs_kappa",c,-1,unit(YK[c])); }
  for(int p=0;p<9;p++){ put("square_w",p,-1,SW[p]<<up); put("square_f",p,-1,SF[p]<<up); }
  for(int c=0;c<8;c++)for(int d=c;d<8;d++) put("cubic_f",c,d,C1[c][d]<<up);
  for(int c=0;c<8;c++)for(int p=0;p<9;p++) put("cubic_w",c,p,C2[c][p]<<up);
  for(int c=0;c<8;c++)for(int d=0;d<8;d++) put("triple",c,d,ceilq(TR[c][d]<<up,PATHW));
  printf("ROWS %d\n",rows_out); return 0; }
