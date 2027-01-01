/* Draft 8, second program for the sums over a witness, derived again from the text.  Whole numbers only; no code of sums145.c.
   usage: own145 name FILE
   Everything is done link by link: for each link of the box its six squares are looked up one after the other, and for the paths of a face all orders are walked through for every face.
   The corner from which squares are read may be any of 16 (one end for each axis); a link is near the corner or opposite to it, and only an opposite link is reached over another one and turned.
   Output: the same quantities as sums145, in the same units 2^-32, rounded up. */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef int64_t Z; typedef __int128 Y;
static void stop(const char*t){ fprintf(stderr,"own145: %s\n",t); exit(2); }
static Z ab(Z v){ return v<0?-v:v; }
typedef struct { int x[4]; } P;
static int dim[4],low[4]; static Z step[4],total; static Z*w;
static int in_block(int v){ return ((v+1)%3+3)%3-1; }
static int which(int v){ return (v-in_block(v))/3; }
static P to(P p,int a,int n){ p.x[a]+=n; return p; }
static int inside(P p){ for(int a=0;a<4;a++) if(p.x[a]<low[a]||p.x[a]>=low[a]+dim[a]) return 0; return 1; }
static Z at(P p){ Z s=0; for(int a=0;a<4;a++) s+=(p.x[a]-low[a])*step[a]; return s; }
static Z W(P p,int a){ return inside(p)?w[4*at(p)+a]:0; }
static P from(Z s){ P p; for(int a=0;a<4;a++){ p.x[a]=(int)(s/step[a])+low[a]; s%=step[a]; } return p; }
static int kind1(P p,int a){ int n=0; for(int j=0;j<4;j++) n+=j!=a&&in_block(p.x[j])!=0; return n+(in_block(p.x[a])==1?4:0); }
static int kind2(P p,int a,int b){ int n=0; for(int j=0;j<4;j++) n+=j!=a&&j!=b&&in_block(p.x[j])!=0; return n+3*((in_block(p.x[a])==1)+(in_block(p.x[b])==1)); }
static Z curl(P p,int a,int b){ return W(p,a)+W(to(p,a,1),b)-W(to(p,b,1),a)-W(p,b); }   /* a < b */
static void say(const char*t,const Y*v,int n,Z unit){ printf("%s",t); for(int i=0;i<n;i++){ Y u=(v[i]+unit-1)/unit; if(v[i]<0) stop("sign"); printf(" %lld",(long long)u); if(u>((Y)1<<62)) stop("size"); } putchar('\n'); }

/* paths: all 24 x 24 orders of the axes; positions along the path relative to the centre of the first block */
typedef struct { int n; signed char x[11][4],a[11],s[11]; } path; static path*WAYS;
static void ways(void){ WAYS=calloc(46656,sizeof(path)); int order[24][4],m=0;
  for(int a=0;a<4;a++)for(int b=0;b<4;b++)for(int c=0;c<4;c++){ int d=6-a-b-c; if(a==b||a==c||b==c) continue; order[m][0]=a; order[m][1]=b; order[m][2]=c; order[m][3]=d; m++; }
  if(m!=24) stop("orders"); m=0;
  for(int z0=-1;z0<2;z0++)for(int z1=-1;z1<2;z1++)for(int z2=-1;z2<2;z2++)for(int z3=-1;z3<2;z3++)for(int p=0;p<24;p++)for(int q=0;q<24;q++){ int z[4]={z0,z1,z2,z3}; path*t=&WAYS[m++]; int x[4]={0,0,0,0}; int seq[11][2],k=0;
    for(int i=0;i<4;i++) if(z[order[p][i]]){ seq[k][0]=order[p][i]; seq[k++][1]=z[order[p][i]]; }
    for(int i=0;i<3;i++){ seq[k][0]=0; seq[k++][1]=1; }
    for(int i=3;i>=0;i--) if(z[order[q][i]]){ seq[k][0]=order[q][i]; seq[k++][1]=-z[order[q][i]]; }
    for(int i=0;i<k;i++){ int a=seq[i][0],s=seq[i][1]; int c[4]; memcpy(c,x,sizeof c); if(s<0) c[a]--; x[a]+=s;
      if(t->n&&t->a[t->n-1]==a&&t->s[t->n-1]==-s){ t->n--; continue; }                 /* a step back along the same link */
      for(int j=0;j<4;j++) t->x[t->n][j]=(signed char)c[j]; t->a[t->n]=(signed char)a; t->s[t->n++]=(signed char)s; }
    if(x[0]!=3||x[1]||x[2]||x[3]) stop("end"); } }

int main(int argc,char**argv){
  if(argc<3) stop("usage"); const char*name=argv[1]; const char*all="isfkc"; if(!strchr(all,name[0])) stop("name");
  int j=name[1]-'0',is_link=name[0]=='i'||name[0]=='c'; ways();
  FILE*f=fopen(argv[2],"rb"); Z head[16]; if(!f||fread(head,8,16,f)!=16) stop("file");
  total=head[0]; Z faces=head[1]; Z u=1; for(int a=3;a>=0;a--){ dim[a]=(int)head[2+a]; low[a]=(int)head[6+a]; step[a]=u; u*=dim[a]; } if(u!=total) stop("dimensions");
  w=malloc(32*total); Z*la=malloc(8*faces),*fc=malloc(48*faces);
  if(fread(w,8,4*total,f)!=(size_t)(4*total)||fread(la,8,faces,f)!=(size_t)faces||fread(fc,8,6*faces,f)!=(size_t)(6*faces)) stop("short file"); fclose(f);
  P o={{0,0,0,0}}; if(name[0]!='i'&&name[0]!='s') o.x[0]=1; if(name[0]=='k') o.x[1]=1; for(int k=0;k<j;k++) o.x[(is_link?1:2)+k]=1;
  if(is_link?kind1(o,0)!=j+(name[0]=='c'?4:0):kind2(o,0,1)!=j+(name[0]=='s'?0:name[0]=='f'?3:6)) stop("kind");
  const Z ONE=(Z)1<<32; int home[4]; for(int a=0;a<4;a++) home[a]=which(o.x[a]);
  /* the field may not reach the last two layers of the array: squares and faces beyond would be lost */
  for(Z s=0;s<total;s++){ P p=from(s); int edge=0; for(int a=0;a<4;a++) edge|=p.x[a]-low[a]<2||low[a]+dim[a]-p.x[a]<=3; if(edge) for(int a=0;a<4;a++) if(w[4*s+a]) stop("edge"); }
  /* flow of the unit force inside the blocks: exact solution of the grounded block, by elimination in units 2^-40 with a check of the remainder through the total remainder below */
  Z*pot=calloc(total,8); if(is_link){ int nb=name[0]=='c'?2:1; for(int k=0;k<nb;k++){ P c; for(int a=0;a<4;a++) c.x[a]=3*(home[a]+(a==0?k:0));
      static Y m[81][82]; memset(m,0,sizeof m); P site[81]; for(int i=0;i<81;i++){ int t=i; for(int a=3;a>=0;a--){ site[i].x[a]=c.x[a]+t%3-1; t/=3; } }
      for(int i=0;i<81;i++){ if(i==40){ m[i][i]=(Y)1<<50; continue; }
        for(int a=0;a<4;a++)for(int s=-1;s<2;s+=2){ P q=to(site[i],a,s); if(which(q.x[a])!=which(site[i].x[a])) continue; int l=0; for(int b=0;b<4;b++) l=3*l+in_block(q.x[b])+1; m[i][i]+=(Y)1<<50; if(l!=40) m[i][l]-=(Y)1<<50; }
        if(at(site[i])==at(o)) m[i][81]+=(Y)1<<50; if(at(site[i])==at(to(o,0,1))) m[i][81]-=(Y)1<<50; }
      for(int i=0;i<81;i++){ if(m[i][i]<=0) stop("pivot"); for(int r=i+1;r<81;r++) if(m[r][i]){ Y h=(m[r][i]<<50)/m[i][i]; for(int l=i;l<82;l++) m[r][l]-=(h*m[i][l])>>50; } }
      for(int i=80;i>=0;i--){ Y t=m[i][81]; for(int l=i+1;l<81;l++) t-=(m[i][l]*m[l][81])>>50; m[i][81]=(t<<50)/m[i][i]; }
      for(int i=0;i<81;i++) pot[at(site[i])]=(Z)((m[i][81]+((Y)1<<17))>>18); } }
  /* mean visits with signs, by place of the link in the window */
  Z*visit=calloc(6*3*3*3*4,8); 
  #define PLACE(x0,x1,x2,x3,a) (((((x0)+1)*3+(x1)+1)*3+(x2)+1)*3+(x3)+1)*4+(a)
  for(int m=0;m<46656;m++) for(int i=0;i<WAYS[m].n;i++) visit[PLACE(WAYS[m].x[i][0],WAYS[m].x[i][1],WAYS[m].x[i][2],WAYS[m].x[i][3],WAYS[m].a[i])]+=WAYS[m].s[i];
  Y*mult=calloc(4*total,16); for(Z k=0;k<faces;k++) if(la[k]){ int mu=(int)fc[6*k+4]; for(int x0=-1;x0<5;x0++)for(int x1=-1;x1<2;x1++)for(int x2=-1;x2<2;x2++)for(int x3=-1;x3<2;x3++)for(int a=0;a<4;a++){ Z v=visit[PLACE(x0,x1,x2,x3,a)]; if(!v) continue;
      int c[4]={x0,x1,x2,x3}; int h=c[0]; c[0]=c[mu]; c[mu]=h; P p; for(int b=0;b<4;b++) p.x[b]=c[b]+3*(int)fc[6*k+b]; if(!inside(p)) stop("window"); mult[4*at(p)+(a==0?mu:a==mu?0:a)]+=(Y)v*la[k]; } }
  Y LINKS[8]={0},REST[8]={0},DIV=0,FACE=0,CURL[9]={0},PAIR[8][8]={{0}},EDGE[8]={0},WORD[8]={0},GROUP=0,DEFECT=0; static Y WAY[16][9][8],TURNW[16][9],TURNB[16][8];
  for(Z s=0;s<total;s++){ P p=from(s);
    for(int a=0;a<4;a++){ Y force=0; int mine=kind1(p,a); Z v=w[4*s+a]; LINKS[mine]+=ab(v); if(!inside(to(p,a,1))){ if(v||mult[4*s+a]) stop("rim"); continue; }
      for(int b=0;b<4;b++) if(b!=a) for(int side=0;side<2;side++){ P q=side?to(p,b,-1):p; int c=a<b?a:b,d=a<b?b:a; Z k=curl(q,c,d);
        /* role of this link in the square with lowest corner q and axes c < d: 0 (q,c), 1 (q+c,d), 2 (q+d,c), 3 (q,d) */
        int role=a==c?(side?2:0):(side?1:3); int sign=role<2?1:-1; Z off=!is_link&&c==0&&d==1&&inside(q)&&at(q)==at(o)?ONE:0; force+=sign*(Y)(k-off);
        int ks=kind2(q,c,d); P other[4]={q,to(q,c,1),to(q,d,1),q}; int axis[4]={c,d,c,d}; int kd[4]; for(int i=0;i<4;i++) kd[i]=kind1(other[i],axis[i]);
        Z big=ab(k); if(kd[role]!=mine) stop("role");
        CURL[ks]+=big;                                                 /* every square is met four times */
        for(int corner=0;corner<16;corner++){ WAY[corner][ks][mine]+=ab(v); if((corner>>b&1)==side) continue;       /* near the corner: read directly */
          P via=to(q,a,corner>>a&1); int kv=kind1(via,b); WAY[corner][ks][kv]+=2*ab(v);                              /* reached over the link along b at the corner */
          if(kv>3){ Z t=0; for(int i=0;i<4;i++) if(i!=b){ int start=o.x[i]+((corner>>i&1)&&(i==0||(i==1&&!is_link))); t+=ab(which(via.x[i])-which(start)); } TURNW[corner][ks]+=(Y)t*ab(v); TURNB[corner][mine]+=(Y)t*big; } }
        for(int i=0;i<4;i++) if(i!=role) PAIR[mine<kd[i]?mine:kd[i]][mine<kd[i]?kd[i]:mine]+=big;      /* every pair twice */
        if(ks>5) EDGE[mine]+=big;
 }
      if(is_link&&a==0&&s==at(o)) force-=ONE;
      if(mine<4) force+=pot[s]-pot[s+step[a]];
      Y r=force*46656-mult[4*s+a]; if(r<0) r=-r; REST[mine]+=(r+46655)/46656; }
    int centre=1; for(int a=0;a<4;a++) centre&=in_block(p.x[a])==0;
    if(!centre){ Z d=0; for(int a=0;a<4;a++){ if(in_block(p.x[a])<1) d+=W(p,a); if(in_block(p.x[a])>-1) d-=W(to(p,a,-1),a); } DIV+=ab(d); }
    else for(int a=0;a<4;a++){ Z t=0; for(int i=0;i<27;i++){ P q=p; int h=i; for(int b=0;b<4;b++) if(b==a) q.x[b]+=1; else { q.x[b]+=h%3-1; h/=3; } t+=W(q,a); } FACE+=ab(t);
        for(int b=a+1;b<4;b++){ Z g=0; for(int i=0;i<9;i++){ P q=p; int h=i; for(int c=0;c<4;c++) if(c==a||c==b) q.x[c]+=1; else { q.x[c]+=h%3-1; h/=3; } g+=curl(q,a,b); }
          GROUP+=ab(g); int here=name[0]=='k'&&a==0&&b==1; for(int c=0;c<4;c++) here&=p.x[c]==3*home[c]; DEFECT+=ab(g-(here?ONE:0)); } } }
  /* paths, one face after the other */
  { Z*mag=calloc(6*3*3*3*4,8),*tally=calloc((size_t)6*3*3*3*4*8,8); for(int m=0;m<46656;m++){ path*t=&WAYS[m]; int c[8]={0}; for(int i=0;i<t->n;i++){ P q={{t->x[i][0],t->x[i][1],t->x[i][2],t->x[i][3]}}; c[kind1(q,t->a[i])]++; }
      for(int i=0;i<t->n;i++) for(int k=0;k<8;k++) tally[8*(PLACE(t->x[i][0],t->x[i][1],t->x[i][2],t->x[i][3],t->a[i]))+k]+=c[k]; }
    Y sum[8]={0}; int b[4]; for(b[0]=which(low[0])-1;3*b[0]<low[0]+dim[0];b[0]++)for(b[1]=which(low[1])-1;3*b[1]<low[1]+dim[1];b[1]++)for(b[2]=which(low[2])-1;3*b[2]<low[2]+dim[2];b[2]++)for(b[3]=which(low[3])-1;3*b[3]<low[3]+dim[3];b[3]++)for(int mu=0;mu<4;mu++){
        int any=0; for(int x0=-1;x0<5;x0++)for(int x1=-1;x1<2;x1++)for(int x2=-1;x2<2;x2++)for(int x3=-1;x3<2;x3++){ int c[4]={x0,x1,x2,x3}; int h=c[0]; c[0]=c[mu]; c[mu]=h; P p; for(int k=0;k<4;k++) p.x[k]=c[k]+3*b[k]; int ok=inside(p); Z s=ok?at(p):0;
            for(int a=0;a<4;a++){ Z v=ok?ab(w[4*s+(a==0?mu:a==mu?0:a)]):0; mag[PLACE(x0,x1,x2,x3,a)]=v; any|=v!=0; } }
        if(any) for(int i=0;i<6*27*4;i++) if(mag[i]) for(int k=0;k<8;k++) sum[k]+=(Y)mag[i]*tally[8*i+k]; }
    for(int k=0;k<8;k++) WORD[k]=(sum[k]+46655)/46656; }
  printf("NAME %s\n",name); say("LINKS",LINKS,8,1); say("REST",REST,8,1); say("DIVERGENCE",&DIV,1,1); say("FACESUM",&FACE,1,1); say("CURL",CURL,9,4); say("GROUP",&GROUP,1,1); if(name[0]=='k') say("DEFECT",&DEFECT,1,1);
  char t[16]; for(int c=0;c<16;c++) for(int q=0;q<9;q++){ snprintf(t,16,"WAY %d %d",c,q); say(t,WAY[c][q],8,1); } for(int q=0;q<8;q++){ snprintf(t,16,"PAIR %d",q); say(t,PAIR[q],8,2); }
  say("EDGE",EDGE,8,1); say("WORD",WORD,8,1); for(int c=0;c<16;c++){ snprintf(t,16,"TURNW %d",c); say(t,TURNW[c],9,1); snprintf(t,16,"TURNB %d",c); say(t,TURNB[c],8,1); } puts("END");
  return 0; }
