/* exact reconstruction of the gauge invariant states of the 2^3 slice with energy E, all eight flux sectors, integers only.
   label sets: parity part = element of the cycle space of the link graph, plus even parts.  One representative per orbit of the symmetry group.
   For each label set: number of states (product of site dimensions) and an upper bound of sup sum|s|^2.
   chains through sites with two bundles are contracted; closed chain with label n: exactly (n+1)^2.
   bound 1 = prod (n+1)/2^n prod C_k/(2k-1)!! sum over pairings of the average over permutations of 4^loops;  bound 2 = prod (n+1) [once more for bundles between sites of one colour] * min(product of dimensions, black or white)
   output: per class the exact sums as numerator over 10^? : printed as fractions with denominator D = 2^12 * 3^8 * 5^3 * 7 * 720 (checked for divisibility) */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
typedef __int128 I; typedef unsigned char u8;
static int E,ends[24][2],np; static u8 perm[2000][24]; static int inc[8][6]; static long cat[9]={1,1,2,5,14,42,132,429,1430},dfac[9]={1,1,3,15,105,945,10395,135135,2027025};
static I DEN; 
static int link_id(int d,int x){return 8*d+x;}
static int dimv(const int*n,int k){int row[40]={0},nw[40];row[0]=1;for(int i=0;i<k;i++)if(n[i]){memset(nw,0,sizeof nw);for(int a=0;a<20;a++)if(row[a])for(int c=abs(a-n[i]);c<=a+n[i];c+=2)nw[c]+=row[a];memcpy(row,nw,sizeof row);}return row[0];}
typedef struct{long sets,st;I s1,s2;}Cl; 
#define MC 4000
static struct{int f;u8 lab[15];Cl c;}cl[MC];static int ncl;
static Cl*get(int f,const u8*lab){for(int i=0;i<ncl;i++)if(cl[i].f==f&&!memcmp(cl[i].lab,lab,15))return&cl[i].c;cl[ncl].f=f;memcpy(cl[ncl].lab,lab,15);memset(&cl[ncl].c,0,sizeof(Cl));if(ncl>=MC-1)exit(3);return&cl[ncl++].c;}
/* reduced graph */
static int nb,bl[24],ba[24],bb[24];                 /* bundles: label, site a, site b */
static int ne,ex[8][32],el[8];                      /* strand ends at the big sites */
static int mate[64],crossn[64],bun[64],side[64],off[24]; static long long total;static int big[8],nbig;
static int cyc(void){int seen[64]={0},L=0;for(int a=0;a<ne;a++)if(!seen[a]){L++;int c=a;while(!seen[c]){seen[c]=1;c=mate[c];seen[c]=1;c=crossn[c];}}return L;}
static void pairs(int s);
static void pairrec(int s,int mask,int n){ /* pair the ends of big site s */
  int i=0;while(i<n&&(mask>>i&1))i++;if(i==n){pairs(s+1);return;}
  int a=ex[s][i];for(int j=i+1;j<n;j++)if(!(mask>>j&1)){int b=ex[s][j];if(bun[a]==bun[b]&&side[a]==side[b])continue;mate[a]=b;mate[b]=a;pairrec(s,mask|1<<i|1<<j,n);}}
static void pairs(int s){if(s==nbig){int L=cyc();total+=1LL<<(2*L);return;}pairrec(s,0,el[s]);}
static void permrec(int b){ /* permutations inside the bundles */
  if(b==nb){pairs(0);return;}int n=bl[b];int p[8];for(int i=0;i<n;i++)p[i]=i;
  /* Heap's algorithm */ int c[8]={0};int i=0;
  #define DOIT for(int k=0;k<n;k++){int x=off[b]+k,y=off[b]+n+p[k];crossn[x]=y;crossn[y]=x;}permrec(b+1);
  DOIT while(i<n){if(c[i]<i){int j=(i&1)?c[i]:0;int t=p[j];p[j]=p[i];p[i]=t;DOIT c[i]++;i=0;}else{c[i]=0;i++;}}}
static void rho(const u8*q,I*r1,I*r2){
  int deg[8]={0};u8 used[24]={0};for(int x=0;x<8;x++)for(int k=0;k<6;k++)if(q[inc[x][k]])deg[x]++;
  I num1=1,den1=1,num2=1;nb=0;int isbig[8];nbig=0;int pos[8];for(int x=0;x<8;x++){isbig[x]=deg[x]>2;if(isbig[x]){pos[x]=nbig;big[nbig++]=x;}}
  long black=1,white=1;
  for(int s=0;s<nbig;s++){int x=big[s],n[6];for(int k=0;k<6;k++)n[k]=q[inc[x][k]];long d=dimv(n,6);if(__builtin_popcount(x)&1)black*=d;else white*=d;}
  for(int s=0;s<nbig;s++)for(int k=0;k<6;k++){int l=inc[big[s]][k];if(!q[l]||used[l])continue;int x=big[s],len=0,n=q[l];
    while(1){used[l]=1;len++;x=ends[l][0]==x?ends[l][1]:ends[l][0];if(isbig[x])break;int m=-1;for(int j=0;j<6;j++){int t=inc[x][j];if(q[t]&&!used[t])m=t;}if(m<0)exit(4);l=m;}
    bl[nb]=n;ba[nb]=big[s];bb[nb]=x;nb++;num1*=n+1;den1*=1L<<n;num2*=n+1;if(!(len&1))num2*=n+1;for(int j=2;j<=n;j++)den1*=j;}
  for(int l=0;l<24;l++)if(q[l]&&!used[l]){int x=ends[l][0],n=q[l],m=l;while(m>=0){used[m]=1;x=ends[m][0]==x?ends[m][1]:ends[m][0];int t=-1;for(int j=0;j<6;j++){int v=inc[x][j];if(q[v]&&!used[v])t=v;}m=t;}num1*=(n+1)*(n+1);num2*=(n+1)*(n+1);}
  num2*=black<white?black:white;
  if(nbig){ne=0;for(int s=0;s<nbig;s++)el[s]=0;for(int b=0;b<nb;b++){off[b]=ne;for(int k=0;k<2*bl[b];k++){int e=ne++;bun[e]=b;side[e]=k>=bl[b];int s=pos[k<bl[b]?ba[b]:bb[b]];ex[s][el[s]++]=e;}}
    unsigned __int128 work=1;for(int s=0;s<nbig;s++){num1*=cat[el[s]/2];den1*=dfac[el[s]/2];work*=dfac[el[s]/2];}for(int b=0;b<nb;b++)for(int j=2;j<=bl[b];j++)work*=j;
    if(work>30000000){*r1=*r2=DEN*num2;return;}
    total=0;permrec(0);num1*=total;}
  if(num1*DEN%den1){fprintf(stderr,"denominator\n");exit(5);}*r1=num1*DEN/den1;*r2=num2*DEN<*r1?num2*DEN:*r1;}
static long nsets,nstates,norb;
static void take(const u8*q){ /* called once for every label set: keep it only if it is the least of its orbit */
  int st=1;for(int x=0;x<8;x++){int n[6];for(int k=0;k<6;k++)n[k]=q[inc[x][k]];int d=dimv(n,6);if(!d)return;st*=d;}
  nsets++;nstates+=st;int stab=0;for(int i=0;i<np;i++){int c=0;for(int l=0;l<24&&!c;l++)c=(int)q[perm[i][l]]-(int)q[l];if(c<0)return;if(!c)stab++;}
  norb++;long o=np/stab;int f=0;for(int d=0;d<3;d++){int s=0;for(int x=0;x<8;x++)if(x>>d&1)s+=q[link_id(d,x)];f+=s&1;}
  u8 lab[15]={0};for(int l=0;l<24;l++)if(q[l])lab[q[l]]++;Cl*c=get(f,lab);I a,b;rho(q,&a,&b);printf("Q ");for(int l=0;l<24;l++)printf("%d",q[l]);printf(" %ld %.12f\n",o,(double)b/(double)DEN);c->sets+=o;c->st+=o*st;c->s1+=o*a;c->s2+=o*b;}
static void even(u8*q,int l,int left){if(!left){take(q);return;}if(l==24)return;for(int k=0;k<=left;k++){q[l]+=2*k;even(q,l+1,left-k);q[l]-=2*k;}}
static void pr(I x){char s[50];int n=0;if(!x)s[n++]='0';while(x){s[n++]='0'+(int)(x%10);x/=10;}while(n)putchar(s[--n]);}
int main(int ac,char**av){E=atoi(av[1]);DEN=(I)65536*19683*625*49*720;
  for(int d=0;d<3;d++)for(int x=0;x<8;x++){ends[link_id(d,x)][0]=x;ends[link_id(d,x)][1]=x^(1<<d);}
  for(int x=0;x<8;x++){int k=0;for(int l=0;l<24;l++)if(ends[l][0]==x||ends[l][1]==x)inc[x][k++]=l;if(k!=6)return 2;}
  int P[6][3]={{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
  for(int p=0;p<6;p++)for(int t=0;t<8;t++)for(int fl=0;fl<8;fl++){u8 m[24];for(int d=0;d<3;d++)for(int x=0;x<8;x++){int y=(fl>>d&1)?x^(1<<d):x,z=0;for(int i=0;i<3;i++)if(y>>i&1)z|=1<<P[p][i];m[link_id(d,x)]=link_id(P[p][d],z^t);}
    int dup=0;for(int i=0;i<np;i++)if(!memcmp(perm[i],m,24))dup=1;if(!dup)memcpy(perm[np++],m,24);}
  /* cycle space: all subsets with even degree, by a spanning tree of the 8 sites */
  int tree[24]={0},in[8]={1},n=1,chord[24],nc=0;uint32_t path[8]={0};while(n<8)for(int l=0;l<24;l++){int a=ends[l][0],b=ends[l][1];if(in[a]!=in[b]){tree[l]=1;if(in[a]){in[b]=1;path[b]=path[a]|1u<<l;}else{in[a]=1;path[a]=path[b]|1u<<l;}n++;}}
  for(int l=0;l<24;l++)if(!tree[l])chord[nc++]=l;if(nc!=17)return 3;
  for(uint32_t s=0;s<1u<<17;s++){uint32_t c=0;for(int i=0;i<17;i++)if(s>>i&1){int l=chord[i];c^=1u<<l^path[ends[l][0]]^path[ends[l][1]];}int w=__builtin_popcount(c);if(w>E||(E-w)&1)continue;u8 q[24];for(int l=0;l<24;l++)q[l]=c>>l&1;even(q,0,(E-w)/2);}
  printf("E %d symmetries %d label sets %ld orbits %ld states %ld\n",E,np,nsets,norb,nstates);
  for(int i=0;i<ncl;i++){printf("R %d %d ",E,cl[i].f);for(int k=1;k<15;k++)if(cl[i].lab[k])printf("%d^%d,",k,cl[i].lab[k]);printf(" %ld %ld ",cl[i].c.sets,cl[i].c.st);pr(cl[i].c.s1);printf(" ");pr(cl[i].c.s2);printf(" ");pr(DEN);printf("\n");}
  return 0;}
