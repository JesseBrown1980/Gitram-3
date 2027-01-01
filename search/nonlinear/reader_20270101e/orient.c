// The draft's witnesses, WAY/TURNW/TURNB for all 16 choices of reflected axes (= which corner of a square is the lowest one). Exact integers.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef long long i64; typedef __int128 Y;
static int n_[4],off[4]; static i64 str[4],V,*w;
static int rem3(int v){int r=((v%3)+3)%3;return r==2?-1:r;} static int bl(int v){return (v-rem3(v))/3;}
static i64 A(i64 x){return x<0?-x:x;}
static int lk(const int*x,int a){int k=rem3(x[a])==1?4:0;for(int j=0;j<4;j++)if(j!=a&&rem3(x[j]))k++;return k;}
static int sk(const int*x,int a,int b){int k=3*((rem3(x[a])==1)+(rem3(x[b])==1));for(int j=0;j<4;j++)if(j!=a&&j!=b&&rem3(x[j]))k++;return k;}
static void row(const char*t,const Y*v,int k){printf("%s",t);for(int i=0;i<k;i++)printf(" %lld",(long long)v[i]);putchar('\n');}
int main(int c_,char**v_){ const char*nm=v_[1]; int ty=nm[0],j=nm[1]-'0',link=ty=='i'||ty=='c'; FILE*o=fopen(v_[2],"rb"); i64 hd[16]; if(fread(hd,8,16,o)!=16)return 1; V=hd[0];
  for(int a=0;a<4;a++){n_[a]=hd[2+a];off[a]=hd[6+a];} {i64 t=1;for(int a=3;a>=0;a--){str[a]=t;t*=n_[a];}}
  w=malloc(32*V); if(fread(w,8,4*V,o)!=(size_t)(4*V))return 1; fclose(o);
  int p0[4]={ty!='i'&&ty!='s',ty=='k',0,0}; for(int k=0;k<j;k++)p0[(link?1:2)+k]=1;
  for(int sg=0;sg<16;sg++){ int S[4]={sg&1,sg>>1&1,sg>>2&1,sg>>3&1}; Y OWN[9][8]={{0}},TW[9]={0},TB[8]={0}; int b0[4];
    for(int a=0;a<4;a++){ int v=p0[a]; if(S[a]&&(a==0||(!link&&a==1)))v++; b0[a]=bl(v);} 
    int i_[4]; for(i_[0]=0;i_[0]<n_[0]-1;i_[0]++)for(i_[1]=0;i_[1]<n_[1]-1;i_[1]++)for(i_[2]=0;i_[2]<n_[2]-1;i_[2]++)for(i_[3]=0;i_[3]<n_[3]-1;i_[3]++){ int x[4]; i64 s=0; for(int a=0;a<4;a++){x[a]=i_[a]+off[a];s+=i_[a]*str[a];}
      for(int a=0;a<4;a++)for(int b=a+1;b<4;b++){ int xa[4],xb[4];memcpy(xa,x,16);memcpy(xb,x,16);xa[a]++;xb[b]++; i64 sa=s+str[a],sb=s+str[b];
        i64 W[4]={w[4*s+a],w[4*sa+b],w[4*sb+a],w[4*s+b]}; if(!(W[0]|W[1]|W[2]|W[3]))continue; i64 f=A(W[0]+W[1]-W[2]-W[3]); int K[4]={lk(x,a),lk(xa,b),lk(xb,a),lk(x,b)};
        int q=sk(x,a,b); int r1=S[b]?2:0,r3=S[b]?0:2,r4=S[a]?1:3,r2=S[a]?3:1; /* roles seen from the corner x + S_a e_a + S_b e_b */
        OWN[q][K[r1]]+=A(W[r1])+2*A(W[r2]); OWN[q][K[r2]]+=A(W[r2]); OWN[q][K[r4]]+=A(W[r4])+2*A(W[r3]); OWN[q][K[r3]]+=A(W[r3]);
        int y[4];memcpy(y,x,16); if(S[a])y[a]++; if(S[b])y[b]++; i64 ta=0,tb=0;
        if(K[r1]>3)for(int m=0;m<4;m++)if(m!=a)ta+=A(bl(y[m])-b0[m]); if(K[r4]>3)for(int m=0;m<4;m++)if(m!=b)tb+=A(bl(y[m])-b0[m]);
        TW[q]+=(Y)ta*A(W[r2])+(Y)tb*A(W[r3]); TB[K[r2]]+=(Y)ta*f; TB[K[r3]]+=(Y)tb*f; } }
    printf("NAME %s %d\n",nm,sg); for(int q=0;q<9;q++){char t[16];snprintf(t,16,"WAY %d",q);row(t,OWN[q],8);} row("TURNW",TW,9);row("TURNB",TB,8); }
  return 0; }
