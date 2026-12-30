/* For the closed table T (rows and columns up to energy 10) and the table D at the doubled coupling:
   S = sum K_a K_b V_ab^2,  Y = sum K_b D_bb,  D_00,  sum K, all as integers; errors of the tables; bound of V_ab^2.  usage: square T weightsT D weightsD SHD */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef int64_t i64; typedef __int128 I;
#define SH 54
static i64 mu(i64 a,i64 b){return(i64)(((I)a*b)>>SH);} static void pi(const char*s,I x){char b[50];int n=0;do{b[n++]='0'+(int)(x%10);x/=10;}while(x);printf("%s",s);while(n)putchar(b[--n]);}
static i64 err(const i64*hd,i64 W[6][16],int sh){I om=0,s=0;for(int n=0;n<16;n++){om+=W[0][n];s+=(I)(n+1)*W[0][n];}om=(om>>sh)+1;I wm=(s>>sh)+1,eM=802*om+120,rr=11210,ex=2*wm*eM+1,n=hd[8];I de=((I)hd[10]*rr>>20)+1+((I)hd[9]*ex>>20)+1+n,ka=2*wm*eM+wm*wm*rr+4;return(i64)(wm*wm*de+((I)hd[13]*ka>>20)+1+8*n*wm+2*hd[3]+4);}
int main(int ac,char**av){if(ac!=6)return 2;i64 h[16],g[16],W[6][16],X[6][16];FILE*t=fopen(av[1],"rb"),*d=fopen(av[3],"rb"),*f=fopen(av[2],"rb");int shd=atoi(av[5]);if(!t||!d||!f||fread(W,8,96,f)!=96)return 3;fclose(f);f=fopen(av[4],"rb");if(!f||fread(X,8,96,f)!=96)return 3;
  if(fread(h,8,16,t)!=16||fread(g,8,16,d)!=16)return 3;int N=h[0],A=h[1]>>8,M=g[0],B=g[1]>>8;if(M!=N||B<A||A!=N)return 4;uint8_t*s=malloc(16*N),*r=malloc(16*N);if(fread(s,16,N,t)!=(size_t)N||fread(r,16,N,d)!=(size_t)N)return 3;for(int i=0;i<16*N;i++)if(s[i]!=r[i])return 4;
  i64*K=malloc(8*N),*v=malloc(48*(size_t)A),*u=malloc(48*(size_t)B);I S=0,Y=0,k=0,D0=0;i64 mx=0;for(int i=0;i<N;i++){i64 z=(i64)1<<SH;for(int j=0;j<8;j++)z=mu(z,W[3][s[16*i+j]]);K[i]=z;k+=z+8;}
  for(int a=0;a<N;a++){if(fread(v,48,A,t)!=(size_t)A||fread(u,48,B,d)!=(size_t)B)return 3;I q=0;for(int b=0;b<A;b++){i64 x=v[6*b]+v[6*b+3];i64 xx=mu(x,x);if(xx>mx)mx=xx;q+=(I)K[b]*xx>>10;}S+=(q>>(SH-10))*K[a]>>10;i64 e=u[6*a]+u[6*a+3];Y+=(I)(K[a]+8)*e>>10;if(!a)D0=e;}
  printf("S");pi(" ",S>>(SH-10));pi(" ",(Y>>(SH-10))+1);pi(" ",D0);pi(" ",k);printf(" %lld %lld %d %d %lld\n",(long long)err(h,W,SH),(long long)err(g,X,shd),N,A,(long long)(mx>>SH)+1);return 0;}
