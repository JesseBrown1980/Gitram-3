from math import *
A="/home/claude/readers0101/F/main/docs/certificate-atlas/EXPECTED-YM4-R141-CONSTANTS-20270101.hbp"
c={k:int(v)/1e12 for k,v in (l.split() for l in open(A))}
avg={}
for l in open('avgmod.out'):
    p=l.split()
    if len(p)==3 and p[0] in c: avg[p[0]]=float(p[1])
b=9**7
def tail(t): return (t*t/3)**1.5*exp(1.5-t*t/2)
# multiplicities per block
import itertools as it
cnt={}
for x in it.product((-1,0,1),repeat=4):
    for a in range(4):
        k=('c' if x[a]==1 else 'i')+str(sum(x[j]!=0 for j in range(4) if j!=a)); cnt[k]=cnt.get(k,0)+1
        for B in range(a+1,4):
            k='sfk'[(x[a]==1)+(x[B]==1)]+str(sum(x[j]!=0 for j in range(4) if j not in(a,B))); cnt[k]=cnt.get(k,0)+1
print(cnt,sum(cnt.values()))
def bound(k): return 1/173 if k[0] in 'ic' else 1/205
# densities at wall 0.8 with m=1/15,1/20 sigma = bound/8
for m,bd in((1/15,1/173),(1/20,1/205)):
    s0=0.776; print("density",tail((s0-m)*8)/((0.8-s0)*bd), "best",min(-log(1-tail((u-m)*8))/((0.8-u)*bd) for u in [0.7+i*0.0001 for i in range(990)]))
for kap in(.8,.85,.9,.95):
    e={};e2={}
    for k in cnt:
        s=sqrt(c[k]/b); e[k]=tail((kap-avg[k])*bound(k)/s); e2[k]=tail((kap-(1/15 if k[0] in 'ic' else 1/20))*bound(k)/s)
    L=[k for k in cnt if k[0] in 'ic'];S=[k for k in cnt if k[0] not in 'ic']
    f=lambda e:(max(e[k] for k in L),max(e[k] for k in S),sum(cnt[k]*e[k] for k in cnt)*1.001)
    print(kap,"per kind: %.3g %.3g %.3g"%f(e)," with m=1/15,1/20: %.3g %.3g %.3g"%f(e2), max(S,key=lambda k:e[k]))
