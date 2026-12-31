import cc, const, math, itertools, numpy as np
from geom import *
XA=0.007086
# exact fixed point of the lift
def lift(R=1/170,B=480.):
    X=R
    e=1057/54*(1.01/B)**2;x=1-e;q=2*e/(2*x-e);Lb=2*e+(1-x+e)*q+q*q/2
    for _ in range(80): X=R+5321/81*R*R/2/(1-Lb-635/81*X)
    return X
X=lift(); print('lift',X)
out,V=cc.run(Xinv=1/(X*(1+1e-10)),KJ=373.9)
for k in ('alpha','Y','theta_f','theta_c','muU','muW','dmu','gamma_int','gamma_cr','loss2','loss3','q','twobytwo','inj','c_int','c_cr','sd_link','c_corner','c_face','c_inside','sd_sq'): print(k,out[k])
# the coarser rules of the draft for the other two classes, my own code: one-window bound of |xi_hat|, largest over the views, X and SC for crossing links
kl,ks=out['_k']; X=V['X']; B=480.; DB=1.01/B; DW=1.01/72; nrm=V['nrm']; omrow=V['omrow']; cen=V['cen']
SI=math.sqrt(out['c_int']); SC=math.sqrt(out['c_cr']); YF=out['Yp']
dev=lambda x,a: .5*((0 if a==0 else abs(x[0]-1.5))+sum(abs(x[j]) for j in (1,2,3) if j!=a))
wc=lambda x: (0,0,0,0) if x[0]<=1 else (3,0,0,0)
def fl(x,a,b):
    xa,xb,xab=add(x,a),add(x,b),add(add(x,a),b); l=[(x,a),(xa,b),(xab,None),(x,b)]
    side={x:[((x,a),(xa,b)),((x,b),(xb,a))],xab:[((xa,b),(x,a)),((xb,a),(x,b))],xa:[((x,a),(x,b)),((xa,b),(xb,a))],xb:[((x,b),(x,a)),((xb,a),(xa,b))]}
    best=9e9
    for c,ss in side.items():
        t=sum((dev(*p)+2*dev(*q))*DW*math.sqrt(kl[p])+dev(*q)*DW*math.sqrt(kl[q]) for p,q in ss)
        y=tuple(u-v for u,v in zip(c,wc(c))); t+=2/72*X*nrm(omrow(y)) if any(y) else 0
        best=min(best,t)
    return best
face=[]; ins={}
for (x,ab),k in ks.items():
    a,b=ab
    if a==0 and x[0]==1: face.append(math.sqrt(k)+fl(x,a,b)+X*(4*SC+4*SI+4*YF)+4/B*(SC+YF)+(5*DB+4/B)*YF)
print('face as in the draft',max(face)**2)
best=0
for x in itertools.product((-1,0,1),repeat=4):
    for a,b in itertools.combinations(AX,2):
        if x[a]<1 and x[b]<1:
            v=[]
            for mu in AX:
                for s in (0,3):
                    y=list(x); y[0],y[mu]=y[mu],y[0]; y[0]+=s; sw={0:mu,mu:0}; ax=tuple(sorted(sw.get(t,t) for t in (a,b))); v.append((tuple(y),ax))
            one=1/sum(1/ks[t] for t in v); best=max(best,math.sqrt(one)+max(fl(t[0],*t[1]) for t in v)+(8*X+4/B)*SI)
print('inside as in the draft',best**2)
