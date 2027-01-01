# single inequalities of Lemma 2 and section 4, step 3, on a window, real SU(2), pushed by random search
import numpy as np, math
from geom import *
from torus import qm,cj,ex,lg,nrm,nz
R=Region(2); P=defaultdict(Fr)
for w,c in face_paths(R).items(): P[reduce_word(w)]+=c
ws=[to_links(R,w)[0] for w in P]; wt=np.array([float(c) for c in P.values()]); L=max(map(len,ws))
idx=np.zeros((len(ws),L),int); sg=np.zeros((len(ws),L))
for i,w in enumerate(ws):
    for j,(l,s) in enumerate(w): idx[i,j]=l; sg[i,j]=s
SQ=np.array([[l for l,s in w] for w in R.sqw]); SS=np.array([[s for l,s in w] for w in R.sqw])
def prod(v,ix,s):
    q=ex(v[ix[:,0]]*s[:,0,None])
    for j in range(1,ix.shape[1]): q=qm(q,ex(v[ix[:,j]]*s[:,j,None]))
    return q
def fix(v0,f,it=8):    # shift the crossing links until the mean of the path products is real
    v=v0.copy()
    for _ in range(it):
        r=(wt[:,None]*prod(f(v),idx,sg)).sum(0)[1:]; v[R.cross]-=r
    return v,nrm(r)
e2=lambda s:((s.sum(1))**2-(s**2).sum(1))/2
mr=lambda v:(wt[:,None]*(v[idx]*sg[...,None]).sum(1)).sum(0)
rng=np.random.default_rng(5)
# Lemma 2
worst={}
for n in(2,3,4,8):
    X=rng.normal(size=(400000,n,3)); X[::2,:,2]=0; 
    if n==2: X[::4,0]=[1,0,0]; X[::4,1]=[0,1,0]
    ln=rng.uniform(0,1,size=(400000,n)); X=nz(X)*ln[...,None]; X*= (.15/ln.sum(1))[:,None,None]
    q=ex(X[:,0])
    for j in range(1,n): q=qm(q,ex(X[:,j]))
    worst[n]=(nrm(lg(q)-X.sum(1))/e2(nrm(X))).max()
print("Lemma 2: largest |log - sum| / sum|Xi||Xj| at total length 0.15:",worst,"(1.1 allowed)")
res=dict(curl=0,mean=0,w=0)
import lin
B=[lin.lp(lin.R2,[q for q in lin.R2.cross if lin.R2.j(q)==k][0],lin.m)[1] for k in range(4)]
def trial(u,b):
    u,r1=fix(u,lambda v:v); W=lambda v:lg(qm(qm(ex(u/2),ex(v)),ex(u/2)))
    b,r2=fix(b,W); w=W(b); assert max(r1,r2)<1e-11,(r1,r2)
    nu,nb,nw=nrm(u),nrm(b),nrm(w); ew=1.1*(nu*nb+nu**2/4)
    o={}
    o['w']=(nrm(w-u-b)[ew>1e-12]/ew[ew>1e-12]).max() if (ew>1e-12).any() else 0
    aW=nrm(lg(prod(w,SQ,SS))); aU=nrm(lg(prod(u,SQ,SS)))
    c=nrm((b[SQ]*SS[...,None]).sum(1)); rhs=aW+aU+1.1*e2(nw[SQ])+1.1*e2(nu[SQ])+ew[SQ].sum(1)
    o['curl']=(c/rhs).max(); o['curlex']=(np.maximum(c-aW-aU,0)/(rhs-aW-aU)).max()
    sw,su=nw[idx]*(sg!=0),nu[idx]*(sg!=0)
    m=(wt*(1.1*e2(sw)+1.1*e2(su)+(ew[idx]*(sg!=0)).sum(1)+sw.sum(1)**3/6+su.sum(1)**3/6)).sum()
    o['mean']=nrm(mr(b))/m; o['len']=sw.sum(1).max()
    return o
best={}
for q in range(200):
    amp=10**rng.uniform(-3.5,-2)
    def fld():
        k=rng.integers(3)
        if k==0: return rng.normal(size=(459,3))
        if k==1: return sum(B[i][:,None]*rng.normal(size=3) for i in range(4))
        d=rng.normal(size=(4,3)); return d[[a for x,a in R.links]]+.3*rng.normal(size=(459,3))
    b=amp*nz(fld())*rng.uniform(.3,1); u=amp*rng.uniform(0,1)*nz(fld())
    o=trial(u,b)
    for k,v in o.items(): best[k]=max(best.get(k,0),v)
print("largest quotient left side / allowed side:",{k:round(float(v),4) for k,v in best.items()})
# push the mean: gradient-free ascent
b=3e-3*nz(rng.normal(size=(459,3))); u=0*b; f=trial(u,b)['mean']
for s in range(500):
    d=rng.normal(size=(459,3))*(rng.random((459,1))<.1); b2=b+1.5e-3*d; b2*=3e-3/np.maximum(nrm(b2)[:,None],3e-3)
    g=trial(u,b2)['mean']
    if g>f: f,b=g,b2
print("mean, pushed:",f)
