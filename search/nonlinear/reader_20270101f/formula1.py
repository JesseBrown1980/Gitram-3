# attack on formula (1): one square, four links e^{X_i}, X_i(t)=X+tY+t^2 Z/2. float, exact derivatives by complex-free Taylor arithmetic of order 2.
import numpy as np
rng=np.random.default_rng(5)
def mul(p,r):
    return np.concatenate([(p[...,:1]*r[...,:1]-(p[...,1:]*r[...,1:]).sum(-1,keepdims=True)),p[...,:1]*r[...,1:]+r[...,:1]*p[...,1:]+np.cross(p[...,1:],r[...,1:])],-1)
class T2:   # truncated in two parameters t,u: coefficients 1,t,u,tu
    def __init__(s,a,b,c,d): s.c=(a,b,c,d)
    def __mul__(p,r):
        a,b,c,d=p.c; A,B,C,D=r.c
        return T2(mul(a,A),mul(a,B)+mul(b,A),mul(a,C)+mul(c,A),mul(a,D)+mul(b,C)+mul(c,B)+mul(d,A))
def expo(X,Y,Y2,Z):  # e^{X+tY+uY2+tuZ}
    pad=lambda v: np.concatenate([np.zeros(v.shape[:-1]+(1,)),v],-1)
    x=T2(pad(X),pad(Y),pad(Y2),pad(Z)); one=pad(X)*0; one[...,0]=1
    tot=T2(one,one*0,one*0,one*0); term=tot
    for k in range(1,14):
        term=term*x; term=T2(*[v/k for v in term.c]); tot=T2(*[a+b for a,b in zip(tot.c,term.c)])
    return tot
def evalf(P):   # P shape (...,4 links,4 kinds,3)
    X,Y,Y2,Z=[P[...,:,k,:] for k in range(4)]
    sg=np.array([1,1,-1,-1.])
    pr=None
    for i in range(4):
        e=expo(sg[i]*X[...,i,:],sg[i]*Y[...,i,:],sg[i]*Y2[...,i,:],sg[i]*Z[...,i,:]); pr=e if pr is None else pr*e
    th=np.arctan2(np.linalg.norm(pr.c[0][...,1:],axis=-1),pr.c[0][...,0])
    D2=-pr.c[3][...,0]                     # mixed second derivative of 1-Re
    w=np.linalg.norm(Y,axis=-1).sum(-1); w2=np.linalg.norm(Y2,axis=-1).sum(-1); z=np.linalg.norm(Z,axis=-1).sum(-1)
    return th,D2,w,w2,z,pr
def r_bil(P):
    th,D2,w,w2,z,_=evalf(P); return np.abs(D2)/(w*w2+np.sin(th)*z+1e-300)
def r_low(P):
    P=P.copy(); P[...,2,:]=P[...,1,:]
    th,D2,w,_,z,pr=evalf(P)
    # xi: P^{-1}P' ; |xi|=|P'|
    xi2=(pr.c[1]**2).sum(-1)
    return (xi2*np.cos(th)-D2)/(np.sin(th)*(w*w+z)+1e-300)
def attack(f,size,n=400,steps=3000):
    def cap(P):
        nx=np.linalg.norm(P[...,0,:],axis=-1,keepdims=True); P[...,0,:]*=np.minimum(1,size/nx); return P
    P=rng.normal(size=(n,4,4,3)); P[...,0,:]*=size; P=cap(P); P[:n//2,:,3,:]*=.0
    v=f(P); st=np.full(n,.5)
    for t in range(steps):
        sc=np.linalg.norm(P,axis=(1,3),keepdims=True)+1e-9
        Q=cap(P+st[:,None,None,None]*sc*rng.normal(size=P.shape)*rng.choice([0,1],size=(n,4,4,1),p=[.5,.5])*.5)
        w=f(Q); b=w>v; P[b]=Q[b]; v[b]=w[b]; st=np.where(b,np.minimum(st*1.3,1),st*.985); st=np.maximum(st,1e-4)
    return v.max()
for size in (.0005,.02,.15):
    print("links up to %.4f: bilinear bound reached %.5f ; lower bound reached %.5f (must be <= 1)"%(size,attack(r_bil,size),attack(r_low,size)),flush=True)
