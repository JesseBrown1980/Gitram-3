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
