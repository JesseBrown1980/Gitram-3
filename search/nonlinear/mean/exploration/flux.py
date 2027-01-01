# first order: link logs in averaged radial frames = signed chains of plaquettes; the mismatch of a mean condition as an l1 norm of a chain
import numpy as np, math, itertools
from collections import defaultdict
from functools import lru_cache
@lru_cache(None)
def mult(n): 
    r=math.factorial(sum(n))
    for k in n: r//=math.factorial(k)
    return r
def link_chain(d,a):
    """log of link (x,a), x = x0 + d, transported: dict plaquette(x_low rel to x0, min axis, max axis) -> coefficient (sum of signed plaquettes)"""
    d=list(d); s=[1 if d[j]>0 or (d[j]==0) else -1 for j in range(4)]
    if d[a]>=0: far=[abs(v) for v in d]; far[a]+=1; sa=1; orient=1
    else: far=[abs(v) for v in d]; sa=-1; orient=-1          # link runs toward x0: far end is x, near x+e_a
    s[a]=sa; tot=mult(tuple(far)); out=defaultdict(float); na=far[a]
    rng=[range(0,f+1) for f in far]
    for q in itertools.product(*rng):
        if q[a]==0: continue                                   # path point q includes the chosen a-step
        for j in range(4):
            if j==a or q[j]+1>far[j]: continue
            q2=list(q); q2[j]+=1; pr=mult(tuple(q))*mult(tuple(far[i]-q2[i] for i in range(4)))/tot*q[a]/na
            # plaquette spanned by (q-e_a) , e_a, e_j in reflected coordinates
            lo=[q[i]-(1 if i==a else 0) for i in range(4)]
            c=[s[i]*lo[i] for i in range(4)]
            for i in (a,j):
                if s[i]<0: c[i]-=1
            A,J=min(a,j),max(a,j); sg=orient*s[a]*s[j]*(1 if (a,j)==(A,J) else -1)
            out[(tuple(c),A,J)]+=sg*pr
    return out
if __name__=='__main__':
    c=link_chain((2,1,0,0),0); print(sum(abs(v) for v in c.values()),dict(c)); c=link_chain((-2,1,1,0),0); print(sum(abs(v) for v in c.values()))
