"""is the turn between the window frame and the radial frames at most t = 2 * (largest sum of h along a path of the face)?  all faces of the box, angle 1/3000"""
import numpy as np, itertools as it
B=3000.
def h(x,a,c):
    d=np.abs(x-c).astype(float); d[:,a]=np.maximum(d[:,a],np.abs(x[:,a]+1-c[a])); s=d.sum(1); A=(s*s-(d*d).sum(1))/2; return 1.001*(s-d[:,a])/(2*B)/(1-(A/B)**2/2)
E=np.eye(4,dtype=int)
for c in ((1,0,0,0),(0,0,0,0),(1,1,0,0)):
    c=np.array(c); R=[range(-4,5+(c[j]==1)) for j in range(4)]; worst=0; worst_part=0; rel=0
    for mu in range(4):
        oth=[j for j in range(4) if j!=mu]; f=np.array([b for b in it.product(*R) if b[mu]+1 in R[mu]])*3
        cache={}
        def H(p,a):
            k=(tuple(p),a)
            if k not in cache: cache[k]=h(f+np.array(p),a,c)
            return cache[k]
        def best(p,q):
            """largest sum of h over shortest paths p -> q"""
            p=np.array(p); q=np.array(q); M={tuple(p):np.zeros(len(f))}; d=q-p; n=abs(d).sum()
            pts=sorted(it.product(*[range(0,abs(t)+1) for t in d]),key=sum); sg=np.sign(d)
            for z in pts[1:]:
                x=p+sg*np.array(z); m=None
                for a in range(4):
                    if z[a]: 
                        y=x-sg[a]*E[a]; v=M[tuple(y)]+H(y if sg[a]>0 else x,a); m=v if m is None else np.maximum(m,v)
                M[tuple(x)]=m
            return M[tuple(q)]
        o=np.zeros(4,int); top=np.zeros(len(f))
        for z in it.product((-1,0,1),repeat=4):
            z=np.array(z); s=best(o,z)+sum(H(z+k*E[mu],mu) for k in range(3))+best(3*E[mu]+z,3*E[mu]); top=np.maximum(top,s)
        t=2*top; b1,b2=E[mu],2*E[mu]
        for y in it.product((-1,0,1),repeat=3):
            x=E[mu].copy(); x[oth]=y; x2=x+E[mu]; S=lambda v: np.maximum(best(b1,v),H(b1,mu)+best(b2,v)); turn=2*(np.maximum(S(x),S(x2))+H(x,mu)/2); worst=max(worst,(turn/t).max())
    print('centre',c,'largest turn / t over all faces and crossing links: %.4f'%worst,flush=True)
