# sec. 7 witness: bad block B whose wall towards the good block carries links -1 (all links of the layer z0=-1 that lie in it), everything else 1. Are the eight averages of B still exactly 1?
from fractions import Fraction as F
from itertools import product, permutations
S=list(product((-1,0,1),repeat=4))
def sg(p,i): return -1 if i!=0 and p[0]==-1 else 1           # sign of the internal link (p,i) of B
go=lambda p,a,k=1: tuple(p[j]+(k if j==a else 0) for j in range(4))
def M(z):
    o=set(permutations([a for a in range(4) if z[a]])); t=F(0)
    for a in o:
        p=(0,0,0,0); s=1
        for i in a:
            q=go(p,i,z[i]); s*=sg(min(p,q),i); p=q
        t+=s
    return t/len(o)
for i in range(4):
    for e in (1,-1):
        V=F(0)
        for z in S:
            s=1; p=z                                          # straight part inside B, from z to the wall in direction e
            while p[i]!=e: q=go(p,i,e); s*=sg(min(p,q),i); p=q
            V+=M(z)*s
        print("face in direction %+d%d: mean over the paths = %s"%(e,i,V/81))
