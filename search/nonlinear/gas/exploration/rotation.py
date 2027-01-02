"""Exact check (fractions) of the counterexample of 2 January 2027 to section 6 of Draft 10: turning all crossing links of a face by one rotation does not turn the average by it.
Blocks of 3^4 sites, axis 0; first line no gauge, second the gauge i on the source sites of the face (flat field, average 1), third a random based gauge (flat field)."""
from fractions import Fraction as Q
from itertools import product, permutations
import random
random.seed(5)
def mul(a,b): return (a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3],a[0]*b[1]+a[1]*b[0]+a[2]*b[3]-a[3]*b[2],a[0]*b[2]-a[1]*b[3]+a[2]*b[0]+a[3]*b[1],a[0]*b[3]+a[1]*b[2]-a[2]*b[1]+a[3]*b[0])
inv=lambda a:(a[0],-a[1],-a[2],-a[3])
def unit():
    x=[random.randint(-3,3) for _ in range(3)]; n=1+sum(t*t for t in x)        # Cayley
    return (Q(2-n,n),)+tuple(Q(2*t,n) for t in x)
one=(Q(1),Q(0),Q(0),Q(0))
def mean(link,rot):
    tot=[Q(0)]*4
    for z in product((-1,0,1),repeat=4):
        ax=[i for i in range(4) if z[i]]; os=list(permutations(ax))
        for o1 in os:
            for o2 in os:
                p=(0,)*4; g=one
                for i,s in [(i,z[i]) for i in o1]+[(0,1)]*3+[(i,-z[i]) for i in reversed(o2)]:
                    y=tuple(t+(s if j==i else 0) for j,t in enumerate(p))
                    g=mul(g,rot) if (p[0],y[0])==(1,2) else g
                    g=mul(g,link(p,y)); p=y
                for k in range(4): tot[k]+=g[k]/(81*len(os)**2)
    return tuple(tot)
rot=(Q(3,5),Q(0),Q(4,5),Q(0))
i=(Q(0),Q(1),Q(0),Q(0))
print('no gauge        ',mean(lambda p,y:one,rot))
h=lambda p:i if p[0]==1 and max(map(abs,p))<=1 else one
print('gauge i on face ',mean(lambda p,y:mul(h(p),inv(h(y))),rot),' without rotation',mean(lambda p,y:mul(h(p),inv(h(y))),one))
G={}
def r(p):
    if p in((0,0,0,0),(3,0,0,0)): return one
    return G.setdefault(p,unit())
m=mean(lambda p,y:mul(r(p),inv(r(y))),rot)
print('random gauge    ',[float(t) for t in m],'norm^2',float(sum(t*t for t in m)))
