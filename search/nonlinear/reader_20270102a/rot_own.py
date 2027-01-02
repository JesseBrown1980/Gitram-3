# Own check of the counterexample (part I). Whole numbers: quaternions as integer 4-vectors with a common denominator.
# (1) flat field W=h_x h_y^-1 with h=i on the 27 source sites; (2) the same with h arbitrary +-1,+-i,+-j,+-k at all non-centres; all four directions.
import random
from geo import face_paths
def m(a,b): return (a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3],a[0]*b[1]+a[1]*b[0]+a[2]*b[3]-a[3]*b[2],a[0]*b[2]-a[1]*b[3]+a[2]*b[0]+a[3]*b[1],a[0]*b[3]+a[1]*b[2]-a[2]*b[1]+a[3]*b[0])
c=lambda a:(a[0],-a[1],-a[2],-a[3])
I=(0,1,0,0); ONE=(1,0,0,0)
Q=[tuple(s*(k==j) for k in range(4)) for j in range(4) for s in (1,-1)]
def test(mu,h,rot,den):
    cen2=tuple(3*(k==mu) for k in range(4)); tot=[0]*4; tot0=[0]*4; paths=set()
    for w,L in face_paths(mu):
        g=ONE; g0=ONE; s=0
        x=[0]*4
        for (site,i),sg in L:
            y=list(site); y[i]+=1; y=tuple(y)
            W=m(h(site),c(h(y)))
            cross=(i==mu and site[mu]==1)
            if sg==1:
                g0=m(g0,W)
                if cross: g=m(g,rot); s+=1
                g=m(g,W)
            else: g0=m(g0,c(W)); g=m(g,c(W)); assert not cross
        assert s==1
        W_=w*46656; assert W_.denominator==1
        for k in range(4): tot[k]+=int(W_)*g[k]; tot0[k]+=int(W_)*g0[k]
        paths.add(g)
    return [t/46656/den for t in tot],[t/46656 for t in tot0],len(paths)
rot,den=(3,0,4,0),5      # e^{s j}, cos s=3/5, sin s=4/5
for mu in range(4):
    src=lambda p:I if p[mu]==1 and all(abs(t)<=1 for t in p) else ONE
    print("mu",mu,"h=i on the source sites: mean of turned field",test(mu,src,rot,den)," proposed",[x/den for x in rot])
random.seed(3); G={}
def hh(p):
    if p in ((0,0,0,0),(3,0,0,0)): return ONE
    return G.setdefault(p,random.choice(Q))
print("random based gauge, mu 0:",test(0,hh,rot,den))
