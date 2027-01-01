# own flat weighted problem, one component: smallest value of curl[e^phi eta].curl[e^-phi eta]/|eta|^2. Several weights phi, also phi = -dist(D_f) for D_f = every second block. float.
import numpy as np, sys
from itertools import product
from scipy.sparse.linalg import LinearOperator, eigsh
from ineq import build
LB=int(sys.argv[1]); rates=[float(t) for t in sys.argv[2].split(",")]
n=3*LB; rng=np.random.default_rng(0)
g=np.indices((n,)*4); B=g//3; z=g%3-1
cross=np.stack([z[a]==1 for a in range(4)],-1)
links,_,_,_,_,D=build([(0,0,0,0)])
DP=np.linalg.pinv(D.astype(float))@D; PB=np.eye(216)-DP        # projector on ker div
base=np.array([p+(a,) for p,a in links])
idx=np.array([[(3*np.array(b+(0,))+t) for t in base] for b in product(range(LB),repeat=4)]); IX=tuple(idx[...,i] for i in range(5))
blk=np.ravel_multi_index(tuple(B),(LB,)*4)
def proj(f):
    f=f.copy(); f[IX]=f[IX]@PB
    for a in range(4):
        m=np.bincount(blk.ravel(),(f[...,a]*cross[...,a]).ravel(),LB**4)/27; f[...,a]-=cross[...,a]*m[blk]
    return f
r=lambda f,a,k=1: np.roll(f,-k,axis=a)
def A(b):
    o=np.zeros_like(b)
    for a in range(4):
        for c in range(a+1,4):
            F=b[...,a]+r(b[...,c],a)-r(b[...,a],c)-b[...,c]
            o[...,a]+=F-r(F,c,-1); o[...,c]+=r(F,a,-1)-F
    return o
def spread(phiB,phiF):  # values on blocks and on faces (block, direction) -> links
    o=np.empty((n,)*4+(4,))
    for a in range(4): o[...,a]=np.where(cross[...,a],phiF[...,a][tuple(B)],phiB[tuple(B)])
    return o
def dist(S):   # distance (sum of coordinate distances, torus) from a set of blocks, on blocks and face midpoints
    pts=np.array(S); bl=np.indices((LB,)*4).astype(float)
    def dd(x): 
        best=np.full(x.shape[1:],1e9)
        for p in pts:
            t=np.abs(x-p.reshape(4,1,1,1,1)); t=np.minimum(t,LB-t).sum(0); best=np.minimum(best,t)
        return best
    F=np.stack([dd(bl+.5*np.eye(4)[a].reshape(4,1,1,1,1)) for a in range(4)],-1)
    return dd(bl),F
def low(mu,ph):
    e=np.exp(mu*ph); N=n**4*4; c=17.
    def op(v):
        f=proj(v.reshape(e.shape)); w=.5*(e*A(f/e)+A(e*f)/e); return proj(c*f-w).ravel()
    return c-eigsh(LinearOperator((N,N),matvec=op,dtype=float),k=1,which="LA",tol=1e-5)[0][0]
allb=list(product(range(LB),repeat=4))
sets={"one block":[(0,0,0,0)]}
if LB%2==0: sets["every second block"]=[b for b in allb if sum(b)%2==0]
sets["random third"]=[b for b in allb if rng.random()<.33]
sets["layer x0=0"]=[b for b in allb if b[0]==0]
if LB%2==0: sets["layers x0 even"]=[b for b in allb if b[0]%2==0]
print("unweighted %.4f"%low(0,spread(*dist([(0,0,0,0)]))))
for nm,S in sets.items():
    ph=spread(*dist(S)); print("%-20s"%nm," ".join("mu=%.2f: %.4f"%(mu,low(mu,ph)) for mu in rates),flush=True)
