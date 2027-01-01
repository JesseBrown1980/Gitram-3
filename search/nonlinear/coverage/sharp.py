# exploration (floating point): how sharp is 3+k?  flat background on a window: the extremal field of the linear programme, made into an SU(2) field whose linear path mean vanishes (the nonlinear average V_f is not matched here); without and with a random disturbance
import numpy as np
from lp import *
c0=(0,0,0,0); c1=(3,0,0,0); L=block_links(c0); L2=L+block_links(c1)+[((1,)+t,0) for t in product((-1,0,1),repeat=3)]
idx={l:i for i,l in enumerate(L2)}; n=len(L2); M=paths(); r=np.zeros(n)
for e,v in M.items(): r[idx[e]]+=v
eq=divergence(c0,idx,n)+divergence(c1,idx,n)+[r]
def qm(a,b):
    return np.array([a[0]*b[0]-a[1:]@b[1:],*(a[0]*b[1:]+b[0]*a[1:]+np.cross(a[1:],b[1:]))])
def ex(v):
    t=np.linalg.norm(v); return np.array([np.cos(t),*(np.sin(t)/t*v if t>1e-15 else v)])
cj=lambda q: q*np.array([1,-1,-1,-1])
ang=lambda q: np.arctan2(np.linalg.norm(q[1:]),q[0])
rng=np.random.default_rng(1)
for k in range(4):
    e=((1,)+tuple(int(j<k) for j in range(3)),0); v,res=solve(L2,eq,e); z=res.x
    for eps,noise in ((1/1300,0),(1/1300,.02),(1/300,.02)):
        # three components: the extremal field along one axis plus a random field of the slice, scaled to the largest curl
        Eq=np.array(eq); u,s,vh=np.linalg.svd(Eq); N=vh[np.sum(s>1e-9):].T
        R=N@(N.T@rng.normal(size=(n,3)))*noise; A=R*1.0; A[:,0]+=z
        A*=eps
        U={l:ex(A[idx[l]]) for l in L2}
        w=max(ang(qm(qm(qm(U[x,a],U[mv(x,a),b]),cj(U[mv(x,b),a])),cj(U[x,b]))) for x,a,b in squares(L2))
        print('kind',k,'noise',noise,'link/largest angle %.3f'%(np.linalg.norm(A[idx[e]])/w),'bound',3+k,'angle 1/%d'%round(1/w))
