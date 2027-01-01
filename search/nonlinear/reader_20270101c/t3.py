# single second-order terms on real fields: curl of b and mean of b against the bounds, and a search for ratios above 6
from t2 import *
import scipy.sparse as sp
Cm=sp.load_npz('torC.npz');Mm=sp.load_npz('torM.npz');Dm=sp.load_npz('torD.npz')
def framesum(U,r,C):  # curl of b around a square across at most one face, and the mean: carried into the frame of the first block by C_f
    # here U has C_f=1-ish? do it exactly: gauge everything so that C=1 is not possible on a torus; use only lengths of sums with Ad(C_f)
    pass
best=0
n=e[2]; rng=np.random.default_rng(11)
x=raw['c3'][:-1].reshape(t.N,4,1)
others=[raw[k][:-1].reshape(t.N,4,1) for k in('c2','c1','c0','i3')]
fl=flatU()
for dW in(1/1300,1/300):
  for eps in(0.003,0.01,0.03,0.1):
    R_=[]
    for q in range(6):
        p=sum(o*np.append(rng.normal(size=2),0) for o in others) if q%2 else rng.normal(size=(t.N,4,3))*np.array([1,1,0])
        p=p/abs(p).max()
        C=nz(t.V(fl)); R=t.winframe(fl)
        W,s=scale_to(lambda s:t.match(fl,build(fl,s*(x*n+eps*p),C,R),C,R),dW,dW); o,z,r=analyse(t,fl,W); R_.append(max(o['z_cr']))
    print("dW 1/%d eps %.3f ratios z/S:"%(1/dW,eps),np.round(R_,5),flush=True)
