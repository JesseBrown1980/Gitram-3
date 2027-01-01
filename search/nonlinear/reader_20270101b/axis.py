import numpy as np, itertools as it
from math import pi
import flat as F
si=1/np.sqrt(F.phi); pg=F.pos[F.eg]
ks=[np.array(k)*pi/2 for k in it.product((0,1,2),repeat=4) if list(k[1:])==sorted(k[1:])]
for mu in(0.01,0.1,0.5,1.0):
  for d in([1,0,0,0],[1,1,1,1]):
    lo=99;loss=0
    for k in ks:
        T0=F.T(k);H0=si[:,None]*T0*si[None,:];H0=(H0+H0.conj().T)/2
        w=np.exp(mu*pg@np.array(d)); H=si[:,None]*((1/w)[:,None]*F.T(k-1j*mu*np.array(d))*w[None,:])*si[None,:]; H=(H+H.conj().T)/2
        lo=min(lo,np.linalg.eigvalsh(H)[0]); loss=max(loss,np.linalg.eigvalsh(H0-H)[-1])
    print(mu,d,"lowest %.3f loss %.4f"%(lo,loss))
