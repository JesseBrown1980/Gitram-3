import numpy as np
from mine import *
rng=np.random.default_rng(1)
# gates of my own code
U=haar(rng,(4,24))
g=haar(rng,(4,8))
UG=np.stack([qmul(qmul(g[:,A[l]],U[:,l]),conj(g[:,B[l]])) for l in range(24)],1)
for E in (4,6):
    o,t=orbits(E); st=sum(k*int(np.prod([ninv([n[i] for i in range(24) if n[i] and x in (A[i],B[i])]) for x in range(8)])) for n,k in o)
    print(E,'sets',t,'orbits',len(o),'states',st)
    err=max(abs(rho(n,U)-rho(n,UG)).max() for n,k in o); print(' gauge invariance',err)
    # norm: Haar mean of rho = number of states
    H=haar(rng,(20000,24)); 
    for n,k in o[:60:9]: print('  mean over Haar',rho(n,H).mean(),'states',int(np.prod([ninv([n[i] for i in range(24) if n[i] and x in (A[i],B[i])]) for x in range(8)])))
sg=twist_signs((1,0,1))
s=plaq(U)
for l in range(24):
    S=staple(U,l,sg); a=qmul(U[:,l],S)[:,0]; b=sum(sg[p]*s[:,p] for p,_,_ in ST[l]); assert abs(a-b).max()<1e-12
print('staples ok, plaquettes per link',{len(x) for x in ST})
