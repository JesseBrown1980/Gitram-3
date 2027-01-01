import numpy as np, jax, jax.numpy as jnp, time
from su2 import *
np.set_printoptions(precision=3,suppress=True,linewidth=150)
L=Lat(3); rng=np.random.default_rng(1)
def rnd(scale,toron=0):
    A=rng.normal(size=(81,4,3))*scale
    C=qexp(jnp.array(A)); 
    if toron: C=qm(C,qexp(jnp.array(np.tile(np.array([0,0,1.0])*rng.uniform(.3,1.2,size=(4,1)),(81,1,1)))))
    return C
def gauge(C):
    h=rng.normal(size=(81,4)); h/=np.linalg.norm(h,axis=1,keepdims=True); h=jnp.array(h)
    return jnp.stack([qm(qm(h,C[:,a]),conj(h[L.bup[:,a]])) for a in range(4)],1)
for name,C in [("random 1/2500",gauge(rnd(1/2500/4))),("random 1/50",gauge(rnd(1/50/4))),("toron + random",rnd(1/2500/4,1)),("toron+random big",rnd(1/50/4,1))]:
    t=time.time(); b,n=L.solve(C); r=L.report(b,C); print(name,"grad",n,"time %.0f"%(time.time()-t)); print({k:(v if isinstance(v,float) else np.array(v)) for k,v in r.items()},flush=True)
