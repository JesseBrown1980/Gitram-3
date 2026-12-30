from adv import *
from own_num import nu2s,al
L=Lat(4,2); B=Lab(L); rng=np.random.default_rng(3); X=1/1100
for fld in ('random1','flux2'):
    U=jnp.array(np.load('../given/lab/bg_%s.npz'%fld)['U'].reshape(-1,4,4)); st=B.prep(U); C=st['C']; RU=L.tau_rot(U); A0=B.A(U,C,RU)
    def y_of(z):
        y=jnp.zeros((L.nbk,4,3))
        for _ in range(8): y=y-jnp.linalg.solve(A0,B.g(U,C,z+L.tau(RU,y))[...,None])[...,0]
        return y
    unit=lambda v: v/jnp.maximum(jnp.linalg.norm(v,axis=-1,keepdims=True),1e-300)
    n1=unit(jnp.array(rng.normal(size=3))); J=lambda z: n1@y_of(z)[0,0]; g=jax.jit(jax.value_and_grad(J)); best=0
    for s in range(3):
        z=B.P(st,jnp.array(rng.normal(size=(L.ns,4,3)))); z=z*X/float(jnp.linalg.norm(z,axis=-1).max())
        for it in range(60):
            v,d=g(z); a=z+L.tau(RU,y_of(z)); Xa=float(jnp.linalg.norm(a,axis=-1).max()); q=float(jnp.linalg.norm(y_of(z)[0,0]))/(nu2s*Xa*float(jnp.linalg.norm(z,axis=-1).max())/al); best=max(best,q)
            z=B.P(st,X*unit(z/X+.7*unit(d))); z=z*X/float(jnp.linalg.norm(z,axis=-1).max())
    print(fld,'lift |y|/(E|P|^2 X|z|/alpha) largest %.4f'%best,flush=True)
