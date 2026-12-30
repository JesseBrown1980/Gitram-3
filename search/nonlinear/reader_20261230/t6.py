"""adversary for Theorem 1 on the torus of side six: alternate lowest mode and field"""
from adv import *
import sys
seed=int(sys.argv[1]); mode=sys.argv[2]; rounds=int(sys.argv[3]); steps=int(sys.argv[4])
L=Lat(4,2); B=Lab(L); rng=np.random.default_rng(seed); d=1/36
s1,s2=12769/1080000+.02,1/400
if mode=='rand': b=jnp.array(rng.normal(size=(L.ns,4,3))*.01)
elif mode=='smooth':
    k=2*np.pi/6; x=L.sites; f=0
    for _ in range(4):
        q=rng.integers(-1,2,size=4); f=f+np.cos(k*(x@q)+rng.uniform(0,6.28))[:,None,None]*rng.normal(size=(1,4,3))
    b=jnp.array(f*.01)
b=rescale(L,b,d); a=None; best=None
J=lambda W,a: -B.Q(W,a)
obj=jax.jit(jax.value_and_grad(lambda b,a,R: -B._Q(qe(b*d/angp(L,qe(b))),a,R)))
tr=jax.jit(L.tau_rot)
for r in range(rounds):
    W=qe(rescale(L,b,d)); st=B.prep(W); w,v=B.lowest(st,v0=a,tol=1e-5); a=jnp.array(v[0]); ii=float(jnp.sum((a*B.mask)**2))
    print(r,'lowest eigenvalue of D2L-F2/8: %.5f'%w[0],'internal share %.3f'%ii,'max|mu| %.4f'%float(jnp.linalg.norm(st['mu'],axis=-1).max()),'angle 1/%.4f'%(1/maxangle(L,W)),flush=True)
    if best is None or w[0]<best[0]: best=(w[0],W); np.savez('adv_%s_%d.npz'%(mode,seed),U=np.array(W),a=np.array(a))
    R=tr(W); m=v2=0; sc=float(jnp.sqrt(jnp.mean(b*b)))
    for t in range(1,steps+1):
        val,g=obj(b,a,R); m=.9*m+.1*g; v2=.99*v2+.01*g*g; b=b+.05*sc*(m/(1-.9**t))/(jnp.sqrt(v2/(1-.99**t))+1e-30)
W=qe(rescale(L,b,d)); st=B.prep(W); w,v=B.lowest(st,v0=a,tol=1e-5)
print('final',w[0]); 
if w[0]<best[0]: np.savez('adv_%s_%d.npz'%(mode,seed),U=np.array(W),a=np.array(v[0]))
