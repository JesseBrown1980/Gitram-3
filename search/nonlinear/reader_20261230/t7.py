"""adversary for the ratio of Theorem 1: smallest (D2L-F^2/8)[a,a]/(s1|a_int|^2+s2|a_cr|^2)"""
from adv import *
import sys
seed=int(sys.argv[1]); mode=sys.argv[2]; rounds=int(sys.argv[3]); steps=int(sys.argv[4])
L=Lat(4,2); B=Lab(L); rng=np.random.default_rng(seed); d=1/36
s1,s2=12769/1080000+.02,1/400
def start(mode):
    if mode=='rand': return jnp.array(rng.normal(size=(L.ns,4,3))*.01)
    k=2*np.pi/6; x=L.sites; f=0
    for _ in range(4):
        q=rng.integers(-1,2,size=4); f=f+np.cos(k*(x@q)+rng.uniform(0,6.28))[:,None,None]*rng.normal(size=(1,4,3))
    return jnp.array(f*.01)
b=rescale(L,start(mode),d); a=None; best=None; rho=14.
def ratio(st,a,rho):
    for _ in range(6):
        w,v=B.lowest(st,rho*s1,rho*s2,v0=a,tol=1e-5); a=jnp.array(v[0]); i=float(jnp.sum((a*B.mask)**2)); M=s1*i+s2*(1-i)
        new=rho+w[0]/M
        if abs(new-rho)<1e-3*abs(rho): return new,a,i
        rho=new
    return rho,a,i
obj=jax.jit(jax.value_and_grad(lambda b,a,R: -B._Q(qe(b*d/angp(L,qe(b))),a,R))); tr=jax.jit(L.tau_rot)
for r in range(rounds+1):
    W=qe(rescale(L,b,d)); st=B.prep(W); rho,a,i=ratio(st,a,rho)
    print(r,'smallest ratio %.3f'%rho,'internal share of the mode %.3f'%i,'max|mu| %.4f'%float(jnp.linalg.norm(st['mu'],axis=-1).max()),'residual |DL| max %.4f'%float(abs(jax.grad(lambda x:B.lag(W,st['C'],st['mu'],x))(B.zero)).max()),flush=True)
    if best is None or rho<best: best=rho; np.savez('ratio_%s_%d.npz'%(mode,seed),U=np.array(W),a=np.array(a))
    if r==rounds: break
    R=tr(W); m=v2=0; sc=float(jnp.sqrt(jnp.mean(b*b)))
    for t in range(1,steps+1):
        val,g=obj(b,a,R); m=.9*m+.1*g; v2=.99*v2+.01*g*g; b=b+.05*sc*(m/(1-.9**t))/(jnp.sqrt(v2/(1-.99**t))+1e-30)
