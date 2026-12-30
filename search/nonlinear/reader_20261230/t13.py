"""Theorem 2: lowest quotient of D2F(z)[w,w] at |z|_inf = r, z pushed by conditional gradient"""
from adv import *
import sys
L=Lat(4,2); B=Lab(L); fld=sys.argv[1]; r=float(sys.argv[2]); rng=np.random.default_rng(int(sys.argv[3]))
U=jnp.array(np.load('../given/lab/bg_%s.npz'%fld)['U'].reshape(-1,4,4)); stU=B.prep(U); C=stU['C']; RU=L.tau_rot(U)
A0=B.A(U,C,RU); unit=lambda v: v/jnp.maximum(jnp.linalg.norm(v,axis=-1,keepdims=True),1e-300)
G=lambda a: B.g(U,C,a); S=lambda a: L.S(qm(U,qe(a))); tau=lambda y: L.tau(RU,y)
def Am(a): return jnp.stack([jax.jvp(G,(a,),(tau(jnp.zeros((L.nbk,4,3)).at[...,i].set(1.)),))[1] for i in range(3)],-1)
def y_of(z):
    y=jnp.zeros((L.nbk,4,3))
    for _ in range(12): y=y-jnp.linalg.solve(A0,G(z+tau(y))[...,None])[...,0]
    return y
def mu(a,A):
    gS=jax.grad(S)(a); r=jax.vjp(tau,jnp.zeros((L.nbk,4,3)))[1](gS)[0]; return jnp.linalg.solve(jnp.swapaxes(A,-1,-2),r[...,None])[...,0]
def form(a,w):          # identity (1) of DRAFT.md: (D2Phi - mu D2G)(a)[a',a']
    A=Am(a); m=mu(a,A); a1=w-tau(jnp.linalg.solve(A,jax.jvp(G,(a,),(w,))[1][...,None])[...,0])
    f=lambda x: S(x)-jnp.sum(m*G(x)); return jnp.sum(a1*jax.jvp(jax.grad(f),(a,),(a1,))[1])
def hv(a,A,m,w):
    D=lambda w: w-tau(jnp.linalg.solve(A,jax.jvp(G,(a,),(w,))[1][...,None])[...,0])
    f=lambda x: S(x)-jnp.sum(m*G(x)); h=jax.jvp(jax.grad(f),(a,),(D(w),))[1]
    # transpose of D
    t=jax.vjp(tau,jnp.zeros((L.nbk,4,3)))[1](h)[0]; e=jnp.linalg.solve(jnp.swapaxes(A,-1,-2),t[...,None])[...,0]; return h-jax.vjp(G,a)[1](e)[0]
hv=jax.jit(hv); Amj=jax.jit(Am); muj=jax.jit(mu); yj=jax.jit(y_of); wt=jnp.where(B.mask,1/100,1/1000)
gz=jax.jit(jax.grad(lambda z,w: form(z+tau(y_of(z)),w)))
def low(a,rho,v0=None):
    A=Amj(a); m=muj(a,A); sh=B.zero.shape; n=L.ns*12
    def mv(x):
        x=jnp.array(x.reshape(sh)); p=B.P(stU,x); return np.array(B.P(stU,hv(a,A,m,p)-rho*wt*p)+30*(x-p)).reshape(-1)
    w,v=sla.eigsh(sla.LinearOperator((n,n),matvec=mv,dtype=float),k=1,which='SA',v0=v0,tol=1e-6,ncv=40); return w[0],v[:,0]
z=B.P(stU,jnp.array(rng.normal(size=(L.ns,4,3)))); z=z*r/float(jnp.linalg.norm(z,axis=-1).max()); v=None
for k in range(4):
    a=z+tau(yj(z)); w,v=low(a,0.,v); vv=jnp.array(v.reshape(L.ns,4,3)); i=float(jnp.sum((vv*B.mask)**2))
    print(fld,'|z|=%.3g'%r,'|a|max %.4g'%float(jnp.linalg.norm(a,axis=-1).max()),'constraint %.0e'%float(abs(G(a)).max()),'lowest eigenvalue D2F %.5f'%w,'internal share %.3f'%i,flush=True)
    d=B.P(stU,gz(z,vv)); z=B.P(stU,-unit(d)); z=z*r/float(jnp.linalg.norm(z,axis=-1).max())
rho=40.
for _ in range(5):
    w,v=low(a,rho,v); vv=jnp.array(v.reshape(L.ns,4,3)); i=float(jnp.sum((vv*B.mask)**2)); rho+=w/(i/100+(1-i)/1000)
print('smallest quotient against (1/100,1/1000): %.2f'%rho,'internal share %.3f'%i)
