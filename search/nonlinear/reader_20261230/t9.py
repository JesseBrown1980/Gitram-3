"""Theorem 1 on the torus of coarse side four: field = adversarial side-6 field, periodically continued, plus noise; matrix-free with CG on the constraints"""
from adv import *
import sys
L=Lat(4,4); B=Lab(L); s1,s2=12769/1080000+.02,1/400; d=1/36
z=np.load(sys.argv[1]); u=z['U'].reshape(6,6,6,6,4,4); U=np.tile(u,(2,2,2,2,1,1)).reshape(-1,4,4)
rng=np.random.default_rng(int(sys.argv[2])); eps=float(sys.argv[3])
b=logq(jnp.array(U)); 
W=jnp.array(U)
if eps>0:
    bb=jnp.array(rng.normal(size=(L.ns,4,3))*eps); W=qm(W,qe(bb))
    # shrink towards angle 1/36 by scaling the logs (small fields)
    lb=logq(W); W=qe(rescale(L,lb,d))
print('angle 1/%.4f'%(1/maxangle(L,W)),flush=True)
C=nz(L.V(W)); T=L.Trot(W); R=jax.jit(L.tau_rot)(W); mu=jax.jit(lambda W,C,R:B.mu(W,C,R))(W,C,R); print('max|mu| %.4f'%float(jnp.linalg.norm(mu,axis=-1).max()),flush=True)
g=lambda b: B.g(W,C,b)
v0,jv=jax.linearize(g,B.zero); jt=jax.linear_transpose(jv,B.zero); jv=jax.jit(jv); jtj=jax.jit(lambda r:jt(r)[0]); P1=jax.jit(lambda a:B.P1(T,a))
G=jax.jit(lambda r: jv(P1(jt(r)[0])))
def P(a):
    a=P1(a); r=jv(a); x=jnp.zeros_like(r); p=r; rs=jnp.sum(r*r); n0=float(rs)+1e-300
    for k in range(60):
        q=G(p); al=rs/jnp.sum(p*q); x=x+al*p; r=r-al*q; new=jnp.sum(r*r)
        if float(new)<1e-22*n0 or float(new)<1e-28: break
        p=r+new/rs*p; rs=new
    return a-P1(jtj(x))
st=dict(W=W,C=C,mu=mu); H=jax.jit(lambda b:B._H(st,b))
D=jnp.where(B.mask,s1,s2)
def solve(rho,v0,tol=1e-3):
    sh=B.zero.shape; n=L.ns*12
    def mv(x):
        x=jnp.array(x.reshape(sh)); p=P(x); return np.array(P(H(p)-rho*D*p)+30*(x-p)).reshape(-1)
    w,v=sla.eigsh(sla.LinearOperator((n,n),matvec=mv,dtype=float),k=1,which='SA',v0=v0,tol=tol,ncv=20); return w[0],v[:,0]
a=np.tile(z['a'].reshape(6,6,6,6,4,3),(2,2,2,2,1,1)).reshape(-1); a=a+1e-2*np.linalg.norm(a)/len(a)**.5*rng.normal(size=a.shape)
t=time.time(); w,v=solve(0.,a); vv=v.reshape(L.ns,4,3); i=float((vv**2*np.array(B.mask)).sum()); print('side 12: lowest eigenvalue of D2L-F2/8 on the slice %.5f'%w,'internal share %.3f'%i,'quotient against the theorem %.2f'%(w/(s1*i+s2*(1-i))),'time',time.time()-t,flush=True)
w,v=solve(1.,v); print('after subtracting s1,s2: %.5f (must be >= 0)'%w)
