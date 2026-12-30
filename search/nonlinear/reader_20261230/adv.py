"""functional form of everything (field as argument), and an adversary over fields with largest angle delta"""
from ym import *
import scipy.sparse.linalg as sla, time
class Lab:
    def __init__(s,L):
        s.L=L; s.mask=jnp.array(L.internal)[...,None]
        z=[tuple(v) for v in product((-1,0,1),repeat=L.d) if any(v)]; ix={v:i for i,v in enumerate(z)}; n=len(z); D=np.zeros((n,n))
        for v in product((-1,0,1),repeat=L.d):
            for a in range(L.d):
                if v[a]<1:
                    w=list(v); w[a]+=1; w=tuple(w)
                    for p in (v,w):
                        if any(p): D[ix[p],ix[p]]+=1
                    if any(v) and any(w): D[ix[v],ix[w]]-=1; D[ix[w],ix[v]]-=1
        s.Dinv=jnp.array(np.linalg.inv(D)); s.zs=np.stack([L.idx(c+np.array(z)) for c in L.csites])
        s.zero=jnp.zeros((L.ns,L.d,3)); s.nf=L.nbk*L.d*3
        s.prep=jax.jit(s._prep); s.P=jax.jit(s._P); s.H=jax.jit(s._H); s.Q=jax.jit(s._Q)
    def g(s,W,C,b): return qm(qc(C),s.L.V(qm(W,qe(b))))[...,1:]
    def A(s,W,C,R):
        L=s.L
        return jnp.stack([jax.jvp(lambda b:s.g(W,C,b),(s.zero,),(L.tau(R,jnp.zeros((L.nbk,L.d,3)).at[...,i].set(1.)),))[1] for i in range(3)],-1)
    def mu(s,W,C=None,R=None):
        L=s.L; C=nz(L.V(W)) if C is None else C; R=L.tau_rot(W) if R is None else R
        gS=jax.grad(lambda b:L.S(qm(W,qe(b))))(s.zero).reshape(-1,3)[L.cr]
        r=jnp.stack([jnp.sum(gS*rot(R,jnp.broadcast_to(jnp.eye(3)[i],gS.shape)),(2,3)) for i in range(3)],-1)
        return jnp.linalg.solve(jnp.swapaxes(s.A(W,C,R),-1,-2),r[...,None])[...,0]
    def lag(s,W,C,mu,b):
        X=qm(W,qe(b)); return s.L.S(X)-jnp.sum(mu*qm(qc(C),s.L.V(X))[...,1:])
    # projection
    def Bst(s,x):
        x=x*s.mask; r=x.sum(1)
        for m in range(s.L.d): r=r-x[s.L.pb[:,m],m]
        return r
    def solve(s,r):
        q=jnp.einsum('ij,bjc->bic',s.Dinv,r[s.zs]); return jnp.zeros((s.L.ns,3)).at[s.zs.reshape(-1)].set(q.reshape(-1,3))
    def P1(s,T,a):
        b=rot(T,a)*s.mask; w=s.solve(s.Bst(b)); return a-rot(qc(T),(w[:,None]-w[s.L.nb])*s.mask)*s.mask
    def _prep(s,W):
        L=s.L; C=nz(L.V(W)); T=L.Trot(W); mu=s.mu(W,C)
        _,vjp=jax.vjp(lambda b:s.g(W,C,b),s.zero)
        f=lambda e: jax.jvp(lambda b:s.g(W,C,b),(s.zero,),(s.P1(T,vjp(e.reshape(L.nbk,L.d,3))[0]),))[1].reshape(-1)
        Gm=jax.lax.map(f,jnp.eye(s.nf),batch_size=16); return dict(W=W,C=C,T=T,mu=mu,Gi=jnp.linalg.inv((Gm+Gm.T)/2))
    def _P(s,st,a):
        L=s.L; W,C,T=st['W'],st['C'],st['T']; a=s.P1(T,a)
        v,jv=jax.linearize(lambda b:s.g(W,C,b),s.zero); r=jv(a).reshape(-1)
        t=jax.linear_transpose(jv,s.zero)((st['Gi']@r).reshape(L.nbk,L.d,3))[0]; return a-s.P1(T,t)
    def _H(s,st,b):    # D2L - F^2/8
        W=st['W']; h=jax.jvp(jax.grad(lambda x:s.lag(W,st['C'],st['mu'],x)),(s.zero,),(b,))[1]
        return h-jax.grad(lambda x:s.L.curlF2(W,x))(b)/16
    def _Q(s,W,a,R=None):     # (D2L-F^2/8)[a,a] with the multiplier of the draft computed at W (R: frame rotations, may be frozen for a search)
        C=nz(s.L.V(W)); m=s.mu(W,C,R)
        f=lambda t: s.lag(W,C,m,t*a); d2=jax.jvp(lambda t: jax.jvp(f,(t,),(1.,))[1],(0.,),(1.,))[1]
        return d2-s.L.curlF2(W,a)/8
    def lowest(s,st,s1=0.,s2=0.,k=1,v0=None,tol=1e-6):
        n=s.L.ns*s.L.d*3; D=np.array(jnp.where(s.mask,s1,s2)*jnp.ones(3)).reshape(-1); sh=(s.L.ns,s.L.d,3)
        def mv(x):
            p=s.P(st,jnp.array(x.reshape(sh))); h=s.H(st,p)-jnp.array(D.reshape(sh))*p
            return np.array(s.P(st,h)).reshape(-1)+30*(x.reshape(-1)-np.array(p).reshape(-1))
        w,v=sla.eigsh(sla.LinearOperator((n,n),matvec=mv,dtype=float),k=k,which='SA',v0=None if v0 is None else np.array(v0).reshape(-1),tol=tol,ncv=40)
        return w,v.T.reshape((k,)+sh)
def angp(L,W,p=60):
    c=1-L.plaq(W)[:,0]; th=jnp.sqrt(2*c+c*c/3+1e-30)
    m=jax.lax.stop_gradient(jnp.max(th)); return m*jnp.sum((th/m)**p)**(1/p)
def rescale(L,b,delta):
    lo,hi=0.,None; s=1.
    f=lambda s: maxangle(L,qe(s*b))
    s=delta/f(1.)
    for _ in range(8): s*=delta/f(s)
    s*=(1-1e-12) if f(s)>delta else 1
    return s*b
def ascend(L,J,b,delta,steps,lr=.03):
    """Adam ascent of J(exp(b delta/|angles(b)|_p))"""
    def obj(b):
        r=delta/angp(L,qe(b)); return J(qe(b*r))
    g=jax.jit(jax.value_and_grad(obj)); m=v=0; best=(-1e9,b)
    sc=float(jnp.sqrt(jnp.mean(b*b)))
    for t in range(1,steps+1):
        val,d=g(b); val=float(val)
        if val>best[0]: best=(val,b)
        m=.9*m+.1*d; v=.999*v+.001*d*d; b=b+lr*sc*(m/(1-.9**t))/(jnp.sqrt(v/(1-.999**t))+1e-30)
        if t%25==0: b=b*delta/angp(L,qe(b))
    return best
