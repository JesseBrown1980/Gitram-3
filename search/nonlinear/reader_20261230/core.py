from ym import *
import scipy.linalg as sl
class Field:
    """all objects of the draft at one field W; C (reference direction) defaults to the direction of V(W)"""
    def __init__(f,L,W,C=None,R=None,mu=None):
        f.L=L; f.W=jnp.asarray(W); f.V=L.V(f.W); f.C=nz(f.V) if C is None else jnp.asarray(C)
        f.R=L.tau_rot(f.W) if R is None else R
        f.T=L.Trot(f.W)
        f.gS=jax.grad(lambda b:L.S(qm(f.W,qe(b))))(jnp.zeros((L.ns,L.d,3)))
        A=[]; rhs=[]
        for i in range(3):
            y=jnp.zeros((L.nbk,L.d,3)).at[...,i].set(1.); t=L.tau(f.R,y)
            A.append(L.Dg_(f.W,f.C,t)); 
            rhs.append(jnp.sum((f.gS.reshape(-1,3)[L.cr])*(t.reshape(-1,3)[L.cr]),(2,3)))
        f.A=jnp.stack(A,-1); f.rhs=jnp.stack(rhs,-1)          # A y = sum_i A[...,:,i] y_i ;  <mu,A e_i>=rhs_i
        f.mu=jnp.linalg.solve(jnp.swapaxes(f.A,-1,-2),f.rhs[...,None])[...,0] if mu is None else mu
    def lag(f,b):
        W=qm(f.W,qe(b)); g=qm(qc(f.C),f.L.V(W))[...,1:]
        return f.L.S(W)-jnp.sum(f.mu*g)
    def grad(f): return jax.grad(f.lag)(jnp.zeros((f.L.ns,f.L.d,3)))
    def hess(f,b): return jax.jvp(jax.grad(f.lag),(jnp.zeros_like(b),),(b,))[1]
class Slice:
    """projection on {B*T a_int=0, Dg a=0}"""
    def __init__(s,F):
        L=s.L=F.L; s.F=F; s.T=F.T; s.mask=jnp.array(L.internal)[...,None]
        # flat block Laplacian on noncentral sites of one block
        z=[tuple(v) for v in product((-1,0,1),repeat=L.d) if any(v)]; ix={v:i for i,v in enumerate(z)}; n=len(z); D=np.zeros((n,n))
        for v in product((-1,0,1),repeat=L.d):
            for a in range(L.d):
                if v[a]<1:
                    w=list(v); w[a]+=1; w=tuple(w)
                    for p in (v,w):
                        if any(p): D[ix[p],ix[p]]+=1
                    if any(v) and any(w): D[ix[v],ix[w]]-=1; D[ix[w],ix[v]]-=1
        s.Dinv=np.linalg.inv(D); s.zs=np.stack([L.idx(c+np.array(z)) for c in L.csites])
        s.jG=None
        # rows of Dg: 3 per face, as link fields (transpose of Dg), projected
        g=lambda b: qm(qc(F.C),L.V(qm(F.W,qe(b))))[...,1:]
        _,vjp=jax.vjp(g,jnp.zeros((L.ns,L.d,3))); s.DgT=jax.jit(lambda m:vjp(m)[0]); s.Dg=jax.jit(lambda b:jax.jvp(g,(jnp.zeros_like(b),),(b,))[1])
        s.P1=jax.jit(s._P1)
        nf=L.nbk*L.d*3; f=jax.jit(lambda e: s.Dg(s.P1(s.DgT(e.reshape(L.nbk,L.d,3)))).reshape(-1))
        s.Gm=np.array(jax.lax.map(f,jnp.eye(nf),batch_size=16)); s.Gi=jnp.array(np.linalg.inv((s.Gm+s.Gm.T)/2)); s.cond=np.linalg.cond(s.Gm)
        s.P=jax.jit(s._P)
    def Bst(s,x):          # flat divergence (transpose of w_x-w_y) of internal link field
        x=x*s.mask; L=s.L; r=x.sum(1)
        for m in range(L.d): r=r-x[L.pb[:,m],m]
        return r
    def B(s,w): return (w[:,None]-w[s.L.nb])*s.mask
    def solve(s,r):        # (B*B)^-1 on noncentral sites
        q=jnp.einsum('ij,bjc->bic',s.Dinv,r[s.zs]); return jnp.zeros((s.L.ns,3)).at[s.zs.reshape(-1)].set(q.reshape(-1,3))
    def _P1(s,a):
        b=rot(s.T,a)*s.mask; w=s.solve(s.Bst(b)); return a-rot(qc(s.T),s.B(w))*s.mask
    def _P(s,a):
        a=s._P1(a); r=s.Dg(a).reshape(-1); return a-s._P1(s.DgT((s.Gi@r).reshape(s.L.nbk,s.L.d,3)))
def gauge(W,w,L): # D_W w, right velocity
    return rot(qc(W),jnp.broadcast_to(w[:,None],(L.ns,L.d,3)))-w[L.nb]
