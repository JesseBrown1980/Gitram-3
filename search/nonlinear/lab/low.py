exec(open('steps.py').read())
AmI=jnp.array(np.linalg.inv(Amat)); T_=lambda a: tau(jnp.einsum('...ij,...j->...i',AmI,a))
def Fz(z):
    y=jnp.zeros((16,4,3))
    for _ in range(9): y=y-jnp.einsum('...ij,...j->...i',AmI,g(qm(U,ex(z+tau(y))),C))
    return S(qm(U,ex(z+tau(y))))
I192=np.eye(192).reshape(192,16,4,3); Lt=jax.jit(lambda m: jax.vjp(gf,zero)[1](m)[0]); PL=jnp.stack([slice_U(Lt(jnp.array(e))) for e in I192]); Gm=np.linalg.inv(np.array(PL).reshape(192,-1)@np.array(PL).reshape(192,-1).T)
Gm=jnp.array(Gm)
Li_=jnp.array(Li); idj=[jnp.array(idx[...,i]) for i in range(4)]
def inv_lap(r): x=jnp.einsum('ij,bjk->bik',Li_,r[idj[0],idj[1],idj[2],idj[3]]); return jnp.zeros_like(r).at[idj[0],idj[1],idj[2],idj[3]].set(x)
def P(a):
    b=ad(RU,a); b=b-grad(inv_lap(div(b))); a=jnp.where(I_,ad(qc(RU),b),a); return a-jnp.tensordot(Gm@jnp.tensordot(PL,a,6),PL,1)
tauT=jax.jit(lambda q: jax.vjp(tau,jnp.zeros((16,4,3)))[1](q)[0]); lagr=lambda a,m: Sf(a)-jnp.sum(m*gf(a))
class At:
    """second derivative of F at z through identity (1): Da^T D2(S-mu g)(exp a) Da"""
    def __init__(s,z):
        s.a,_=chart(z); s.A=Aof(s.a); s.Ai=jnp.array(np.linalg.inv(s.A)); s.mu=jnp.einsum('...ji,...j->...i',s.Ai,tauT(dS(s.a)))
core=jax.jit(lambda a,Ai,m,w: _core(a,Ai,m,w))
def _core(a,Ai,m,w):
    w=P(w); ap=w-tau(jnp.einsum('...ij,...j->...i',Ai,jax.jvp(gf,(a,),(w,))[1])); q=jax.jvp(lambda t: jax.grad(lagr)(t,m),(a,),(ap,))[1]
    t=jnp.einsum('...ji,...j->...i',Ai,tauT(q)); return P(q-jax.vjp(gf,a)[1](t)[0])
def Hv(z,w):
    if not isinstance(z,At): z=At(z)
    return core(z.a,z.Ai,z.mu,w)+30.*(w-P(w))
def lowest(z,k=70,seed=0):
    z=At(z)
    r=np.random.default_rng(seed); q=P(jnp.array(r.normal(size=zero.shape))); q/=jnp.linalg.norm(q); Q=[q]; al=[]; be=[]
    for i in range(k):
        v=Hv(z,Q[-1]); al.append(float(jnp.sum(v*Q[-1]))); QQ=jnp.stack(Q)
        for _ in range(2): v=v-jnp.tensordot(jnp.tensordot(QQ,v,6),QQ,1)
        b=float(jnp.linalg.norm(v)); be.append(b); Q.append(v/b)
    T=np.diag(al)+np.diag(be[:-1],1)+np.diag(be[:-1],-1); e,s=np.linalg.eigh(T); w=jnp.tensordot(jnp.array(s[:,0]),jnp.stack(Q[:-1]),1); return e[0],be[-1]*abs(s[-1,0]),w
e0,r0,w0=lowest(zero); parts=(float(jnp.sum(jnp.where(I_,w0,0)**2)),float(jnp.sum(jnp.where(I_,0,w0)**2)))
print('at the background: lowest eigenvalue of the second derivative %.5f (residual %.1e); weight on internal links %.3f, crossing %.3f'%(e0,r0,*parts),flush=True)
# directions z that lower the form at w0 fastest, then the same at sup norm X
h=1e-3
def slope(v): return (float(jnp.sum(w0*Hv(h*v,w0)))-float(jnp.sum(w0*Hv(-h*v,w0))))/(2*h)
y0=-jnp.einsum('...ij,...j->...i',jnp.array(np.linalg.inv(Amat)),L(zero,w0)); third=jax.grad(lambda a: jnp.sum(w0*jax.jvp(lambda t: jax.grad(lagr)(t,mu0),(a,),(w0,))[1]))(zero)      # third derivative of the action at w0, w0

for X in [float(t) for t in sys.argv[4:]]:
    for name,k in (('worst for w0',-np.array(third)),('sign pattern of it',-np.array(third)/np.maximum(ln(third),1e-12)[...,None]),('random',rng.normal(size=zero.shape))):
        z=Z(jnp.array(k)); z=z*X/ln(z).max(); W=qm(U,ex(chart(z)[0])); e,r,_=lowest(z,60); print('X=%.4f %-20s lowest %.5f (residual %.0e)  at w0 %.5f  largest angle 1/%.1f'%(X,name,e,r,float(jnp.sum(w0*Hv(z,w0))),1/float(angles(W).max())),flush=True)
