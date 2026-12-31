"""What the surplus certifies: min over the slice of W of (D^2(S - mu.g)[a,a] - F^2(a)/50) / (8 s |a_int|^2 + s |a_cr|^2) must be >= 1,
for every field W with angles <= delta (not stationary) and every |mu_f| <= room * mubar_sharp.  Side 6.  Pushed in mu and in the field."""
import sys; sys.path.insert(0,'/home/claude/readers31/B/work/own')
from lat import *; import time
S={'T48':(48,.0588,1.10*1.189464),'T60':(60,.0813,1.10*.9383706),'T72':(72,.0925,1.12*.7753557)}
L=Lat(6); O=Ops(L); n=O.n; z=jnp.zeros(n)
curl_scale=lambda h,inv: h*(1/inv)/L.angles(qexp(jnp.array(h))).max()
def fix(h,inv):
    for _ in range(6): h=curl_scale(h,inv)
    return h
@jax.jit
def Hgrad(h,C,mu,a):
    f=lambda h:jnp.dot(a,jax.jvp(lambda t:jax.grad(lambda r:L.S(qm(qexp(h),qexp(r.reshape(L.V,4,3))))-jnp.dot(mu,L.g(qm(qexp(h),qexp(r.reshape(L.V,4,3))),C).reshape(-1)))(t),(z,),(a,))[1])
    return jax.grad(f)(h)
def quotient(h,s,mufun,v0=None):
    U=qexp(jnp.array(h)); C=nrm(O.V(U)); D=np.repeat(np.where(L.internal,8*s,s),3); d=1/np.sqrt(D); P=Proj(O.rows(U,C)@sp.diags(d)); mu=jnp.array(mufun(U,C))
    def H(a): a=jnp.array(a); return np.asarray(O.hvp(U,C,z,mu,a))-np.asarray(O.F2v(U,a))/50
    sh=17.5/s
    lam,x=low(lambda b:(lambda q:sh*q-P(d*H(d*q)))(P(b)),n,1,sh,1e-4,v0,140); b=P(x[:,0]); a=d*b; a/=np.linalg.norm(a)
    pl=float(a@H(a)); F2=float(O.F2(U,jnp.array(a))); ai=np.repeat(L.internal,3)
    return lam[0],a,b,U,C,mu,(pl,F2,float((a*a)[ai].sum()))
for name in sys.argv[1:]:
    inv,s,mb=S[name]
    q,*_ ,info=quotient(np.zeros((L.V,4,3)),s,lambda U,C:np.zeros(L.nc*12)); print(name,'flat field, mu=0: quotient %.4f  (form %.4f, F^2 %.4f, internal share %.3f)'%((q,)+info),flush=True)
    for seed in ((1,2) if name=="T48" else (1,)):
        rng=np.random.default_rng(seed); h=rng.normal(size=(L.V,4,3))
        if seed==2:                                                       # nearly constant field strength: plane waves of the lowest momentum
            X=L.X; h=np.zeros((L.V,4,3))
            for a in range(4):
                for b in range(4):
                    if a!=b: h[:,a]+=np.cos(2*np.pi*X[:,b]/6+rng.uniform(0,6))[:,None]*rng.normal(size=3)
        h=fix(h,inv); m=rng.normal(size=(L.nc*4,3)); m*=mb/np.linalg.norm(m,axis=1,keepdims=True); mu=m.reshape(-1); v0=None
        for k in range(5 if name=="T48" else 3):
            t=time.time(); q,a,b,U,C,_,info=quotient(h,s,lambda U,C:mu,v0); v0=b
            print('  seed',seed,'round',k,'angle 1/%.2f'%(1/L.angles(U).max()),'quotient %.4f  (form %.4f, F^2 %.4f, internal share %.3f)'%((q,)+info),'time %.0f'%(time.time()-t),flush=True)
            c=np.asarray(O.curv(U,C,z,jnp.array(a))).reshape(-1,3); mu=(mb*c/np.maximum(np.linalg.norm(c,axis=1,keepdims=True),1e-300)).reshape(-1)
            G=np.asarray(Hgrad(jnp.array(h),C,jnp.array(mu),jnp.array(a))); G=-G/np.maximum(np.linalg.norm(G,axis=-1,keepdims=True),1e-9*abs(G).max())
            # keep plaquette angles bounded: mix, then rescale so that the largest angle is 1/inv
            best=None
            for w in (.0,.3,1.,3.):
                h2=fix(h+w*G/inv,inv); f=np.asarray(O.hvp(qexp(jnp.array(h2)),nrm(O.V(qexp(jnp.array(h2)))),z,jnp.array(mu),jnp.array(a)))@a
                if best is None or f<best[0]: best=(f,h2,w)
            h=best[1]
