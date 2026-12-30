from lat import *
import sys, time
seed=int(sys.argv[1]); target=float(sys.argv[2]); rng=np.random.default_rng(seed)
face=rng.normal(size=(16,4,3)); mode=sys.argv[3] if len(sys.argv)>3 else 'random'
if mode=='flux':                                                # nearly constant curvature on the coarse lattice
    face=np.zeros((16,4,3)); 
    for b in range(16):
        c=[(b>>3)&1,(b>>2)&1,(b>>1)&1,b&1]
        for a in range(4): face[b,a]=[(-1)**c[(a+1)%4],(-1)**c[(a+2)%4],(-1)**c[(a+3)%4]]
def start(s):
    a=np.zeros((n,)*4+(4,3))
    for i in range(4): a[...,i,:]=np.where((off[...,i]==1)[...,None],s*face[blk,i],0)
    return ex(jnp.array(a))
Sx=lambda a,U: S(qm(U,ex(a))); gx=lambda a,U,C: g(qm(U,ex(a)),C); zero=jnp.zeros((n,)*4+(4,3))
gS=jax.jit(jax.grad(Sx)); gv=jax.jit(gx)
L=jax.jit(lambda a,U,C: jax.jvp(lambda t: gx(t,U,C),(zero,),(a,))[1]); Lt=jax.jit(lambda m,U,C: jax.vjp(lambda t: gx(t,U,C),zero)[1](m)[0])
lag=lambda a,U,C,m: Sx(a,U)-jnp.sum(m*gx(a,U,C)); Hv=jax.jit(lambda b,U,C,m: jax.jvp(lambda t: jax.grad(lag)(t,U,C,m),(zero,),(b,))[1]); an=jax.jit(angles)
def solve_background(s,tol=1e-11):
    U=start(s); C=nrm(V(U))
    for it in range(30):
        I=np.eye(192).reshape(192,16,4,3); LL=np.array([np.array(L(Lt(jnp.array(e),U,C),U,C)).ravel() for e in I]); inv=np.linalg.inv(LL)
        pr=lambda b: b-Lt(jnp.array((inv@np.array(L(b,U,C)).ravel()).reshape(16,4,3)),U,C)
        G=gS(zero,U); m=jnp.array((inv@np.array(L(G,U,C)).ravel()).reshape(16,4,3)); r=-(G-Lt(m,U,C)); res=float(jnp.abs(r).max()); gg=float(jnp.abs(gv(zero,U,C)).max())
        if res<tol and gg<tol: break
        corr=-Lt(jnp.array((inv@np.array(gv(zero,U,C)).ravel()).reshape(16,4,3)),U,C)     # restore the constraint first
        r=pr(-(G-Lt(m,U,C))-Hv(corr,U,C,m)); x=jnp.zeros_like(r); p=r; rs=jnp.sum(r*r); r0=rs
        for k in range(400):
            Hp=pr(Hv(p,U,C,m)); al=rs/jnp.sum(p*Hp); x=x+al*p; r=r-al*Hp; new=jnp.sum(r*r)
            if new<1e-22*r0 or new<1e-28: break
            p=r+new/rs*p; rs=new
        U=nrm(qm(U,ex(x+corr)))
    return U,C,m,res,it
s=target*2
for k in range(8):
    U,C,m,res,it=solve_background(s,1e-6 if k<7 else 1e-11); t=float(an(U).max()); print('scale %.4f largest angle %.6f = 1/%.2f'%(s,t,1/t),'residual %.1e'%res,'steps',it,flush=True)
    if abs(t/target-1)<2e-3: break
    s*=target/t
U,C,m,res,it=solve_background(s); print('final: angle 1/%.3f'%(1/float(an(U).max())),'residual %.1e'%res,'largest multiplier',float(jnp.linalg.norm(m,axis=-1).max()),'action',float(S(U)))
np.savez('bg_%s%d.npz'%(mode,seed),U=np.array(U),C=np.array(C),m=np.array(m))
