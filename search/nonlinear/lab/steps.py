from lat import *
import sys, pickle, time
nu,nu2,m_,n_,mb,nb,far,Lk,sites=pickle.load(open('geo.pkl','rb')); Om,C_,KE,KC=pickle.load(open('om.pkl','rb')); Om=np.array(Om,float)/1e9
B=np.load(sys.argv[1]); U=jnp.array(B['U']); C=jnp.array(B['C']); mu0=jnp.array(B['m']); rng=np.random.default_rng(int(sys.argv[2])); X=float(sys.argv[3])
zero=jnp.zeros((n,)*4+(4,3)); up=lambda x,a,k=1: tuple((x[i]+(k if i==a else 0))%n for i in range(4))
Un=np.array(U); qmn=lambda a,b: np.array(qm(jnp.array(a),jnp.array(b)))
def q2(a,b): return np.concatenate([[a[0]*b[0]-a[1:]@b[1:]],a[0]*b[1:]+b[0]*a[1:]+np.cross(a[1:],b[1:])])
cj=lambda a: a*np.array([1,-1,-1,-1]); e2=lambda v: np.array(ex(jnp.array(v)))
def link(x,a,s): return (Un[x+(a,)],up(x,a)) if s>0 else (cj(Un[up(x,a,-1)+(a,)]),up(x,a,-1))
def walk(x,disp):
    ax=[a for a in range(4) for _ in range(abs(disp[a]))]; tot=0; seqs=set(permutations(ax))
    for o in seqs:
        y=x; P=np.array([1.,0,0,0])
        for a in o: l,y=link(y,a,1 if disp[a]>0 else -1); P=q2(P,l)
        tot=tot+P
    return tot/len(seqs)
# common midpoint velocity of the 27 crossing links of every face, in the window frame
tauR=np.zeros((n,)*4+(4,3,3)); faceof={}
for b in range(16):
    c=tuple(3*((b>>(3-i))&1) for i in range(4))
    for a in range(4):
        b1=up(c,a); mid=link(b1,a,1)[0]; b2=up(b1,a)
        for t in product((-1,0,1),repeat=3):
            T=list(t); T.insert(a,0); x=tuple((b1[i]+T[i])%n for i in range(4)); y=up(x,a)
            Tp=T[:]; Tp[a]=1; Tm=T[:]; Tm[a]=-1
            Qx=walk(b1,T)+q2(mid,walk(b2,Tm)); Qy=walk(b1,Tp)+q2(mid,walk(b2,T)); Qx/=np.linalg.norm(Qx); Qy/=np.linalg.norm(Qy)
            h=q2(q2(Qx,Un[x+(a,)]),cj(Qy)); th=np.arctan2(np.linalg.norm(h[1:]),h[0]); hv=h[1:]/np.linalg.norm(h[1:])*th if th>1e-14 else h[1:]
            R=q2(cj(Qy),e2(-hv/2))
            for k in range(3): Y=np.zeros(4); Y[k+1]=1; tauR[x+(a,)][:,k]=q2(q2(R,Y),cj(R))[1:]
            faceof[x+(a,)]=(b,a)
fb=np.zeros((n,)*4+(4,),int); fc=np.zeros((n,)*4+(4,),bool)
for k,(b,a) in faceof.items(): fb[k]=b; fc[k]=True
assert (fc==~interior).all()
tauR=jnp.array(tauR); fbj=jnp.array(fb); axj=jnp.arange(4)[None,None,None,None,:]*jnp.ones(fb.shape,int); fcj=jnp.array(fc)[...,None]
tau=lambda y: jnp.where(fcj,jnp.einsum('...ij,...j->...i',tauR,y[fbj,axj]),0.)
# block frames: b_e = Ad(R_e) a_e, divergence at noncentral sites
def frames(W): Q=nrm(means(W)); return nrm(qm(jnp.broadcast_to(Q[...,None,:],W.shape),W)+jnp.stack([sh(Q,a) for a in range(4)],-2)),Q
I_=jnp.array(interior)[...,None]
def div(b):
    b=jnp.where(I_,b,0.); d=0
    for a in range(4): d=d+b[...,a,:]-sh(b[...,a,:],a,-1)
    return jnp.where(jnp.array(shell>0)[...,None],d,0.)
def grad(w): return jnp.where(I_,jnp.stack([w-sh(w,a) for a in range(4)],-2),0.)
idx=np.array([[[ (3*((b>>(3-i))&1)+v[i])%n for i in range(4)] for v in sites] for b in range(16)])
lidx=np.array([[[ (3*((b>>(3-i))&1)+v[i])%n for i in range(4)]+[a] for v,a in Lk] for b in range(16)])
ixs={v:i for i,v in enumerate(sites)}; Lap=np.zeros((80,80))
for v,a in Lk:
    w=tuple(v[i]+(i==a) for i in range(4)); ps=[ixs[p] for p in (v,w) if any(p)]
    for p in ps: Lap[p,p]+=1
    if len(ps)==2: Lap[ps[0],ps[1]]-=1; Lap[ps[1],ps[0]]-=1
Li=np.linalg.inv(Lap)
def inv_lap(r):
    r=np.array(r); out=np.zeros_like(r)
    for b in range(16): t=tuple(idx[b].T); out[t]=Li@r[t]
    return jnp.array(out)
gf=jax.jit(lambda a: g(qm(U,ex(a)),C)); Sf=lambda a: S(qm(U,ex(a))); L=jax.jit(lambda a,x: jax.jvp(gf,(a,),(x,))[1])
RU,_=frames(U)
def slice_U(a):
    """projection of a on the linear slice at U: block condition, then the constraint through tau"""
    b=ad(RU,a); b=b-grad(inv_lap(div(b))); return jnp.where(I_,ad(qc(RU),b),a)
Amat=np.zeros((16,4,3,3)); 
for k in range(3): Y=np.zeros((16,4,3)); Y[...,k]=1; Amat[...,k]=np.array(L(zero,tau(jnp.array(Y))))
def Z(a):
    a=slice_U(a); y=np.linalg.solve(Amat,np.array(L(zero,a))[...,None])[...,0]; return a-tau(jnp.array(y))
def Aof(a):
    M=np.zeros((16,4,3,3))
    for k in range(3): Y=np.zeros((16,4,3)); Y[...,k]=1; M[...,k]=np.array(L(a,tau(jnp.array(Y))))
    return M
def chart(z,y=None):
    y=jnp.zeros((16,4,3)) if y is None else y
    for _ in range(12):
        a=z+tau(y); r=gf(a)
        if float(jnp.abs(r).max())<1e-15: break
        y=y-jnp.array(np.linalg.solve(Amat,np.array(r)[...,None])[...,0])
    return z+tau(y),y
ln=lambda a: np.linalg.norm(np.array(a),axis=-1)
dS=jax.jit(jax.grad(Sf)); vj=jax.jit(lambda a,m: jax.vjp(gf,a)[1](m)[0])
def J(a,x):
    """right velocity of exp(a) in direction x: (1-exp(-ad a))/ad a"""
    t=x; out=x
    for k in range(1,14): t=-2*jnp.cross(a,t)/(k+1); out=out+t
    return out
