"""step 4 and 5 of section 4: largest quotients"""
from adv import *
from own_num import PO_, Om_, Ce, far_, lidx, ix, nb_, mb_, mu0, M1, ncross, mcross
import sys
X=1e-3; L=Lat(4,2); B=Lab(L); fld=sys.argv[1]; rng=np.random.default_rng(int(sys.argv[2]))
U=jnp.array(np.load('../given/lab/bg_%s.npz'%fld)['U'].reshape(-1,4,4)); stU=B.prep(U); C=stU['C']; RU=L.tau_rot(U); TU=stU['T']
z0=B.zero; mask=B.mask; unit=lambda v: v/jnp.maximum(jnp.linalg.norm(v,axis=-1,keepdims=True),1e-300)
def Jm(a,x):
    r=x; t=x
    for k in range(1,8): t=-2*jnp.cross(a,t)/(k+1); r=r+t
    return r
def omega(W,TW,xi):
    r0=B.Bst(rot(TW,xi)); om=jnp.zeros((L.ns,3))
    for _ in range(9):
        D=rot(qc(W),jnp.broadcast_to(om[:,None],(L.ns,4,3)))-om[L.nb]; r=r0+B.Bst(rot(TW,D)); om=om-B.solve(r)
    return om
def om_of(a,w):
    W=qm(U,qe(a)); return omega(W,L.Trot(W),Jm(a,w))
nonc=jnp.array(L.sh>0)[:,None]
w0=stU and B.P(stU,jnp.array(rng.normal(size=(L.ns,4,3))))
print(fld,'omega at a=0:',float(abs(om_of(z0,w0)).max()))
Omj=np.zeros((L.ns,L.ns*0+1))
rel=[tuple(int(t) for t in r) for r in L.rel]
def rowOm(i): # Omega row as link field
    r=np.zeros((L.ns,4)); 
    for s in np.where(L.block==L.block[i])[0]:
        for m in range(4):
            if lidx[s,m]>=0: r[s,m]=Om_[ix[rel[i]],lidx[s,m]]
    return jnp.array(r)
n1=unit(jnp.array(rng.normal(size=3)))
def P1U(w): return B.P1(TU,w)*mask
for site in [(1,0,0,0),(1,1,0,0),(1,1,1,0),(1,1,1,1)]:
    i=int(L.idx(np.array(site))); ro=rowOm(i); J=lambda a,w: n1@om_of(a,w)[i]/(X*jnp.sum(ro*jnp.linalg.norm(w+1e-30,axis=-1)))
    ga=jax.jit(jax.value_and_grad(J,argnums=(0,1))); best=0
    for st in range(3):
        a=X*unit(jnp.array(rng.normal(size=(L.ns,4,3)))); w=P1U(jnp.array(rng.normal(size=(L.ns,4,3)))); lr=1.
        for it in range(25):
            v,(da,dw)=ga(a,w); best=max(best,abs(float(v))); s=1 if float(v)>0 else -1
            a=X*unit(s*da)*(jnp.linalg.norm(da,axis=-1,keepdims=True)>1e-12)
            v,(da,dw)=ga(a,w); best=max(best,abs(float(v))); s=1 if float(v)>0 else -1
            w=P1U(w/jnp.linalg.norm(w)+.3*s*P1U(dw)/(jnp.linalg.norm(P1U(dw))+1e-30))
    print('omega at',site,'largest |omega|/(X Omega|w|) %.4f'%best,flush=True)
# frame of a link
for l in [((0,0,0,0),0),((0,1,0,0),0),((0,1,1,0),0),((0,1,1,1),0)]:
    i=int(L.idx(np.array(l[0]))); m=l[1]; c=Ce[lidx[i,m]]
    n2=unit(jnp.array(rng.normal(size=3))); 
    def J(a,n1,n2): W=qm(U,qe(a)); return n1@(rot(L.Trot(W)[i,m],Jm(a[i,m],n2))-rot(TU[i,m],n2))/(c*X)
    g=jax.jit(jax.value_and_grad(J,argnums=(0,1,2))); best=0; p=n1
    for st in range(4):
        a=X*unit(jnp.array(rng.normal(size=(L.ns,4,3)))); p=unit(jnp.array(rng.normal(size=3))); q=unit(jnp.array(rng.normal(size=3)))
        for it in range(12):
            v,(da,dp,dq)=g(a,p,q); a=X*unit(da)*(jnp.linalg.norm(da,axis=-1,keepdims=True)>1e-12); v,(da,dp,dq)=g(a,p,q); p=unit(dp); q=unit(dq); best=max(best,float(v))
    print('frame of link',l,'C_e=%.2f'%c,'largest quotient %.4f'%best,flush=True)
# step 5
nv=np.array([ncross[tuple(sorted(np.abs(t)))] for t in L.t]); nl=np.where(L.internal,np.array(nb_)[lidx],0.).reshape(-1); nl[L.cr.reshape(-1)]=np.tile(nv,L.nbk*4); nl=nl.reshape(L.ns,4)
ml=np.where(L.internal,np.array(mb_)[lidx],mcross); gam=jnp.array((24+mu0*nl+M1*ml)*X*(1+X*X))
def y_of(z):
    A0=B.A(U,C,RU); y=jnp.zeros((L.nbk,4,3))
    for _ in range(4): y=y-jnp.linalg.solve(A0,B.g(U,C,z+L.tau(RU,y))[...,None])[...,0]
    return y
def loss(a,w):   # a already lifted; w in Z
    W=qm(U,qe(a)); TW=L.Trot(W)
    y1=-jnp.linalg.solve(_A(a),jax.jvp(lambda t:B.g(U,C,t),(a,),(w,))[1][...,None])[...,0]; a1=w+L.tau(RU,y1); xi=Jm(a,a1)
    om=omega(W,TW,xi*mask); D=rot(qc(W),jnp.broadcast_to(om[:,None],(L.ns,4,3)))-om[L.nb]
    gS=jax.grad(lambda b:L.S(qm(U,qe(b))))(a).reshape(-1,3)[L.cr]
    r=jnp.stack([jnp.sum(gS*rot(RU,jnp.broadcast_to(jnp.eye(3)[i],gS.shape)),(2,3)) for i in range(3)],-1); mu=jnp.linalg.solve(jnp.swapaxes(_A(a),-1,-2),r[...,None])[...,0]
    f=lambda x: B.lag(W,C,mu,x); q2=lambda v: jax.jvp(lambda t: jax.jvp(lambda s:f(s*v),(t,),(1.,))[1],(0.,),(1.,))[1]
    sg=jnp.linalg.norm(om+1e-30,axis=-1); sg=sg[:,None]+sg[L.nb]; nx=jnp.linalg.norm(xi,axis=-1)
    xh=xi+D; ch=q2(xi)-q2(xh); return ch/jnp.sum(gam*(2*nx*sg+3*sg**2)), ch, jnp.max(jnp.linalg.norm(jax.grad(f)(z0),axis=-1)/gam)
def _A(a): return jnp.stack([jax.jvp(lambda t:B.g(U,C,t),(a,),(L.tau(RU,jnp.zeros((L.nbk,4,3)).at[...,i].set(1.)),))[1] for i in range(3)],-1)
lj=jax.jit(loss); gz=jax.jit(jax.grad(lambda z,w: loss(z+L.tau(RU,y_of(z)),w)[0],argnums=(0,1))); best=0;bg=0
for st in range(2):
    z=B.P(stU,jnp.array(rng.normal(size=(L.ns,4,3)))); z=z*X/float(jnp.linalg.norm(z,axis=-1).max()); w=B.P(stU,jnp.array(rng.normal(size=(L.ns,4,3)))); w=w/jnp.linalg.norm(w)
    for it in range(8):
        v,ch,gr=lj(z+L.tau(RU,y_of(z)),w); best=max(best,abs(float(v))); bg=max(bg,float(gr)); s=1 if float(v)>0 else -1
        dz,dw=gz(z,w); z=B.P(stU,X*unit(s*B.P(stU,dz))); z=z*X/float(jnp.linalg.norm(z,axis=-1).max()); 
        dz,dw=gz(z,w); dw=B.P(stU,dw); w=w+.5*s*dw/jnp.linalg.norm(dw); w=w/jnp.linalg.norm(w)
    print('step 5: change of the form / bound: largest %.5f'%best,' last change',float(ch),' gradient/G X seen on the way %.4f'%bg,flush=True)
