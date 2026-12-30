"""largest quotients against the bounds of section 4 (own search: conditional gradient over |a_l|<=X, several starts)"""
from coord import *
import sys, time
from own_num import nb_, mb_, far_, KE_, KC_, Om_, PO_, n_face_int, lidx, ncross, mcross, nus, nu2s, Lam, mu0, M1, D1, al, ix, sc, si
X=1e-3; L=Lat(4,2); seed=int(sys.argv[2]) if len(sys.argv)>2 else 0; rng=np.random.default_rng(seed)
fld=sys.argv[1]
if fld in('random1','flux2'): U=jnp.array(np.load('../given/lab/bg_%s.npz'%fld)['U'].reshape(-1,4,4)); stat=True
else: U=jnp.array(np.load(fld)['U']); stat=False
K=Coord(L,U); F0=K.F; Q0=L.blockQ(U); mu_U=F0.mu
print(fld,'angle 1/%.3f'%(1/maxangle(L,U)),'max|mu(U)|',float(jnp.linalg.norm(mu_U,axis=-1).max()),'bound',mu0)
lam=jnp.array(lidx)                                         # [ns,d] index of link in the block list, -1 on crossing
crossmask=np.array(~L.internal)
nl=np.where(L.internal,np.array(nb_)[lidx],0.); ml=np.where(L.internal,np.array(mb_)[lidx],mcross)
# crossing n depends on the shell of transverse position
T=L.t; nv=np.array([ncross[tuple(sorted(np.abs(t)))] for t in T]); tmp=nl.reshape(-1).copy(); tmp[L.cr.reshape(-1)]=np.tile(nv,L.nbk*L.d); nl=tmp.reshape(L.ns,L.d)
G=24+mu0*nl+M1*ml
unit=lambda v: v/jnp.maximum(jnp.linalg.norm(v,axis=-1,keepdims=True),1e-300)
def maximise(J,starts=4,iters=6,name='',project=None):
    g=jax.jit(jax.value_and_grad(J)); best=-1;arg=None
    for s in range(starts):
        a=X*unit(jnp.array(rng.normal(size=(L.ns,4,3))))
        if project is not None: a=project(a); a=a*X/jnp.linalg.norm(a,axis=-1).max()
        for i in range(iters):
            v,d=g(a)
            if not np.isfinite(float(v)): break
            if float(v)>best: best=float(v); arg=a
            a=X*unit(d)
            if project is not None: a=project(a); a=a*X/jnp.linalg.norm(a,axis=-1).max()
        v=float(g(a)[0]); 
        if v>best: best=v;arg=a
    print('%-46s %.4f'%(name,best),flush=True); return best,arg
def tauv(y): return L.tau(K.R,y)
def Amat(a):
    return jnp.stack([jax.jvp(K.gexp,(a,),(tauv(jnp.zeros((L.nbk,4,3)).at[...,i].set(1.)),))[1] for i in range(3)],-1)
A0=Amat(jnp.zeros((L.ns,4,3)))
f0=(0,0)
n1=unit(jnp.array(rng.normal(size=3))); n2=unit(jnp.array(rng.normal(size=3))); n2=unit(n2-n1*(n1@n2))
# 1. change of A
maximise(lambda a: (n1@(Amat(a)-A0)[f0]@n2)/(nus*X),name='1 |A(a)-A(0)| / E|P|X')
# lift: y after moving to z (Z-projected)
maximise(lambda a: n1@jnp.linalg.solve(Amat(a)[f0],K.gexp(a)[f0]*1.0-0*n1) /(nu2s*X*X/al),name='1 lift, second order (a in Z)',project=K.Sl.P)
# 1c. y'
def yprime(a,w): return (jax.jvp(K.gexp,(a,),(w,))[1]-jax.jvp(K.gexp,(jnp.zeros_like(a),),(w,))[1])[f0]
nf=jnp.array(n_face_int(L,f0))                               # n^f_l for the face f0, all links incl. crossing
for t in range(2):
    w=jnp.array(rng.normal(size=(L.ns,4,3))); w=K.Sl.P(w)
    b=0
    for it in range(4):
        b,a=maximise(lambda a: n1@yprime(a,w)/(X*jnp.sum(nf*jnp.linalg.norm(w,axis=-1)))*al/al,starts=1,iters=5,name="1 |change of Dg[w]| / X sum n|w|")
        gw=jax.grad(lambda w: n1@yprime(a,w))(w); w=unit(gw)*(jnp.linalg.norm(gw,axis=-1,keepdims=True)>1e-14)
# 2. action
sing=np.array([[ (L.pl[p]==l).any() for l in L.cr[f0]] for p in range(len(L.pl))]).sum(1)
one=jnp.array(np.where(sing==1)[0]); two=jnp.array(np.where(sing==2)[0]); print('squares with one/two crossing links',len(one),len(two))
def DS(a,y,sel):
    pl=lambda t: jnp.sum(1-L.plaq(qm(U,qe(a+t*tauv(jnp.zeros((L.nbk,4,3)).at[f0].set(y)))))[sel,0])
    return jax.jvp(pl,(0.,),(1.,))[1]
print('2 at U: singles/54d %.4f'%max(float(jnp.linalg.norm(jax.jacfwd(lambda y:DS(jnp.zeros((L.ns,4,3)),y,one))(n1)))/(54*maxangle(L,U)),0),'doubles/(99dD+..) %.4f'%(float(jnp.linalg.norm(jax.jacfwd(lambda y:DS(jnp.zeros((L.ns,4,3)),y,two))(n1)))/(99*1.01*maxangle(L,U)**2)))
z0=jnp.zeros((L.ns,4,3))
maximise(lambda a: (DS(a,n1,one)-DS(z0,n1,one))/(216*X),name='2 change, single squares /216X')
maximise(lambda a: (DS(a,n1,two)-DS(z0,n1,two))/(D1*X),name='2 change, double squares /D1 X')
def muf(a):
    A=Amat(a)[f0]; r=jnp.stack([DS(a,e,jnp.concatenate([one,two])) for e in jnp.eye(3)]); return jnp.linalg.solve(A.T,r)
bm,am=maximise(lambda a: n1@(muf(a)-mu_U[f0])/(M1*X),name='2 |mu(W)-mu(U)| / M1 X')
# 3. gradient (needs stationarity)
if stat:
    def muall(a):
        gS=jax.grad(lambda c: L.S(qm(U,qe(c))))(a).reshape(-1,3)[L.cr]; A=Amat(a)
        r=jnp.stack([jnp.sum(gS*tauv(jnp.zeros((L.nbk,4,3)).at[...,i].set(1.)).reshape(-1,3)[L.cr],(2,3)) for i in range(3)],-1)
        return jnp.linalg.solve(jnp.swapaxes(A,-1,-2),r[...,None])[...,0]
    def gradL(a):
        m=muall(a); return jax.grad(lambda c: L.S(qm(U,qe(c)))-jnp.sum(m*K.gexp(c)))(a)
    print('check gradient at 0',float(abs(gradL(z0)).max()))
    links=[(0,0),(int(L.idx(np.array([1,0,0,0]))),0),(int(L.idx(np.array([0,1,0,0]))),0),(int(L.idx(np.array([0,1,1,1]))),0),(int(L.idx(np.array([1,1,1,0]))),0)]
    for l in links:
        maximise(lambda a: n1@gradL(a)[l]/(G[l]*X),starts=2,iters=4,name='3 gradient on link %s /G_l X (G=%.1f)'%(l,G[l]))
