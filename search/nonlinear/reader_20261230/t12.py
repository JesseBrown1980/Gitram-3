"""second derivative of log J at the backgrounds, against 95 / 87 / 1 / missing factor"""
from adv import *
from own_num import nb_,mb_,lidx
import sys
L=Lat(4,2); B=Lab(L); fld=sys.argv[1]; rng=np.random.default_rng(int(sys.argv[2])); X=1e-3
U=jnp.array(np.load('../given/lab/bg_%s.npz'%fld)['U'].reshape(-1,4,4)); stU=B.prep(U); C=stU['C']; RU=L.tau_rot(U); TU=stU['T']
def Jinv(a,x): c=jnp.cross(a,x); t=jnp.sum(a*a,-1,keepdims=True); return x+c+(1/3+t/45+2*t*t/945)*jnp.cross(a,c)
def A(a): return jnp.stack([jax.jvp(lambda t:B.g(U,C,t),(a,),(L.tau(RU,jnp.zeros((L.nbk,4,3)).at[...,i].set(1.)),))[1] for i in range(3)],-1)
zs=jnp.array(B.zs)
def Mblocks(a):
    W=qm(U,qe(a))
    def col(k):
        w=jnp.zeros((L.ns,3)).at[zs[:,k//3],k%3].set(1.); D=rot(qc(W),jnp.broadcast_to(w[:,None],(L.ns,4,3)))-w[L.nb]
        return B.Bst(rot(TU,Jinv(a,D)))[zs].reshape(L.nbk,-1)
    return jnp.moveaxis(jax.lax.map(col,jnp.arange(240),batch_size=24),0,-1)
def parts(a):
    t=jnp.sum(a*a,-1); lj=2*jnp.sum(jnp.log(1-t/6+t*t/120-t**3/5040))
    lb=jnp.sum(jnp.linalg.slogdet(Mblocks(a))[1]); lf=-jnp.sum(jnp.log(jnp.linalg.det(A(a)))); lv=3*jnp.sum(jnp.log(jnp.sum(C*L.V(qm(U,qe(a))),-1)))
    return jnp.stack([lj,lb,lf,lv])
def y_of(z):
    y=jnp.zeros((L.nbk,4,3)); A0=A(z)
    for _ in range(4): y=y-jnp.linalg.solve(A0,B.g(U,C,z+L.tau(RU,y))[...,None])[...,0]
    return y
def d2(a,w):
    y1=-jnp.linalg.solve(A(a),jax.jvp(lambda t:B.g(U,C,t),(a,),(w,))[1][...,None])[...,0]; a1=w+L.tau(RU,y1)
    q=jax.jvp(lambda t: jax.jvp(lambda s:B.g(U,C,a+s*a1),(t,),(1.,))[1],(0.,),(1.,))[1]; y2=-jnp.linalg.solve(A(a),q[...,None])[...,0]; a2=L.tau(RU,y2)
    f=lambda t: parts(a+t*a1+t*t/2*a2); return jax.jvp(lambda t: jax.jvp(f,(t,),(1.,))[1],(0.,),(1.,))[1]
d2=jax.jit(d2)
z=B.P(stU,jnp.array(rng.normal(size=(L.ns,4,3)))); z=z*(1/1100)/float(jnp.linalg.norm(z,axis=-1).max()); a=z+L.tau(RU,y_of(z)); print(fld,'constraint',float(abs(B.g(U,C,a)).max()),'|a| max',float(jnp.linalg.norm(a,axis=-1).max()))
best=np.full(5,-1e9)
def show(name,w):
    global best
    w=B.P(stU,w); w=w/jnp.linalg.norm(w); v=np.array(d2(a,w)); v=np.append(v,v.sum()); best=np.maximum(best,abs(v)); print('%-34s'%name,'link %.4f block %.4f face %.4f |V|^3 %.4f  sum %.4f'%tuple(v),flush=True)
for l in [((0,0,0,0),0),((0,1,0,0),0),((0,1,1,1),0),((1,0,0,0),0),((1,1,1,1),0)]:
    for r in range(2):
        w=jnp.zeros((L.ns,4,3)).at[int(L.idx(np.array(l[0]))),l[1]].set(jnp.array(rng.normal(size=3))); show('single link %s'%(l,),w)
for r in range(3):
    ax=jnp.array(rng.normal(size=3)); w=jnp.zeros((L.ns,4,3))
    for m in range(4):
        for s in ((0,0,0,0),(-1,0,0,0)): s=np.roll(np.array(s),m); w=w.at[int(L.idx(s)),m].set((ax if r==0 else jnp.array(rng.normal(size=3)))*rng.choice([-1,1]))
    show('eight centre links',w)
for r in range(2): show('random',jnp.array(rng.normal(size=(L.ns,4,3))))
print('largest |second derivative| per |w|^2: link, block, face, V, sum',best)
