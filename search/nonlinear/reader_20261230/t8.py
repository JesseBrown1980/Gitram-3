"""density of Theorem 3 in dimension d (2 or 3), coarse side 2: full Jacobian of (z,eta,c) -> links against the product formula"""
from coord import *
import sys
d=int(sys.argv[1]); L=Lat(d,2); rng=np.random.default_rng(int(sys.argv[2]))
b0=jnp.array(rng.normal(size=(L.ns,d,3))*.02); U=qe(b0); print('d',d,'angle of U 1/%.2f'%(1/maxangle(L,U)))
K=Coord(L,U); n=L.ns*d*3
non=np.where(L.sh>0)[0]; ng=len(non)*3; nf=L.nbk*d*3
# orthonormal basis of Z
Pm=np.array(jax.lax.map(lambda e:K.Sl._P(e.reshape(L.ns,d,3)).reshape(-1),jnp.eye(n),batch_size=32)); w,v=np.linalg.eigh((Pm+Pm.T)/2); Z=jnp.array(v[:,w>.5].T); print('dims',n,Z.shape[0],ng,nf); assert Z.shape[0]+ng+nf==n
def y_of(z,c):       # solve V/|V| = C exp(c)   (c small)
    y=jnp.zeros((L.nbk,d,3))
    tgt=qm(K.C,qe(c)); 
    A0=K.Am(z)
    for _ in range(14):
        a=z+L.tau(K.R,y); r=qm(qc(tgt),nz(L.V(qm(U,qe(a)))))[...,1:]; y=y-jnp.linalg.solve(A0,r[...,None])[...,0]
    return y
def field(p,z0):
    z=z0+(p[:Z.shape[0]]@Z).reshape(L.ns,d,3); eta=jnp.zeros((L.ns,3)).at[non].set(p[Z.shape[0]:Z.shape[0]+ng].reshape(-1,3)); c=p[-nf:].reshape(L.nbk,d,3)
    W=qm(U,qe(z+L.tau(K.R,y_of(z,c)))); h=qe(eta); return qm(qm(h[:,None],W),qc(h[L.nb]))
def logdet(z0):
    W0=field(jnp.zeros(n),z0); f=lambda p: qm(qc(W0),field(p,z0))[...,1:].reshape(-1); Jc=jax.jacfwd(f)(jnp.zeros(n)); return float(jnp.linalg.slogdet(Jc)[1])
z_=[tuple(v) for v in product((-1,0,1),repeat=d) if any(v)]; zs=np.stack([L.idx(c+np.array(z_)) for c in L.csites])
def formula(z0):
    a,y=K.lift(z0); W=qm(U,qe(a)); t=jnp.linalg.norm(a,axis=-1); lj=2*jnp.sum(jnp.log(jnp.sin(t)/t))
    # block determinants: B* T_U J(a)^-1 D_W
    def M(w): D=rot(qc(W),jnp.broadcast_to(w[:,None],(L.ns,d,3)))-w[L.nb]; return K.Sl.Bst(rot(K.F.T,Jinv(a,D)))
    cols=jax.lax.map(lambda e: M(jnp.zeros((L.ns,3)).at[non].set(e.reshape(-1,3)))[non].reshape(-1),jnp.eye(ng),batch_size=16); lb=jnp.linalg.slogdet(cols)[1]
    lf=-jnp.sum(jnp.log(abs(jnp.linalg.det(K.Am(a))))); lv=3*jnp.sum(jnp.log(jnp.linalg.norm(L.V(W),axis=-1))); return [float(x) for x in (lj,lb,lf,lv)]
z0=jnp.zeros((L.ns,d,3)); D0=logdet(z0+1e-9*Z[0].reshape(L.ns,d,3)); F0=formula(1e-9*Z[0].reshape(L.ns,d,3))
for s in (.05,.2,.4):
    z=K.Sl.P(jnp.array(rng.normal(size=(L.ns,d,3)))); z=z*s/float(jnp.linalg.norm(z,axis=-1).max())
    D=logdet(z)-D0; F=[x-y for x,y in zip(formula(z),F0)]
    print('|z|=%.2f'%s,'true log density %.8f'%D,'draft formula %.8f'%sum(F[:3]),'with |V|^3 %.8f'%sum(F),' parts',[round(x,6) for x in F])
