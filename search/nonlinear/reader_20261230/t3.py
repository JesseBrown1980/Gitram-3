from coord import *
rng=np.random.default_rng(3); L=Lat(4,2)
# step 5: bracket formula at a non-stationary field, with |angles| <= 1/36
U=jnp.array(np.load('../given/lab/bg_random1.npz')['U'].reshape(-1,4,4))
W=qm(U,qe(jnp.array(rng.normal(size=(L.ns,4,3))*.01))); print('angle 1/%.2f'%(1/maxangle(L,W)))
F=Field(L,W); g=F.grad(); print('gradient (non stationary) max',float(abs(g).max()))
for k in range(3):
    b=jnp.array(rng.normal(size=(L.ns,4,3))); w=jnp.array(rng.normal(size=(L.ns,3))*(L.sh>0)[:,None]); D=gauge(W,w,L)
    lhs=float(jnp.sum(b*F.hess(D)))
    s=rot(qc(W),jnp.broadcast_to(w[:,None],(L.ns,4,3)))+w[L.nb]
    rhs=0.5*float(jnp.sum(g*2*jnp.cross(b,s))); print('D2L[b,Dw]',lhs,' half DL[[b,.]]',rhs,'ratio',lhs/rhs)
