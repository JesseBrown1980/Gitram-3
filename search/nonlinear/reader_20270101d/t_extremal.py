# extremal one-colour fields of Lemma 1 (LP on two blocks) put into SU(2), plus random other colours; only the two blocks are good
import numpy as np, jax, jax.numpy as jnp
from scipy.optimize import linprog
from su2 import *; import geom as G
L=Lat(3); n=L.n; d1=1/2800; eta=1e-11
O=(0,)*4; c1=(3,0,0,0); L2=G.block_links(O)+G.block_links(c1)+G.face_links(O,0); sq2=G.squares(L2); D=G.curlmat(L2,sq2)
sites=[s for s in G.block_sites(O) if s!=O]; s1=[s for s in G.block_sites(c1) if s!=c1]
BB=np.zeros((459,160)); BB[:216,:80]=G.incidence(G.block_links(O),sites); BB[216:432,80:]=G.incidence(G.block_links(c1),s1)
mean=np.zeros(459); mean[432:]=1/27
ij=np.array([[x[j]+1 for j in range(4)]+[a] for x,a in L2])
def lp(i):
    c=np.zeros(459); c[i]=-1
    r=linprog(c,A_ub=np.vstack([D,-D]),b_ub=np.ones(2*len(D)),A_eq=np.vstack([BB.T,mean]),b_eq=np.zeros(161),bounds=(None,None),method='highs'); return r.x
mask=np.zeros((n,)*4+(6,),bool)                       # the 486 squares of the two blocks
blk=L.T; b0=np.ravel_multi_index((0,0,0,0),(3,)*4); b1=np.ravel_multi_index((1,0,0,0),(3,)*4)
mask=np.isin(blk,[b0,b1]).all(-1); assert mask.sum()==486
rng=np.random.default_rng(1); jg=jax.jit(L.gaugefix); key=jax.random.PRNGKey(3)
for name,l in (('i3',((0,1,1,1),0)),('c0',((1,0,0,0),0)),('c3',((1,1,1,1),0))):
    x=lp(L2.index(l)); other=rng.normal(size=(459,2))*.0
    for noise in (0.,.3):
        key,k1=jax.random.split(key); C=L.coarse(k1,3e-9); A=np.zeros((n,)*4+(4,3)); u=np.array([1.,2,3])/14**.5
        vec=x[:,None]*u+noise*rng.normal(size=(459,3))
        Cf=C[0,0,0,0,0]; pure=jnp.concatenate([jnp.zeros((216,1)),jnp.asarray(vec[216:432])],-1)
        vec[216:432]=np.asarray(qm(qm(jnp.broadcast_to(cj(Cf),pure.shape),pure),jnp.broadcast_to(Cf,pure.shape))[:,1:])   # Ad(C_f^-1) in the second block
        A[tuple(ij.T)]=vec; A=jnp.asarray(A)
        v=jax.random.normal(k1,(3,)*4+(4,3)); v=v/nrm(v)[...,None]*eta
        @jax.jit
        def build(lam):
            s=jnp.zeros((3,)*4+(4,3))
            for _ in range(8): s=s-L.resid(lam*A,s,v,C)
            return L.links(lam*A,s,C)[0]
        lam=d1
        for _ in range(8): lam*=d1/float(jnp.where(mask,nrm(ql(L.plaq(build(lam)))),0).max())
        W=build(lam); h,Wh=jg(W); f=ql(jnp.where(L.cross[...,None],qm(Wh,cj(L.blockval(C))),Wh)); f=np.asarray(nrm(f))[tuple(ij.T)]
        print(name,'noise',noise,'max angle*2800 %.6f'%(2800*float(jnp.where(mask,nrm(ql(L.plaq(W))),0).max())),'target link/delta1 %.5f'%(f[L2.index(l)]*2800),'| max inside %.7f between %.7f'%(f[:432].max(),f[432:].max()))
