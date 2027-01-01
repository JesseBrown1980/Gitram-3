# formula (1): explicit 10473 paths on two blocks; gradient ascent of |s'|/e_f and |s''|/bound, groups scaled with different speeds
import numpy as np, jax, jax.numpy as jnp
from su2 import *; import geom as G
O=(0,)*4; c1=(3,0,0,0); L2=G.block_links(O)+G.block_links(c1)+G.face_links(O,0); ix={l:i for i,l in enumerate(L2)}
P=G.face_paths(0); N=len(P); w=jnp.array([p[0] for p in P]); idx=np.full((N,11),459); sg=np.ones((N,11))
for i,(_,p) in enumerate(P):
    for j,(l,s) in enumerate(p): idx[i,j]=ix[l]; sg[i,j]=s
V=np.zeros((N,459)); [V.__setitem__((i,idx[i][idx[i]<459]),1) for i in range(N)]; V=jnp.asarray(V)
sites=[s for s in G.block_sites(O) if s!=O]; s1=[s for s in G.block_sites(c1) if s!=c1]
def pr(B): return np.eye(len(B))-B@np.linalg.pinv(B)
P1=jnp.asarray(pr(G.incidence(G.block_links(O),sites))); P2=jnp.asarray(pr(G.incidence(G.block_links(c1),s1)))
slice_=lambda f: jnp.concatenate([P1@f[:216],P2@f[216:432],f[432:]-f[432:].mean(0)])
def meanpath(b):
    q=jnp.concatenate([qe(b),jnp.array([[1.,0,0,0]])]); M=jnp.array([1.,0,0,0])*jnp.ones((N,1))
    for j in range(11):
        t=q[idx[:,j]]; M=qm(M,jnp.where(sg[:,j,None]>0,t,cj(t)))
    return (w[:,None]*M).sum(0)
def shift(b,v):
    s=v
    for _ in range(5): s=s-qm(meanpath(b.at[432:].add(s)),cj(qe(v)))[1:]
    return s
K=.0078; v=jnp.array([1.,-2,.5])*1e-11/2.3
grp=jnp.array([0]*216+[1]*216+[2]*27)
def prep(f):
    b=slice_(f); n=nrm(b+1e-300); m=jax.ops.segment_max(n,grp,3); cap=jnp.array([.00054,.00054,.0022]); return b*(cap/m)[grp][:,None]
def ratios(z):
    f,rt=z; b=prep(f); rate=jnp.tanh(rt); bp=b*rate[grp][:,None]
    g=lambda t: shift(b-t*bp,v)
    s1_=jax.jvp(g,(0.,),(1.,))[1]; h=lambda t: jax.jvp(g,(t,),(1.,))[1]; s2_=jax.jvp(h,(0.,),(1.,))[1]
    vel=nrm(bp+1e-300); e=K/(1-K)*(w*(V@vel)).sum(); velq=vel.at[432:].add(e); e2=(w*(V@velq)**2).sum()/(1-K)
    return jnp.stack([nrm(s1_)/e,nrm(s2_)/e2, nrm(g(0.)-v)/(.56*K*K)])
R=jax.jit(ratios); rng=np.random.default_rng(0)
for which in (0,1,2):
    gr=jax.jit(jax.value_and_grad(lambda z: ratios(z)[which])); best=0
    for start in range(3):
        z=(jnp.asarray(rng.normal(size=(459,3))),jnp.asarray(rng.normal(size=3)*2)); m=[jnp.zeros_like(a) for a in z]; s=[jnp.zeros_like(a) for a in z]
        first=float(R(z)[which])
        for it in range(1,301):
            val,g=gr(z); m=[.9*a+.1*b for a,b in zip(m,g)]; s=[.99*a+.01*b*b for a,b in zip(s,g)]
            z=tuple(a+.05*c/(1-.9**it)/(jnp.sqrt(d/(1-.99**it))+1e-12) for a,c,d in zip(z,m,s))
        best=max(best,float(R(z)[which])); print('quantity',('first derivative/e_f','second derivative/bound','shift/0.56K^2')[which],'start %.4f'%first,'after ascent %.4f'%float(R(z)[which]),flush=True)
# cross-check of Lat.V with the explicit paths
L=Lat(3); ij=np.array([[x[j]+1 for j in range(4)]+[a] for x,a in L2]); A=jnp.zeros((9,)*4+(4,3)); f=jnp.asarray(rng.normal(size=(459,3)))*.3; A=A.at[tuple(ij.T)].set(f)
print('V by recursion against 10473 paths:',float(abs(L.V(qe(A))[0,0,0,0,0]-meanpath(f)).max()))
