# floating-point laboratory, not evidence: side-6 torus (coarse side 2), SU(2) as unit quaternions
import os; os.environ.setdefault('XLA_FLAGS','--xla_cpu_multi_thread_eigen=true')
import jax, jax.numpy as jnp, numpy as np
from itertools import product, permutations
jax.config.update('jax_enable_x64', True)
n=6
def qm(a,b):
    aw,av=a[...,:1],a[...,1:]; bw,bv=b[...,:1],b[...,1:]
    return jnp.concatenate([aw*bw-jnp.sum(av*bv,-1,keepdims=True), aw*bv+bw*av+jnp.cross(av,bv)],-1)
def qc(a): return a*jnp.array([1.,-1,-1,-1])
def ex(v):
    s=jnp.sum(v*v,-1,keepdims=True); small=s<1e-6; r=jnp.sqrt(jnp.where(small,1.,s))
    si=jnp.where(small,1-s/6+s*s/120,jnp.sin(r)/r); co=jnp.where(small,1-s/2+s*s/24-s**3/720,jnp.cos(r)); return jnp.concatenate([co,si*v],-1)
def ad(q,v): return qm(qm(q,jnp.concatenate([jnp.zeros_like(v[...,:1]),v],-1)),qc(q))[...,1:]
def nrm(q): return q/jnp.linalg.norm(q,axis=-1,keepdims=True)
sh=lambda f,a,k=1: jnp.roll(f,-k,axis=a)                       # f(x+k e_a)
co=np.stack(np.meshgrid(*[np.arange(n)]*4,indexing='ij'),-1); off=((co+1)%3)-1; shell=np.abs(off).sum(-1)
bl=((co+1)//3)%2; blk=bl@np.array([8,4,2,1])                     # block number of every site
def plaq(U):
    out=[]
    for a in range(4):
        for b in range(a+1,4):
            Ua,Ub=U[...,a,:],U[...,b,:]; out.append(qm(qm(Ua,sh(Ub,a)),qm(qc(sh(Ua,b)),qc(Ub))))
    return jnp.stack(out,-2)
def S(U): return jnp.sum(1-plaq(U)[...,0])
def means(U):
    """mean of the shortest paths from the block centre to every site"""
    M=jnp.zeros((n,)*4+(4,)).at[...,0].set(1.*(shell==0))
    for j in range(1,5):
        new=0
        for i in range(4):
            back=jnp.where((off[...,i]==1)[...,None],qm(sh(M,i,-1),sh(U[...,i,:],i,-1)),qm(sh(M,i,1),qc(U[...,i,:])))
            new=new+jnp.where((off[...,i]!=0)[...,None],back,0.)
        M=jnp.where((shell==j)[...,None],new/j,M)
    return M
def V(U):
    M=means(U); out=[]
    for a in range(4):
        Ua=U[...,a,:]; T=qm(qm(M,qm(qm(Ua,sh(Ua,a)),sh(Ua,a,2))),qc(sh(M,a,3)))
        out.append(jax.ops.segment_sum(T.reshape(-1,4),jnp.array(blk.reshape(-1)),16)/81)
    return jnp.stack(out,1)                                    # [block, axis, 4]
def g(U,C): return qm(qc(C),V(U))[...,1:]
def angles(U): p=plaq(U); return jnp.arctan2(jnp.linalg.norm(p[...,1:],axis=-1),p[...,0])
interior=np.stack([off[...,a]<1 for a in range(4)],-1)          # internal positive links
