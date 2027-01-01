"""second reader, floating point, not evidence: leading order of the average on the side-6 torus for a real constrained stationary background.
m = (1/beta) C [ D log J(0) - (1/2) sum_ij C_ij D^3F_ij. ],  C = inverse of D^2F(0) on Z."""
import sys,time; sys.path.insert(0,'/home/claude/readers31/E/work/tools'); sys.path.insert(0,'/home/claude/readers31/D/work/tools')
from lat import *; from scipy.linalg import lapack
t0=time.time(); kind=sys.argv[1]; L=Lat(6); O=Ops(L); n=O.n; flat=kind=='flat'
if flat:
    U=np.zeros((L.V,4,4)); U[...,0]=1
    rg=np.random.default_rng(0); g=rg.normal(size=(L.V,4)); g/=np.linalg.norm(g,axis=1,keepdims=True); g=jnp.array(g)     # a pure gauge
    U=np.asarray(jnp.stack([qm(qm(g,jnp.array(U[:,a])),qc(g[L.f[a]])) for a in range(4)],1)); C=np.asarray(nrm(L.Vf(jnp.array(U)))); mu=np.zeros(192)
else:
    f=np.load('/home/claude/readers31/D/work/tools/bg_480_%s.npz'%kind); U,C,mu=f['U'],f['C'],f['mu']
U,C=jnp.array(U),jnp.array(C); z0=jnp.zeros(n)
print(kind,'largest angle 1/%.1f'%(1/max(L.angles(U).max(),1e-99)))
tau=O.tau(U); R=O.rows(U,C); J0=R[-192:]; A0=(J0@tau).toarray(); A0i=np.linalg.inv(A0); dS=np.asarray(O.dS(U,z0)); mu=np.linalg.solve(A0.T,tau.T@dS); jmu=jnp.array(mu)
print('gradient of S - mu g',abs(dS-J0.T@mu).max(),'|mu|',np.linalg.norm(mu.reshape(-1,3),axis=1).max(),flush=True)
# the density, as a function of the full a (internal part = z)
INT=np.nonzero(L.internal)[0]; lx,la=np.divmod(INT,4); ly=np.array([L.f[a][x] for x,a in zip(lx,la)]); pos=L.off@np.array([27,9,3,1])+40; blk=L.block
T_=jnp.array(L.T(U))[INT]
def Radj(q):
    w,x,y,z=(q[...,i] for i in range(4))
    return jnp.stack([jnp.stack([1-2*(y*y+z*z),2*(x*y-w*z),2*(x*z+w*y)],-1),jnp.stack([2*(x*y+w*z),1-2*(x*x+z*z),2*(y*z-w*x)],-1),jnp.stack([2*(x*z-w*y),2*(y*z+w*x),1-2*(x*x+y*y)],-1)],-2)
def adm(a):
    o=jnp.zeros(a.shape[:-1]); return 2*jnp.stack([jnp.stack([o,-a[...,2],a[...,1]],-1),jnp.stack([a[...,2],o,-a[...,0]],-1),jnp.stack([-a[...,1],a[...,0],o],-1)],-2)
def Jinv(a): X=adm(a); X2=X@X; return jnp.eye(3)+X/2+X2/12-X2@X2/720
taud=jnp.array(tau.toarray().reshape(L.V*4,3,16,4,3)) if False else None
jtau=sp.coo_matrix(tau); ti,tj,tv=map(jnp.array,(jtau.row,jtau.col,jtau.data))
def logJ(a):
    q=a.reshape(-1,3); W=qm(U,qexp(q.reshape(L.V,4,3))); aa=q[INT]; Ji=Jinv(aa); X=T_@Ji@Radj(qc(W[lx,la])); Y=-T_@Ji; M=jnp.zeros((16,81,81,3,3)); b=blk[lx]; px,py=pos[lx],pos[ly]
    M=M.at[b,px,px].add(X); M=M.at[b,px,py].add(Y); M=M.at[b,py,px].add(-X); M=M.at[b,py,py].add(-Y)
    k=np.array([i for i in range(81) if i!=40]); M=M[:,k][:,:,k].transpose(0,1,3,2,4).reshape(16,240,240); t1=jnp.linalg.slogdet(M)[1].sum()
    G=lambda c: L.g(qm(U,qexp(c.reshape(L.V,4,3))),C)
    def col(i):
        v=jnp.zeros(n).at[ti].add(tv*(tj%3==i)); return jax.jvp(G,(a,),(v,))[1]
    A=jnp.stack([col(i) for i in range(3)],-1); V=L.Vf(W); r=jnp.sum(V*C,-1); t2=(3*jnp.log(r)-jnp.linalg.slogdet(A)[1]).sum()
    s2=jnp.sum(q*q,-1); t3=jnp.sum(2*(-s2/6-s2*s2/180)); return t1+t2+t3, (t1,t2,t3)
gl,parts=jax.grad(logJ,has_aux=True)(z0); gl=np.asarray(gl); print('log J(0) parts',[float(p) for p in parts],flush=True)
# second derivative on Z + 20 (1 - P)
Cr=R.toarray(); G=Cr@Cr.T; ch=sl.cho_factor(G); P_=lambda v: v-Cr.T@sl.cho_solve(ch,Cr@v)
hv=jax.jit(jax.vmap(lambda v:O.hvp(U,C,z0,jmu,v),in_axes=1,out_axes=1)); H=np.empty((n,n),order='F')
# contraction of the third derivative
glag=lambda a: O.dlag(U,C,a,jmu)
def third(u,v):
    d3L=jax.jvp(lambda s: jax.jvp(glag,(s,),(v,))[1],(z0,),(u,))[1]
    d2g=jax.jvp(lambda s: jax.jvp(lambda r:O.g(U,C,r),(s,),(v,))[1],(z0,),(u,))[1]
    return d3L,d2g
A0iT=jnp.array(A0i.T); HT=np.asarray(hv(jnp.array(tau.toarray()))); HTj=jnp.array(HT)
def one(u,v):
    d3L,d2g=third(u,v); q=A0iT@(HTj.T@u); s=jax.jvp(lambda r: O.vjpg(U,C,r,q),(z0,),(v,))[1]; return d3L-2*s, d2g
f_=jax.jit(lambda a,b:[x.sum(1) for x in jax.vmap(one,in_axes=1,out_axes=1)(a,b)])

rg=np.random.default_rng(1)
def lift(z):
    y=np.zeros(192)
    for _ in range(30):
        g_=np.asarray(O.g(U,C,jnp.array(z+tau@y))); y=y-A0i@g_
        if abs(g_).max()<1e-16: break
    return z+tau@y
Fz=lambda z: float(O.S(U,jnp.array(lift(z))))
z1=P_(rg.normal(size=n)); w1=P_(rg.normal(size=n)); h=2e-2
num=sum(c_*Fz(h*(a_*z1+b_*w1)) for a_,b_,c_ in ((1,1,1),(1,-1,-1),(-1,1,1),(-1,-1,-1),(0,1,-2),(0,-1,2)))/(2*h**3)
x,y=one(jnp.array(z1),jnp.array(z1)); x,y=np.asarray(x),np.asarray(y); print('D^3F[z,z,w]: formula %.6f, differences %.6f'%(w1@(x-HT@(A0i@y)),num),flush=True)
bs=64
for i in range(0,n,bs):
    E=np.zeros((n,min(bs,n-i))); E[np.arange(i,min(i+bs,n)),np.arange(E.shape[1])]=1; H[:,i:i+bs]=np.asarray(hv(jnp.array(P_(E))))
print('second derivative built %.0f s'%(time.time()-t0),flush=True)
for i in range(0,n,1024): H[:,i:i+1024]=P_(H[:,i:i+1024])
X=sl.cho_solve(ch,Cr)
for i in range(0,n,1024): H[:,i:i+1024]+=20*(Cr.T@X[:,i:i+1024])
del X,Cr,G
Rt=R.T.tocsr(); P_=lambda v: v-Rt@sl.cho_solve(ch,R@v)
c,info=lapack.dpotrf(H,lower=1,overwrite_a=1,clean=0); assert info==0 and c is H or info==0; H=c
c,info=lapack.dpotri(H,lower=1,overwrite_c=1); assert info==0; H=c
for i in range(0,n,1024):
    e=min(i+1024,n); H[i:e,e:]=H[e:,i:e].T; t=np.tril(H[i:e,i:e]); H[i:e,i:e]=t+np.tril(t,-1).T
for i in range(0,n,1024): H[:,i:i+1024]=P_(H[:,i:i+1024])           # remove the 1/20 on the normal space
COV=H; print('covariance %.0f s'%(time.time()-t0),flush=True)
lc=(~L.internal)*4+np.stack([(np.abs(L.off).sum(1)-np.abs(L.off[:,a])) for a in range(4)],1).reshape(-1)
d3=COV.reshape(n//3,3,n//3,3)
cl=np.array([np.linalg.eigvalsh(COV[3*l:3*l+3,3*l:3*l+3])[-1] for l in range(n//3)]); print('c of one link, true at z=0, by class',[round(float(cl[lc==k].max()),4) for k in range(8)])
# force on a face: Lambda = tau^T H_L on Z
CT=COV@HT; LL=HT.T@CT; fm=[np.linalg.eigvalsh(LL[3*i:3*i+3,3*i:3*i+3])[-1] for i in range(64)]; print('root of the constant of the force on a face, true at z=0:',np.sqrt(max(fm)),flush=True)
s1=np.zeros(n); s2=np.zeros(192); np.save('/tmp/E_cov.npy',COV.astype(np.float32)); jax.clear_caches(); bs=16
for i in range(0,n,bs):
    k=min(bs,n-i); E=np.zeros((n,k)); E[np.arange(i,i+k),np.arange(k)]=1; x,y=f_(jnp.array(P_(E)),jnp.array(COV[:,i:i+k])); s1+=np.asarray(x); s2+=np.asarray(y)
    if i==0: print('first batch %.0f s'%(time.time()-t0),flush=True)
D3=s1-HT@(A0i@s2)                                                    # + H[., tau y''], y'' = -A^-1 D^2 g
gJ=gl-J0.T@(A0i.T@(tau.T@gl))                                        # a' = w + tau y'(0)[w] and y'(0)=0 on Z; harmless on Z
m1=COV@(-.5*D3); m2=COV@gl; m=m1+m2
def rep(name,m):
    a=np.linalg.norm(m.reshape(-1,3),axis=1); print(name,'beta |E z_l| by class',[round(float(a[lc==k].max()),5) for k in range(8)])
rep('cubic part',m1); rep('density part',m2); rep('sum',m)
dU=lambda v: jax.jvp(lambda a: im(qm(qc(L.plaq(U)),L.plaq(qm(U,qexp(a.reshape(L.V,4,3)))))),(z0,),(jnp.array(v),))[1]
ph=np.linalg.norm(np.asarray(dU(m)),axis=-1); sc=np.stack([3*((L.off[:,a]==1).astype(int)+(L.off[:,b]==1))+sum((L.off[:,j]!=0).astype(int) for j in range(4) if j not in (a,b)) for a,b in zip(L.pa,L.pb)],1)
print('beta |E Phi_p| by class',[round(float(ph[sc==k].max()),5) for k in range(9)])
ga=np.linalg.norm(gl.reshape(-1,3),axis=1); print('gradient of log J on links: internal',ga[L.internal].max(),'crossing',ga[~L.internal].max())
np.savez('/home/claude/readers31/E/work/num/lead_%s.npz'%kind,m=m,m1=m1,m2=m2,gl=gl,D3=D3)
print('time %.0f'%(time.time()-t0))
