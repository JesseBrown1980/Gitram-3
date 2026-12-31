"""constrained stationary backgrounds on side 6 with a prescribed largest angle"""
import sys; sys.path.insert(0,'/home/claude/readers31/B/work/own')
from lat import *; import time
def coarse(L,kind,eps,rng):
    v=rng.normal(size=(L.nc,4,3))
    if kind=='abelian': v=np.zeros((L.nc,4,3)); v[...,2]=rng.choice([-1.,1.],size=(L.nc,4))
    if kind=='stagger':                                       # one plane, alternating: large coarse plaquettes of one sign pattern
        v=np.zeros((L.nc,4,3)); X=(L.X[L.centres]//3); v[:,0,0]=(-1.)**X[:,1]; v[:,1,1]=(-1.)**X[:,2]; v[:,2,2]=(-1.)**X[:,3]; v[:,3,0]=(-1.)**X[:,0]
    return np.asarray(qexp(jnp.array(eps*v)))
def solve(L,O,C,U=None,it_=12,verb=False):
    if U is None:
        U=np.zeros((L.V,4,4)); U[...,0]=1; inv=L.block
        for a in range(4):
            x=np.nonzero(L.off[:,a]==1)[0]; U[x,a]=np.asarray(C)[inv[x],a]
    U=jnp.array(U); C=jnp.array(C); z=jnp.zeros(O.n)
    for k in range(it_):
        R=O.rows(U,C); P=Proj(R); J=R[-12*L.nc:]; dS=np.asarray(O.dS(U,z)); g=np.asarray(O.g(U,C,z))
        mu=np.linalg.solve((J@J.T).toarray(),J@dS); r=dS-J.T@mu; res=abs(r).max(); 
        if verb: print(k,'residual',res,'g',abs(g).max(),'angle 1/%.3f'%(1/L.angles(U).max()),flush=True)
        if res<1e-14 and abs(g).max()<1e-14 or k==it_-1: break
        rhs=np.zeros(R.shape[0]); rhs[-12*L.nc:]=-g; ap=P.CT@sl.cho_solve(P.ch,rhs)
        H=lambda v:np.asarray(O.hvp(U,C,z,jnp.array(mu),jnp.array(v)))
        b=-P(r+H(ap)); x,info=sla.cg(sla.LinearOperator((O.n,O.n),matvec=lambda v:P(H(P(v))),dtype=float),b,rtol=1e-10,maxiter=500)
        U=nrm(O.up(U,jnp.array(ap+P(x)))); new=max(abs(ap).max(),abs(x).max())
        if new<1e-13: 
            if verb: print('step',new)
            break
    return np.asarray(U),mu,res
def target(L,O,kind,ang,seed,verb=False):
    eps=ang*2.; U=None
    for k in range(5):
        C=coarse(L,kind,eps,np.random.default_rng(seed)); U,mu,res=solve(L,O,C,verb=verb); A=L.angles(U).max()
        print(kind,seed,'eps %.6f'%eps,'largest angle 1/%.4f'%(1/A),'residual %.1e'%res,'|mu| max %.4f'%np.linalg.norm(mu.reshape(-1,3),axis=1).max(),flush=True)
        if abs(A/ang-1)<2e-4: break
        eps*=ang*.9999/A
    return U,C,mu
if __name__=='__main__':
    L=Lat(6); O=Ops(L); t=time.time()
    for inv in (93,180,480):
        for kind,seed in (('random',1),('abelian',2),('stagger',0)):
            if os.path.exists('/home/claude/readers31/B/work/own/bg_%d_%s.npz'%(inv,kind)): continue
            U,C,mu=target(L,O,kind,1/inv,seed); np.savez('/home/claude/readers31/B/work/own/bg_%d_%s.npz'%(inv,kind),U=U,C=C,mu=mu); print('time',time.time()-t,flush=True)
