"""Theorem 2 at the new constants: lowest curvature of F at z = 0 and at |z| = R, pushed.  Side 6."""
import sys; sys.path.insert(0,'/home/claude/readers31/B/work/own')
from lat import *; import time, const as K
from math import sqrt as sqrt_
SETS={'T48':(93,1/480,1/20,1/40),'T60':(180,1/435,1/10,1/20),'T72':(480,1/410,1/8,1/15)}
class Chart:
    def __init__(s,L,O,U,C):
        s.L,s.O,s.U,s.C=L,O,jnp.array(U),jnp.array(C); s.z0=jnp.zeros(O.n); s.R=O.rows(s.U,s.C); s.P=Proj(s.R); s.tau=O.tau(s.U)
        s.J0=s.R[-12*L.nc:]; s.A0=(s.J0@s.tau).toarray(); s.A0i=np.linalg.inv(s.A0); s.nl=np.linalg.norm
        s.inner=L.internal
    def lift(s,z):
        y=np.zeros(12*s.L.nc)
        for k in range(60):
            a=z+s.tau@y; g=np.asarray(s.O.g(s.U,s.C,jnp.array(a))); 
            if abs(g).max()<2e-17: break
            dy=s.A0i@g; y=y-dy
            if abs(dy).max()<1e-17: break
        return z+s.tau@y,y
    def grad(s,z,full=False):
        """gradient of F(z)=S(U exp a(z)) on Z (not projected), with the multiplier"""
        a,y=s.lift(z); ja=jnp.array(a); dS=np.asarray(s.O.dS(s.U,ja)); J=np.asarray(s.O.jac(s.U,s.C,ja)); A=J@s.tau
        mu=np.linalg.solve(A.T,s.tau.T@dS); r=dS-J.T@mu
        return (r,a,y,J,A,mu,dS) if full else r
    def at(s,z):
        s.r,s.a,s.y,s.J,s.A,s.mu,s.dS=s.grad(z,True); s.Ai=np.linalg.inv(s.A); s.ja=jnp.array(s.a); s.jmu=jnp.array(s.mu); return s
    def dw(s,w): return w-s.tau@(s.Ai@(s.J@w))
    def dwT(s,v): return v-s.J.T@(s.Ai.T@(s.tau.T@v))
    def H(s,w): return s.dwT(np.asarray(s.O.hvp(s.U,s.C,s.ja,s.jmu,jnp.array(s.dw(w)))))
def norms(L,z): return np.linalg.norm(z.reshape(-1,3),axis=1)
def push(Ch,G,R):
    """z in Z with |z| <= R making -G.z large (projected onto Z, rescaled)"""
    best=None; z=-Ch.P(G); 
    for k in range(6):
        z=z.reshape(-1,3); z=z/np.maximum(np.linalg.norm(z,axis=1,keepdims=True),1e-300); z=Ch.P(z.reshape(-1)); q=z*R/norms(Ch.L,z).max(); v=-G@q
        if best is None or v>best[0]: best=(v,q)
        z=0.5*z-0.5*Ch.P(G)/norms(Ch.L,Ch.P(G)).max()*norms(Ch.L,z).max()
    return best[1]
def lowest(Ch,D,shift,v0=None,tol=1e-4):
    """min of D^2F[w,w]/(w,Dw) on Z: with b = D^(1/2) w"""
    s=1/np.sqrt(D); P=Proj(Ch.R@sp.diags(s))
    def op(b): b=P(b); return shift*b-P(s*Ch.H(s*b))
    lam,x=low(op,Ch.O.n,1,shift,tol,v0,140); b=x[:,0]; w=s*P(b); return lam[0],w/np.sqrt(w@w),b
if __name__=='__main__':
    L=Lat(6); O=Ops(L)
    for name in sys.argv[2:]:
        inv,R,ci,cc=SETS[name]; D=np.repeat(np.where(L.internal,ci,cc),3)
        for kind in sys.argv[1].split(','):
            t=time.time(); f=np.load('/home/claude/readers31/B/work/own/bg_%d_%s.npz'%(inv,kind)); Ch=Chart(L,O,f['U'],f['C']); Ch.at(np.zeros(O.n))
            print(name,kind,'angle 1/%.3f'%(1/L.angles(f['U']).max()),'gradient on Z',abs(Ch.P(Ch.r)).max(),'mu vs stored',abs(Ch.mu-f['mu']).max(),flush=True)
            l0,w0,_=lowest(Ch,np.ones(O.n),17.5); q0,w,b=lowest(Ch,D,17.5/cc); print('   z=0: lowest eigenvalue %.6f   smallest quotient against the right side %.4f'%(l0,q0),'time %.0f'%(time.time()-t),flush=True)
            res=[]
            for sg in (1,-1):
                z=np.zeros(O.n); ww=w
                for k in range(3):
                    h=.01/norms(L,ww).max(); G=(Ch.grad(z+h*ww)-2*Ch.grad(z)+Ch.grad(z-h*ww))/h**2*sg
                    z=push(Ch,G,R); Ch.at(z); q,ww,b=lowest(Ch,D,17.5/cc,b); res.append(q); X=norms(L,Ch.a).max()
                    print('   sign %d step %d |z|=1/%.1f |a|=1/%.1f angle of W 1/%.2f quotient %.5f  |mu(W)| %.4f'%(sg,k,1/norms(L,z).max(),1/X,1/L.angles(np.asarray(O.up(Ch.U,Ch.ja))).max(),q,np.linalg.norm(Ch.mu.reshape(-1,3),axis=1).max()),'time %.0f'%(time.time()-t),flush=True)
                Ch.at(np.zeros(O.n))
            np.savez('/home/claude/readers31/B/work/own/th2_%s_%s.npz'%(name,kind),z=z,w=ww)
