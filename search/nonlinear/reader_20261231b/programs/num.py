# numerical attack on DRAFT-3 (floating point, side 6 = coarse side two)
import sys, time, math
from th2 import *
R,r,B=1/170.,1/177.,480.
BND=dict(X=0.0070859505,Y=0.0012035976,theta_f=0.0078461351,theta_c=0.0126478626,Df=0,Dc=0)
X0=BND['X'];Y0=BND['Y'];DB=1.01/B
BND['Df']=r+2*X0**2+4*X0/B+5*DB*Y0; BND['Dc']=r+2*X0**2+4*X0/B+4*Y0
class Field:
    def __init__(s,kind):
        s.L=L=Lat(6); s.O=Ops(L); f=np.load('../tools/bg_480_%s.npz'%kind); s.Ch=Chart(L,s.O,f['U'],f['C']); s.U=np.asarray(f['U']); s.Phi(); s.mu0=None
        s.Ch.at(np.zeros(s.O.n)); s.mu0=s.Ch.mu.copy()
        off=L.off
        # square type: number of crossing links
        cr=~L.internal.reshape(-1,4); s.cr=cr
        s.ncross=(cr[np.arange(L.V)[:,None],L.pa]).astype(int)+cr[L.f1,L.pb]+cr[L.f2,L.pa]+cr[np.arange(L.V)[:,None],L.pb]
        s.angU=L.angles(s.U)
    def Phi(s):
        L=s.L;U=s.U; r_,c_,v_=[],[],[]
        x=np.arange(L.V); k=0
        for q,(a,b) in enumerate(zip(L.pa,L.pb)):
            xa,xb=L.f[a],L.f[b]
            R1=Rm(U[xa,b]).transpose(0,2,1); R4=Rm(U[xb,a]).transpose(0,2,1); I=np.tile(np.eye(3),(L.V,1,1))
            for (site,ax,M) in ((x,a,R1),(xa,b,I),(xb,a,-I),(x,b,-R4)):
                for i in range(3):
                    for j in range(3):
                        r_.append(3*(6*x+q)+i); c_.append(3*(4*site+ax)+j); v_.append(M[:,i,j])
        s.F=sp.csr_matrix((np.concatenate(v_),(np.concatenate(r_),np.concatenate(c_))),shape=(18*L.V,3*L.E)); s.F.eliminate_zeros(); s.FT=s.F.T.tocsr()
    def viol(s,z):
        return np.linalg.norm(z.reshape(-1,3),axis=1).max()/R, np.linalg.norm((s.F@z).reshape(-1,3),axis=1).max()/r
    def lp(s,g,it=400):
        """approximately maximise g.z over Omega (PDHG), result rescaled into Omega"""
        P=s.Ch.P; g=P(g); g=g/np.abs(g).max(); n=g.size; scale=R
        z=np.zeros(n); zb=z; u=np.zeros(n); v=np.zeros(s.F.shape[0]); Ln=math.sqrt(1+17.6); tau=sig=.95/Ln; g=g*20
        def shrink(u,t):
            w=u.reshape(-1,3); m=np.linalg.norm(w,axis=1,keepdims=True); return (w*np.maximum(0,1-t/np.maximum(m,1e-300))).reshape(-1)
        for k in range(it):
            u=shrink(u+sig*zb,sig*1.); v=shrink(v+sig*(s.F@zb),sig*r/R)
            z1=P(z-tau*(u+s.FT@v-g)); zb=2*z1-z; z=z1
        z=z*R; f=max(s.viol(z)); return z/f*(1-1e-12)
    def fields(s,z):
        """everything at the point z"""
        Ch=s.Ch; Ch.at(z); W=np.asarray(s.O.up(Ch.U,Ch.ja)); return W
if __name__=='__main__':
    t=time.time(); f=Field(sys.argv[1]); L=f.L; Ch=f.Ch
    print('angles',1/f.angU.max(),'mu(U)',np.linalg.norm(f.mu0.reshape(-1,3),axis=1).max(),'time',time.time()-t, 'types',{k:(f.ncross==k).sum() for k in (0,2,4)})
    rng=np.random.default_rng(1); z=f.lp(rng.normal(size=f.O.n)); print('viol',f.viol(z),time.time()-t)
    W=f.fields(z); a=np.linalg.norm(Ch.a.reshape(-1,3),axis=1); print('|a| 1/',1/a.max(),'|y|/Y',np.linalg.norm(Ch.y.reshape(-1,3),axis=1).max()/Y0)
    w=Ch.P(rng.normal(size=f.O.n)); h=1e-4*0+.02/np.abs(w).max()/50
    # Hessian check against finite differences of S along the lift
    S=lambda t:float(f.O.S(Ch.U,jnp.array(Ch.lift(z+t*w)[0])))
    hh=.004/np.linalg.norm(w.reshape(-1,3),axis=1).max(); print('D2F',w@Ch.H(w),(-S(2*hh)+16*S(hh)-30*S(0)+16*S(-hh)-S(-2*hh))/12/hh**2,time.time()-t)
