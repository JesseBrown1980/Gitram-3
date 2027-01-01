# extremal fields made into SU(2) fields, over flat and curved backgrounds, in random gauges; ratio z/(dU+dW) against 3,4,5,6 and against my bound
from torus import *
import iter as IT
t=T(2); t.K(); rng=np.random.default_rng(7)
def build(U,bf,C,R):
    """W with frame field e^{u/2}e^{b}e^{u/2}, then averages matched"""
    one=dict(); QU=t.Q(U); Qx=np.repeat(QU[:,None],4,1); Qy=np.stack([QU[t.nx[:,a]] for a in range(4)],1)
    cf=np.zeros((t.N,4,4)); cf[...,0]=1
    for a in range(4): I=~t.isint[:,a]; cf[I,a]=C[t.blk[I],a]
    CQy=qm(cf,Qy); u=lg(qm(qm(Qx,U),cj(CQy)))
    return qm(U,ex(Ad(cj(qm(ex(u/2),CQy)),bf)))
def scale_to(f,target,lo):
    for _ in range(25):
        X=f(lo); m=t.maxang(X); 
        if abs(m/target-1)<1e-9: break
        lo*=target/m
    return X,lo
def flatU(): 
    U=np.zeros((t.N,4,4));U[...,0]=1; return U
def rot(U): return U     # common rotation is applied later, in test()
raw={k:np.load(f'ext_{k}.npy') for k in('c3','c2','c1','c0','i3')}
def test(name,U,bdir,dW,sgn=1):
    C=nz(t.V(U)); R=t.winframe(U)
    f=lambda s:t.match(U,build(U,s*bdir,C,R),C,R)
    W,s=scale_to(f,dW,dW)
    g=nz(rng.normal(size=(t.N,4))); U=t.gauge(U,g); W=t.gauge(W,g)
    h=nz(rng.normal(size=(t.N,4))); h[t.cent]=[1,0,0,0]; W=t.gauge(W,h)
    o,z,r=analyse(t,U,W)
    bz,y,_=IT.run(max(o['dU'],1e-12),o['dW'],'byk',verbose=False)
    S=o['dU']+o['dW']
    print(f"{name:34s} dU {o['dU']:.2e} dW {o['dW']:.2e} res {o['res']:.0e} err {o['err']:.0e} div {o['div']:.0e} | z_int/S {o['z_int']:.4f} z_cr/S {np.round(o['z_cr'],4)} | zmax {o['zmax']:.6f} bound {bz.max():.6f} | y {o['y']:.1e}<= {y:.1e} phi {o['phi']:.6f} eta/S {o['eta']:.3f} u_cr/dU {max(o['u_cr']):.2f} w_cr/dW {max(o['w_cr']):.2f}",flush=True)
    return o,z,r
e=np.eye(3)
n0=nz(rng.normal(size=3))
if __name__=="__main__":
    for kind,x in raw.items():
        b=x[:-1].reshape(t.N,4,1)*n0
        test(kind+' abelian, U flat',rot(flatU()),b,1/1300)
    b=raw['c3'][:-1].reshape(t.N,4,1)*n0
    for d in(1/400,1/200): test('c3 abelian, U flat',rot(flatU()),b,d)
    # U = minus the extremal field (not flat, abelian)
    for dU,dW in((1/20000,1/1300),(1/2600,1/2600),(1/800,1/800)):
        U,_=scale_to(lambda s:build(flatU(),-s*b,np.tile([1.,0,0,0],(t.nb,4,1)),None),dU,dU)
        test('c3, U=-extremal abelian',rot(U),2*b,dW)
    # random curved nonabelian U
    for dU,dW in((1/20000,1/1300),(1/1300,1/1300),(1/400,1/400)):
        base=rng.normal(size=(t.N,4,3)); U,_=scale_to(lambda s:ex(s*base),dU,dU/4); U=rot(U)
        test('c3, U random curved',U,b,dW)
        test('c3+10% noise, U random curved',U,b+.1*rng.normal(size=b.shape),dW)
    # U= -extremal in one direction + extremal of another kind in another colour
    b2=raw['c2'][:-1].reshape(t.N,4,1)*nz(rng.normal(size=3))
    for dU,dW in((1/20000,1/1300),(1/800,1/800)):
        U,_=scale_to(lambda s:build(flatU(),s*(-b+.3*b2),np.tile([1.,0,0,0],(t.nb,4,1)),None),dU,dU)
        test('c3, U=-extr+other colour',rot(U),2*b,dW)
