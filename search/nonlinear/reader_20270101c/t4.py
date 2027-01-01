from t2 import *
# c_{f,B} and uniqueness of the lift on curved fields; coarse side 4 once
def cfb(t,U,W):
    o,z,r=analyse(t,U,W); C=nz(t.V(U)); R=t.winframe(U); A=t.Afac(U,C,R); bl=0
    out=0
    for a in range(4):   # internal links of the source block of each face: use parity colouring of the torus of side 2: blocks with even/odd coordinate a
        par=(t.pos[:,a]//1+1)//3%t.M%2
        for q in(0,1):
            zi=z*(t.isint&(par==q)[:,None])[...,None]; d=np.linalg.solve(A,t.Dg(U,C,zi)[...,None])[...,0][:,a]; out=max(out,nrm(d).max())
    # lift again from z by newton, start y=0
    y=np.zeros((t.nb,4,3))
    for _ in range(8): y=y-np.linalg.solve(A,t.g(qm(U,ex(z+t.tau(R,y))),C)[...,None])[...,0]
    return o,out,nrm(z+t.tau(R,y)-r['a']).max()
b=raw['c3'][:-1].reshape(t.N,4,1)*n0
for dU,dW in((1/20000,1/7400),(1/3000,1/1300),(1/1300,1/300)):
    base=rng.normal(size=(t.N,4,3)); U,_=scale_to(lambda s:ex(s*base),dU,dU/4); C=nz(t.V(U)); R=t.winframe(U)
    W,s=scale_to(lambda s:t.match(U,build(U,s*(b+.3*rng0),C,R),C,R),dW,dW) if (rng0:=np.random.default_rng(3).normal(size=b.shape[:2]+(3,))) is not None else None
    g=nz(rng.normal(size=(t.N,4))); o,c,e=cfb(t,t.gauge(U,g),t.gauge(W,g)); print("dU 1/%d dW 1/%d: z_cr %.2e z_int %.2e |c_fB| %.2e  difference of a(z) and a %.1e"%(1/dU,1/dW,o['zmax'],o['z_int']*(dU+dW),c,e),flush=True)
t4=T(4); rg=np.random.default_rng(2)
U=ex(2e-4*rg.normal(size=(t4.N,4,3))); C=nz(t4.V(U)); R=t4.winframe(U); d=rg.normal(size=(4,3)); coord=np.cos(2*np.pi*t4.pos/12+1)
a_=3e-3*np.stack([np.outer(coord[:,(a+1)%4],d[a]) for a in range(4)],1)+2e-4*rg.normal(size=(t4.N,4,3))
W=t4.match(U,qm(U,ex(a_)),C,R); g=nz(rg.normal(size=(t4.N,4))); h=nz(rg.normal(size=(t4.N,4))); h[t4.cent]=[1,0,0,0]
o,z,r=analyse(t4,t4.gauge(U,g),t4.gauge(t4.gauge(W,g),h)); print("coarse side 4:",{k:(np.round(v,4).tolist() if isinstance(v,list) else float('%.3g'%v)) for k,v in o.items()})
