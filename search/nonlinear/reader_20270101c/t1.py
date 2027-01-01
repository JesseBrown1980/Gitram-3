from torus import *
t=T(2); rng=np.random.default_rng(1)
def rnd(eps): return ex(eps*rng.normal(size=(t.N,4,3)))
def scaled(target,gen):
    lo=1.0
    for _ in range(30):
        X=gen(lo); m=t.maxang(X); lo*=target/m
        if abs(m/target-1)<1e-10: break
    return X
base=rng.normal(size=(t.N,4,3))
U=scaled(1/500,lambda s:ex(1e-3*s*base)); g=nz(rng.normal(size=(t.N,4))); U=t.gauge(U,g)
V=t.V(U); C=nz(V); R=t.winframe(U)
b2=rng.normal(size=(t.N,4,3))
W=qm(U,ex(2e-3*b2)); W=t.match(U,W,C,R); h=nz(rng.normal(size=(t.N,4))); h[t.cent]=[1,0,0,0]; W=t.gauge(W,h)
o,z,r=analyse(t,U,W)
for k,v in o.items(): print(k,v)
