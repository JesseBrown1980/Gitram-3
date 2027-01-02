# Floating point test of part III, steps 2, 3 and 5, for one axial link a on S^3 (own code).
# V=z+ra, H=V/|V|, kernel k(dist(H,C)) = exp(-t^2/2tau^2) for t<=R, 0 beyond (hard edge, jump made large on purpose), S(a)=sum_j (1-a.g_j), six staples.
# Near branch a ~ C: d/ds int k(H, e^{sw}C) e^{-bS} da   against   int F k e^{-bS} da,  F=div X - b X S.
import numpy as np
rng=np.random.default_rng(7); r=1/27
def q(a,b): return np.stack([a[...,0]*b[...,0]-a[...,1]*b[...,1]-a[...,2]*b[...,2]-a[...,3]*b[...,3],
 a[...,0]*b[...,1]+a[...,1]*b[...,0]+a[...,2]*b[...,3]-a[...,3]*b[...,2],
 a[...,0]*b[...,2]-a[...,1]*b[...,3]+a[...,2]*b[...,0]+a[...,3]*b[...,1],
 a[...,0]*b[...,3]+a[...,1]*b[...,2]-a[...,2]*b[...,1]+a[...,3]*b[...,0]],-1)
def ex(v): 
    t=np.linalg.norm(v,axis=-1,keepdims=True); return np.concatenate([np.cos(t),v*np.sinc(t/np.pi)],-1)
def unit(eps): return ex(eps*rng.normal(size=3))
dot=lambda a,b:(a*b).sum(-1,keepdims=True)
def X(a,z,w):
    V=z+r*a; wV=q(np.broadcast_to(w,V.shape),V); h=dot(a,V); return (wV-dot(a,wV)/h*V)/r
def divX(a,z,w):
    # divergence on S^3: extend X by a/|a|, trace of the derivative in R^4 minus the normal part (normal derivative of extension is 0; X tangent)
    e=1e-5; d=0
    for i in range(4):
        u=np.zeros(4); u[i]=e
        f=lambda b:X(b/np.linalg.norm(b,axis=-1,keepdims=True),z,w)[...,i]
        d=d+(f(a+u)-f(a-u))/(2*e)
    return d[...,None]
def nodes(R,nt=24,nu=24,nphi=48):
    t,wt=np.polynomial.legendre.leggauss(nt); t=(t+1)*R/2; wt=wt*R/2
    u,wu=np.polynomial.legendre.leggauss(nu); ph=np.arange(nphi)*2*np.pi/nphi
    T,Ug,P=np.meshgrid(t,u,ph,indexing='ij'); s=np.sqrt(1-Ug**2)
    v=np.stack([T*s*np.cos(P),T*s*np.sin(P),T*Ug],-1).reshape(-1,3)
    W=(wt[:,None,None]*wu[None,:,None]*(2*np.pi/nphi)*np.ones_like(P)*np.sin(T)**2).reshape(-1,1)   # Haar measure of H on S^3 (area 2 pi^2)
    return v,W,T.reshape(-1,1)
def a_of(H,z,br):
    hz=dot(H,z); t=hz+br*np.sqrt(hz**2-dot(z,z)+r*r); return (t*H-z)/r, t
def jac(H,a,t):
    # da/dH : V=tH, sphere of radius r about z; area element r^3 da = t^3 dH/|cos angle(H, normal a)|
    return t**3/(r**3*np.abs(dot(H,a)))
def integral(z,C,g,b,tau,R,f=None,br=+1,N=(40,40,72)):
    v,W,T=nodes(R,*N); H=q(ex(v),np.broadcast_to(C,(len(v),4))); a,t=a_of(H,z,br)
    S=sum(1-dot(a,gj) for gj in g); k=np.exp(-T**2/(2*tau**2)); w=W*jac(H,a,t)*k*np.exp(-b*S)
    return (w if f is None else w*f(a)).sum()/(2*np.pi**2)
worst=0
for trial in range(10):
    C=unit(1.0); w=np.append(0,rng.normal(size=3)); w/=np.linalg.norm(w)
    # z: the other 26/27 of the mean, curved
    z=sum(q(unit(.01),C) for _ in range(26))/27
    g=[q(unit(.08),C) for _ in range(6)]; b=rng.uniform(5,500); tau=0.01; R=0.012     # jump e^{-0.72}
    J=lambda s:integral(z,q(ex(s*w[1:]),C),g,b,tau,R)
    e=3e-4; num=(8*(J(e)-J(-e))-(J(2*e)-J(-2*e)))/(12*e)
    F=lambda a:divX(a,z,w)-b*sum(-dot(X(a,z,w),gj) for gj in g)
    new=integral(z,C,g,b,tau,R,F)
    # identities of step 2 at random points
    a=q(ex(rng.normal(size=(50,3))*.1),np.broadcast_to(C,(50,4))); x=X(a,z,w); V=z+r*a; H=V/np.linalg.norm(V,axis=1,keepdims=True)
    d=1e-6; f=lambda a:(lambda V:V/np.linalg.norm(V,axis=1,keepdims=True))(z+r*a/np.linalg.norm(a,axis=1,keepdims=True))
    DH=(f(a+d*x)-f(a-d*x))/(2*d); err=np.abs(DH-q(np.broadcast_to(w,H.shape),H)).max(); tan=np.abs(dot(a,x)).max()
    worst=max(worst,abs(num/new-1))
    print("trial",trial,"dJ/ds numeric %.8e  int F k e^-bS %.8e  ratio-1 %.1e | DH[X]-wH %.1e, a.X %.1e, |X| max %.3f, sup|div X| %.1f"%(num,new,num/new-1,err,tan,np.linalg.norm(x,axis=1).max(),np.abs(divX(a,z,w)).max()))
print("worst relative difference",worst)
# far branch a ~ -C exists: value of the constraint there and action
C=np.array([1.,0,0,0]); z=26/27*C; a,t=a_of(C[None],z,-1); print("second solution a =",a,"V =",t,"h=a.V",dot(a,z+r*a))
# density of the angle at small t, worst z by search: rho(t)/t
def rho(z,C,t,n=4_000_000):
    a=rng.normal(size=(n,4)); a/=np.linalg.norm(a,axis=1,keepdims=True); V=z+r*a; c=(V@C)/np.linalg.norm(V,axis=1); return np.count_nonzero(c>np.cos(t))/n
