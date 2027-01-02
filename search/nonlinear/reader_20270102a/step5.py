# Second look, steps 2 and 5 with BOTH branches, smoothed kernel and a cutoff chi that falls inside the support (own code, floating point).
# d/ds int k_eps(dist(H,e^{sw}C)) e^{-bS} da  ==  int [F k_eps + (1-chi) kdot_eps] e^{-bS} da,  F = div(chi X) - b (chi X) S
import numpy as np, sys
sys.path.insert(0,'../own'); sys.dont_write_bytecode=True
rng=np.random.default_rng(11); r=1/27
def q(a,b): return np.stack([a[...,0]*b[...,0]-a[...,1]*b[...,1]-a[...,2]*b[...,2]-a[...,3]*b[...,3],
 a[...,0]*b[...,1]+a[...,1]*b[...,0]+a[...,2]*b[...,3]-a[...,3]*b[...,2],
 a[...,0]*b[...,2]-a[...,1]*b[...,3]+a[...,2]*b[...,0]+a[...,3]*b[...,1],
 a[...,0]*b[...,3]+a[...,1]*b[...,2]-a[...,2]*b[...,1]+a[...,3]*b[...,0]],-1)
def ex(v):
    t=np.linalg.norm(v,axis=-1,keepdims=True); return np.concatenate([np.cos(t),v*np.sinc(t/np.pi)],-1)
dot=lambda a,b:(a*b).sum(-1,keepdims=True)
st=lambda t:(lambda t:3*t*t-2*t**3)(np.clip(t,0,1))
def nodes(R,e,nt,nu,nphi):
    T=[];WT=[]
    for lo,hi in ((0,R-e),(R-e,R)):
        t,w=np.polynomial.legendre.leggauss(nt); T.append((t+1)*(hi-lo)/2+lo); WT.append(w*(hi-lo)/2)
    t=np.concatenate(T); wt=np.concatenate(WT); u,wu=np.polynomial.legendre.leggauss(nu); ph=np.arange(nphi)*2*np.pi/nphi
    A,U,P=np.meshgrid(t,u,ph,indexing='ij'); s=np.sqrt(1-U**2); v=np.stack([A*s*np.cos(P),A*s*np.sin(P),A*U],-1).reshape(-1,3)
    return v,(wt[:,None,None]*wu[None,:,None]*2*np.pi/nphi*np.ones_like(P)*np.sin(A)**2).reshape(-1,1),A.reshape(-1,1)
tau,R,eps=.006,.009,.002
k=lambda t:np.exp(-t*t/2/tau**2)*(1-st((t-R+eps)/eps))
def dk(t,d=1e-7): return (k(t+d)-k(t-d))/(2*d)
def test(far_weight):
    C=ex(rng.normal(size=3)); w=rng.normal(size=3); w/=np.linalg.norm(w); W=np.append(0,w)
    z=sum(q(ex(.01*rng.normal(size=3)),C) for _ in range(26))/27
    g=[q(ex(.1*rng.normal(size=3)),C) for _ in range(6)]; b=far_weight
    S=lambda a:sum(1-dot(a,x) for x in g)
    s0=np.median([float(1-x@C) for x in g]); lo,hi=.3*s0,4*s0              # chi falls inside the region
    def chi(a):
        h=dot(a,z+r*a); c=st((h-.9)/.09)
        for x in g: c=c*(1-st((1-dot(a,x)-lo)/(hi-lo)))
        return c
    def Y(a):
        V=z+r*a; wV=q(np.broadcast_to(W,V.shape),V); h=dot(a,V); c=chi(a); hh=np.where(h>.5,h,1); return c*(wV-dot(a,wV)/hh*V)/r
    def divY(a,e=1e-5):
        d=0; n=lambda b:b/np.linalg.norm(b,axis=-1,keepdims=True)
        for i in range(4):
            u=np.zeros(4); u[i]=e; d=d+(Y(n(a+u))[...,i]-Y(n(a-u))[...,i])/(2*e)
        return d[...,None]
    v,w3,T=nodes(R,eps,28,36,72)
    def parts(C1):
        out=[]
        for br in (1,-1):
            H=q(ex(v),np.broadcast_to(C1,(len(v),4))); hz=dot(H,z); t=hz+br*np.sqrt(hz**2-dot(z,z)+r*r); a=(t*H-z)/r
            out.append((a,H,w3*t**3/(r**3*np.abs(dot(H,a)))/(2*np.pi**2)*np.exp(-b*S(a))))
        return out
    J=lambda s:sum((m*k(T)).sum() for _,_,m in parts(q(ex(s*w),C)))
    e=2e-4; num=(8*(J(e)-J(-e))-(J(2*e)-J(-2*e)))/(12*e)
    reg=res=reg2=0; c_range=[]
    th=lambda H,C1:np.arccos(np.clip(dot(H,C1),-1,1))
    for a,H,m in parts(C):
        d=1e-6; f=lambda s:np.linalg.norm(H-q(ex(s*w),C),axis=1,keepdims=True)
        td=(2*np.arcsin(f(d)/2)-2*np.arcsin(f(-d)/2))/(2*d); c=chi(a); y=Y(a); F=divY(a)-b*sum(-dot(y,x) for x in g)
        reg+=(m*F*k(T)).sum(); res+=(m*(1-c)*dk(T)*td).sum(); c_range.append((c.min(),c.max()))
    print("numeric %.7e  regular %.3e + residual %.3e = %.7e  ratio-1 %.1e  chi on the branches %s"%(num,reg,res,reg+res,num/(reg+res)-1,[(round(float(x),2),round(float(y),2)) for x,y in c_range]))
for b in (.3,1,3,10,30): test(b)
