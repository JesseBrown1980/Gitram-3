# Second look, section 6 step 3: density of u=tan(theta) in closed form, own check.
# exact: f(u)=int (u b^2/(pi p r)) 1{b>0,|p-ry|<ub<p+ry} dx, b=zpar+rx, y=sqrt(1-x^2)
import numpy as np
r=1/27
def f(u,p,zp,n=400000):
    # integrate over x by finding the set exactly: for each sign of x use y as variable with dx=y dy/|x|; u tiny needs a window in y
    tot=0
    for sg in (1,-1):
        lo,hi=max(0,(abs(p-u)-1.2*u*0-abs(0)))/r,0
        # window: ry in [|p-ub|,p+ub] with 0<=b<=1 -> ry in [max(0,p-u), p+u]
        a,bb=max(0,p-u)/r,min(1,(p+u)/r)
        if a>=1: continue
        # substitute y=sin(t) to remove the singularity at y=1
        t=np.linspace(np.arcsin(a),np.arcsin(bb),n+1); t=(t[1:]+t[:-1])/2; dt=(np.arcsin(bb)-np.arcsin(a))/n
        y=np.sin(t); x=sg*np.cos(t); b=zp+r*x; ok=(b>0)&(np.abs(p-r*y)<u*b)&(u*b<p+r*y)
        tot+=(u*b*b/(np.pi*p*r)*ok*y).sum()*dt        # dx = |sin t| dt = y dt
    return tot
# 1. against Monte Carlo at a coarse u
rng=np.random.default_rng(1); n=6_000_000
for p,zp in ((r/2,.5),(r,.9),(.15*r,.5),(.02*r,.9),(1.01*r,.3)):
    u0,u1=.018,.022
    a=rng.normal(size=(n,4)); a/=np.linalg.norm(a,axis=1,keepdims=True)
    b=zp+r*a[:,0]; q=np.sqrt((p+r*a[:,1])**2+r*r*(a[:,2]**2+a[:,3]**2)); w=q/b
    mc=((b>0)&(w>u0)&(w<u1)).mean()/(u1-u0); th=np.mean([f(u,p,zp,40000) for u in np.linspace(u0,u1,21)])
    print("p/r %.2f zpar %.1f  Monte Carlo %.3f +- %.3f  closed form %.3f"%(p/r,zp,mc,np.sqrt(mc/(u1-u0)/n),th))
# 2. worst ratio to the two bounds, tiny u
w1=w2=0
for u in (1e-4,1e-6,1e-9,1e-12):
    for p in np.concatenate([np.array([.25,.3,.5,.9,.999,1,1.0001,1.1,3,20])*r]):
        for zp in (0,.1*r,r,.3,.6,.99*np.sqrt(max(0,(26/27)**2-p*p))):
            if zp*zp+p*p<=(26/27)**2: w1=max(w1,f(u,p,zp,20000)/u)
    for p in np.array([.2499,.2,.1,.01,1e-3])*r:
        for zp in (.5*r,1.01*r,.5,26/27*.9999): w2=max(w2,f(u,p,zp,20000)/u**2)
    for k in (1e-3,.1,.5,.99,1,1.01,2,10,1e3):
        p=k*u
        if p<r/4:
            for zp in (.5*r,1.01*r,.5,26/27*.9999): w2=max(w2,f(u,p,zp,20000)/u**2)
print("largest density/u for p>=r/4: %.1f (bound 1900); largest density/u^2 for p<r/4: %.0f (bound 54000)"%(w1,w2))
from math import pi,sqrt,exp
from scipy.integrate import quad
for tau in (1e-2,1e-3):
    I=quad(lambda t:exp(-t*t/2/tau**2)*2/pi*np.sin(t)**2,0,100*tau if 100*tau<pi else pi,points=[tau,5*tau],limit=200)[0]; print("sup kappa * tau^3 =",1/I*tau**3)
