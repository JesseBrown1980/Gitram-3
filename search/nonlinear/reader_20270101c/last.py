import math,numpy as np
import iter as I
from iter import *
# (1) the author's coarser bookkeeping (worst kind everywhere, s^2/2 on paths) in my own code
def coarse(dU,dW,ew_on=True,sharp=False,fine=False):
    fr=lambda d:1.001*(J/2)*d/(1-18*d*d)
    def F(d):
        f=fr(d); k=J[cr]
        if sharp: f[cr]=np.array([6,6.642,7.0865,7.3149])[k]*d*1.001
        else: a=(2*k+k*(k-1)/4)*d; f[cr]=a+a**3+8*d+(8*d)**3
        return f
    u,w0=F(dU),F(dW); S_=dU+dW; rho=5*S_
    for _ in range(100):
        v=np.array([1.5*1.001*dU/2,rho,1.5*1.001*dW/(1-18*dW*dW),rho,1.5*1.001*dU/2]); rho=4.751191*1.001*S_/(1-18*dW**2)+5.365477*1.1*(v.sum()**2-(v*v).sum())/2
    b=u+w0+2*rho+1.1*e2(np.stack([u/2,0*u+rho,w0,0*u+rho,u/2],1)); first=b.max()
    for r in range(60):
        ew=1.1*(u*b+u*u/4) if ew_on else 0*u; w=u+b+ew; i=~cr
        Mx=lambda x:(x[i].max(),x[cr].max())
        P4=lambda a:1.1*6*a*a; Pm=lambda a,c:1.1*(a*a+c*c+4*a*c)
        gi=S_+P4(w[i].max())+P4(u[i].max())+4*ew[i].max()
        ga=S_+Pm(*Mx(w))+Pm(*Mx(u))+2*sum(Mx(ew))
        m=sum(c*(1.1*w[l].sum()**2/2+1.1*u[l].sum()**2/2+ew[l].sum()+w[l].sum()**3/6+u[l].sum()**3/6) for c,l in paths)
        b=np.where(cr,b,np.minimum(b,1.5*gi)) if r<5 else np.where(cr,np.minimum(b,(3+J)*max(gi,ga)+m),np.minimum(b,1.5*gi))
    y=1.0004*sum(c*b[l].sum()**2 for c,l in paths)/2; a=b[cr].max(); return first,b[~cr].max(),a+y,S_+1.1*6*a*a+4*y,y
for a in((1/20000,1/1300),(1/20000,1/7400),(1/60000,1/60000)): print("author's bookkeeping, my code: first %.6f int %.6f cross %.6f squares %.6f lift %.7f"%coarse(*a))
for N in(1290,1280,1270,1260,1250,1240,1230): 
    print(N,"cross now %.6f | sharp frames, no r-terms %.6f"%(coarse(1/20000,1/N)[2],coarse(1/20000,1/N,False,True)[2]),"allowed %.6f"%(1/173))
# (2) numbers of sections 1 and 6
b10=9**10;s=1-math.cos(1/1300); print("1-cos",s,"beta*s at 9^10",b10*s,"e^-beta s at 9^7",math.exp(-9**7*s))
print("per block at 9^14: 324 links",1.5*324*math.log(9**14),"240 free links",1.5*240*math.log(9**14))
ww=(1/math.tanh(.5))**4; print("sum of e^-|x| over Z^4",ww,"action per block of Y",s/ww,"beta needed for 15000 per block",15000*ww/s,"=9^%.2f"%(math.log(15000*ww/s)/math.log(9)),"background angle with the same action per block",math.sqrt(2*s/ww/486))
# (3) step 2 of section 6: sources in the 8 neighbours of one block
import itertools
src=[tuple(s*(i==a) for i in range(4)) for a in range(4) for s in(1,-1)]
E=lambda x:sum(math.exp(-sum(abs(p-q) for p,q in zip(x,y))) for y in src)
v=sorted(((E(x),x) for x in itertools.product(range(-3,4),repeat=4)),reverse=True); print("weighted energy: centre",v[0],"next",v[1])
