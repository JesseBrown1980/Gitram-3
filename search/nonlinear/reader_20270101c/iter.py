# own iteration for Theorem E (floating point), written from my derivation, before opening the draft's programs
import math, numpy as np, sys
from geom import *
R=Region(2); R1=Region(1)
B=R1.D.copy(); ctr=R1.si[(0,0,0,0)]; S=[i for i in range(81) if i!=ctr]; B=B[:,S]; K=abs(np.linalg.solve(B.T@B,B.T)); J1=np.array([R1.j(l) for l in range(216)])
J=np.array([R.j(l) for l in range(459)]); cr=np.zeros(459,bool); cr[R.cross]=True
P=defaultdict(Fr)
for w,c in face_paths(R).items(): P[reduce_word(w)]+=c
paths=[(float(c),np.array([l for l,s in to_links(R,w)[0]])) for w,c in P.items()]
sq=np.array([[l for l,s in w] for w in R.sqw]); insq=np.array([not any(cr[l] for l in r) for r in sq])
c2=1.1
def e2(v): s=v.sum(-1); return (s*s-(v*v).sum(-1))/2
def run(dU,dW,mode='flat155',verbose=True,rounds=40,lam=None):
    def frame(d):
        f=1.001*(J/2)*d/(1-18*d*d)
        if mode=='flat155': f[cr]=math.asin(7.5*d)+math.asin(8*d)
        else: k=J[cr]; f[cr]=np.arcsin((2*k+k*(k-1)/4)*d)+math.asin(8*d)
        return f
    u=frame(dU); w0=frame(dW)
    f1=lambda d:1.001*(J1/2)*d/(1-18*d*d)
    u1,w1=f1(dU),f1(dW); rho=0
    for _ in range(200):
        L=np.stack([u1/2,0*u1+rho,w1,0*u1+rho,u1/2],1)
        rho=(K@(u1+w1+c2*e2(L))).max()
    L=np.stack([u/2,0*u+rho,w0,0*u+rho,u/2],1)
    b=w0+u+2*rho+c2*e2(L); first=(b[~cr].max(),b[cr].max()); maxlen=[L.sum(1).max()]
    hist=[]
    for r in range(rounds):
        ew=c2*(u*b+u*u/4); w=u+b+ew
        def Gof(mask): 
            q=sq[mask]; maxlen.append(w[q].sum(1).max())
            return dU+dW+(c2*e2(w[q])+c2*e2(u[q])+ew[q].sum(1)).max()
        Gi=Gof(insq); b=np.where(cr,b,np.minimum(b,1.5*Gi))
        ew=c2*(u*b+u*u/4); w=u+b+ew
        G=Gof(np.ones(len(sq),bool)); m=0
        for c,ls in paths:
            sw=w[ls].sum(); su=u[ls].sum(); maxlen.append(sw)
            m+=c*(c2*e2(w[ls])+c2*e2(u[ls])+ew[ls].sum()+sw**3/6+su**3/6)
        b=np.where(cr,np.minimum(b,(3+J)*G+m),b); hist.append((Gi,G,m,b[~cr].max(),b[cr].max()))
        if r<1: ml0=max(maxlen)
    D=1.01*dU; e=1057/54*D*D; x=1-e; q=2*e/(2*x-e); Lam=2*e+(1-x+e)*q+q*q/2
    y=sum(c*b[ls].sum()**2 for c,ls in paths)/2/(1-Lam)
    z=b+np.where(cr,y,0)
    # squares Phi_p(z)
    Phi=[]
    nc=cr[sq].sum(1)
    ph=dU+dW+c2*e2(b[sq])+2*y*(nc==2); 
    corner=dU+dW+c2*6*b[cr].max()**2+4*y
    if verbose:
        print(f"dU=1/{1/dU:.0f} dW=1/{1/dW:.0f} mode {mode}: rho={rho:.6f} rho/(dU+dW)={rho/(dU+dW):.4f} first int {first[0]:.5f} cross {first[1]:.5f} maxlen {max(maxlen):.4f}")
        print("   G_int %.7f G %.7f m %.3e b_int %.6f b_cr %.6f | y %.3e  z_cr %.6f (1/%.1f)  by k %s"%(*hist[-1],y,z[cr].max(),1/z[cr].max(),[round(z[cr][J[cr]==k].max(),6) for k in range(4)]))
        print("   squares: inside/face %.6f corner %.6f ; internal link <= %.6f"%(ph.max(),corner,z[~cr].max()))
        mB=sum(c*b[[l for l in ls if not cr[l] and R.links[l][0][0]<=1]].sum() for c,ls in paths)/(1-Lam)
        print("   set K: internal %.6g (1/820=%.6g)  c_fB %.6g (1/3200=%.6g)  x %.6g (1/1700=%.6g)"%(z[~cr].max(),1/820,mB,1/3200,z[cr].max()+2*mB,1/1700))
    return z,y,hist
if __name__=="__main__":
    print("1/173=%.6f 1/205=%.6f 1/820=%.6f"%(1/173,1/205,1/820))
    for N in (1300,1200,7400,7100):
        for mode in('flat155','byk'): run(1/20000,1/N,mode)
    run(1/60000,1/60000); run(1/20000,1/60000); run(1/20000,1/1e9)
