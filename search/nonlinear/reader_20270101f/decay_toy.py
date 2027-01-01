# attack on (2) and (3) in a small model: 4 groups on a line (one variable each, two different scales), box K with walls that bite, V convex (quadratic + quartic). float quadrature.
import numpy as np
rng=np.random.default_rng(11)
m=29; u=(np.arange(m)+.5)/m*2-1
G=np.stack(np.meshgrid(*[u]*4,indexing="ij"),-1)        # points of the box [-1,1]^4
pos=np.arange(4.)
worst2=0; worst3=0; worstBL=0; cases=0
for trial in range(400):
    mu=rng.choice([.1,.3,.6])
    scale=np.array([1.,rng.choice([1,30.]),1.,rng.choice([1,30.])])*rng.choice([.3,2,10.])   # two scales
    A=np.diag(rng.uniform(1,3,4))
    for i in range(3): A[i,i+1]=A[i+1,i]=rng.uniform(-1,1)
    s=np.sqrt(scale); H=s[:,None]*A*s[None]
    quart=rng.uniform(0,3)*scale.mean()
    l=rng.normal(size=4)*scale*rng.choice([0,1.])
    V=.5*np.einsum("...i,ij,...j",G,H,G)+quart*(((G[...,0]-G[...,1])**4)+(G[...,2]-G[...,3])**4)/12+G@l
    # D^2V at the points: H + quart*(d01^2 vv^T + d23^2 ww^T); weighted form is affine in d01^2,d23^2 in [0,4]: check at the 4 corners
    def best_floor(sg):
        E=np.diag(np.exp(sg*mu*pos)); Ei=np.diag(np.exp(-sg*mu*pos)); lo=np.inf
        v=np.array([1,-1,0,0.]);w=np.array([0,0,1,-1.])
        for a in (0,4):
            for b in (0,4):
                M=H+quart*(a*np.outer(v,v)+b*np.outer(w,w)); B=E@M@Ei; B=(B+B.T)/2
                lo=min(lo,np.linalg.eigvalsh(B/s[:,None]/s[None])[0])
        return lo
    c=min(best_floor(1),best_floor(0))
    if c<=.02: continue
    cases+=1
    D=c*scale                                            # |eta|_*^2 = sum D eta^2 ; weighted convexity >= |.|_*^2
    p=np.exp(-(V-V.min())); p/=p.sum()
    for k in range(6):
        # F depends on groups 0..a, h on groups b..3 ; monotone profiles of random steepness
        a=rng.integers(0,2); b=rng.integers(2,4); st=rng.choice([.5,3.,12.]); cF=rng.normal(size=a+1); ch=rng.normal(size=4-b); t0=rng.uniform(-.5,.5)
        xF=G[...,:a+1]@cF; xh=G[...,b:]@ch
        F=np.tanh(st*(xF-t0)); dF=(st*(1-F**2))[...,None]*cF
        h=xh; 
        wF=np.sqrt(((dF*np.exp(mu*pos[:a+1]))**2/D[:a+1]).sum(-1)).max()      # phi = -mu*pos : e^{-phi} = e^{mu pos}
        wh=np.sqrt(((ch*np.exp(-mu*pos[b:]))**2/D[b:]).sum())
        cov=(p*F*h).sum()-(p*F).sum()*(p*h).sum()
        worst2=max(worst2,abs(cov)/(wF*wh))
    # Brascamp-Lieb with walls
    ch=rng.normal(size=4); h=G@ch; var=(p*h*h).sum()-(p*h).sum()**2; worstBL=max(worstBL,var/((ch**2/(c*scale)).sum()))
print("cases",cases,": largest |Cov|/bound in (2): %.4f ; largest Var/bound (Brascamp-Lieb): %.4f  (must be <= 1)"%(worst2,worstBL))
