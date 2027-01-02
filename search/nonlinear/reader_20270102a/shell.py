# Monte Carlo (measured, not evidence): P(dist(H,C)<t)/t^2 for V=z+ra, a uniform on S^3; the proof of III.3 gives density <= 4t/(pi r p)(1+..), p>=r/4, so P/t^2 <= 1856 at worst
import numpy as np
rng=np.random.default_rng(7); r=1/27; n=4_000_000
def rho(z,C,t):
    a=rng.normal(size=(n,4)); a/=np.linalg.norm(a,axis=1,keepdims=True); V=z+r*a; c=(V@C)/np.linalg.norm(V,axis=1); return np.count_nonzero(c>np.cos(t))/n
C=np.array([1.,0,0,0]); w=0
for p in (0,r/4,r/2,r,1.02*r,.3):
    for zp in (0,.5*r,r,.5,.95):
        for t in (.02,.05):
            if zp*zp+p*p<=(26/27)**2: m=rho(np.array([zp,p,0,0]),C,t)/t**2; w=max(w,m); print("p/r %.2f z_par/r %.2f t %.2f P/t^2 %.3f"%(p/r,zp/r,t,m))
print("largest",w)
