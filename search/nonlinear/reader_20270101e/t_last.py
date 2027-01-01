import numpy as np, jax, jax.numpy as jnp, time, json, sys
from su2 import *
np.set_printoptions(precision=3,suppress=True,linewidth=170); rng=np.random.default_rng(8)
n3=np.array([0,0,1.0]); n1=np.array([1.,0,0])
# a. D read from the lowest corner is not covariant under a reflection: same square read from y+e_a
q=lambda:(lambda h:jnp.array(h/np.linalg.norm(h)))(rng.normal(size=4)); best=0
for _ in range(20000 if 0 else 2000):
    C1,C2,C3=q(),q(),q(); F=jnp.array(rng.normal(size=3)); F=F/jnp.linalg.norm(F)*0.01; C4=qm(conj(qexp(F)),qm(qm(C1,C2),conj(C3)))
    b=jnp.array(rng.normal(size=(4,3)))
    low=b[0]+Ad(C1,b[1])-Ad(C4,b[2])-b[3]; other=b[0]+Ad(C1,b[1])-Ad(qm(qm(C1,C2),conj(C3)),b[2])-b[3]   # way to link 3 over links 1 and 2
    best=max(best,float(jnp.linalg.norm(low-other)/(2*jnp.linalg.norm(F)*jnp.linalg.norm(b[2]))))
    if _>200: break
print("D from two corners: |difference| / (2|F||b3|), largest of 200:",round(best,4),flush=True)
L=Lat(3)
A=np.load("A_3_14.npy").reshape(81,4); B=np.load("A_3_7.npy").reshape(81,4)
C=qexp(jnp.array((A[...,None]*n3+B[...,None]*n1)/2500*.6)); b,_=L.solve(C)
# b. other starting points, and the action around the solution
for s in (0.001,0.004):
    r=L.proj(jnp.array(rng.normal(size=(L.NS,4,3)))); r=r/jnp.max(jnp.linalg.norm(r,axis=-1))*s; b2,_=L.solve(C,b0=b+r); print("start at distance",s,"-> same solution up to",float(jnp.max(jnp.abs(b2-b))))
S=lambda u:float(L._act(u,C,L.shift(u,C))); S0=S(b)
for s in (1e-5,1e-3): print("action minus minimum, over its quadratic form, for random z of size",s,[round((S(b+r*t)-S0)/(0.5*float(jnp.sum(L.D(r*t,C)**2))),4) for r,t in ((L.proj(jnp.array(rng.normal(size=(L.NS,4,3)))),s/4) for _ in range(3))])
# c. shift and its derivative against the bounds, links as large as K allows
Q=np.array(json.load(open("paths.json"))["Q"]); sig=np.array([.542,.614,.731,.856,.950,1.798,2.568,3.238])/2500
def shift_ratio(sm):
    x=L.x; ph=sum(np.cos(2*np.pi*(x@k)/9+p) for k,p in ((rng.integers(-1,2,size=4),rng.uniform(0,6)) for _ in range(3))) if sm else 1
    r=np.array(L.proj(jnp.array(rng.normal(size=(1 if sm else L.NS,4,3))*(ph[:,None,None] if sm else 1)+0.0*np.zeros((L.NS,4,3))))); r*=1/(np.linalg.norm(r,axis=-1)/sig[L.lk]).max(); r=jnp.array(r)
    c=L.proj(jnp.array(rng.normal(size=(L.NS,4,3)))); e=1e-3*sig.max(); sh=L.shift(r,C); ds=(L.shift(r+e*c,C)-L.shift(r-e*c,C))/(2*e)
    cn=np.linalg.norm(np.array(c),axis=-1); W1=np.array([cn[L.lk==k].sum() for k in range(8)]); bb=sig.copy(); bb[4:]+=.010/2500
    return float(jnp.max(jnp.linalg.norm(sh,axis=-1)))*2500/.010, float(jnp.sum(jnp.linalg.norm(ds,axis=-1)))/float(W1@(Q@bb))*(1-11*bb.max())
for sm in (0,1): print("shift / bound, sum|s'| / bound:",["%.3f %.3f"%shift_ratio(sm) for _ in range(3)],flush=True)
if len(sys.argv)>1:
    L5=Lat(5)
    for k,nm in ((14,"k0"),(7,"c3")):
        t=time.time(); A=np.load(f"A_5_{k}.npy").reshape(625,4); C=qexp(jnp.array(A[...,None]*n3/2500)); b,n=L5.solve(C,tol=1e-9); r=L5.report(b,C)
        print("5 blocks, worst",nm,"links",np.array(r["links"]),"squares",np.array(r["theta"]),"avg %.0e time %.0f"%(r["avgerr"],time.time()-t),flush=True)
