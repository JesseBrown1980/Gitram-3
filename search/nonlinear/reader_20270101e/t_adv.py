import numpy as np, jax, jax.numpy as jnp, time, sys
from su2 import *
np.set_printoptions(precision=3,suppress=True,linewidth=170)
L=Lat(3); rng=np.random.default_rng(5); names="i0 i1 i2 i3 c0 c1 c2 c3 s0 s1 s2 f0 f1 f2 k0 k1 k2".split()
thm=np.array([1.00]*3+[1.64]*3+[3.64]*3); lk=np.array([.86]*4+[3.24]*4)
def full_stat(b,C): # unprojected gradient of S - mu g: has to vanish on every link, also in gauge directions
    g=np.array(L.grad(b,C)); W=L.field(b,C,L.shift(b,C)); return np.abs(g).max()
def run(tag,C):
    t=time.time(); b,n=L.solve(C); r=L.report(b,C); d=r["delta"]
    print(f"{tag:42s} delta 1/{1/d:7.1f} links {np.array(r['links'])} squares {np.array(r['theta'])} | all-link grad {full_stat(b,C):.1e} avg {r['avgerr']:.0e} ({time.time()-t:.0f}s)",flush=True); return r
mx=np.zeros(17)
def upd(r): mx[:]=np.maximum(mx,np.concatenate([r["links"],r["theta"]]))
n3=np.array([0,0,1.0])
for k in [16,14,7,13,10,3]:
    A=np.load(f"A_3_{k}.npy").reshape(81,4)
    for d in ([1/2500,1/60] if k in(16,14,7) else [1/2500]):
        upd(run(f"worst {names[k]} one colour",qexp(jnp.array(A[...,None]*n3*d))))
A=np.load("A_3_14.npy").reshape(81,4); B=np.load("A_3_7.npy").reshape(81,4)
for d in (1/2500,1/100,1/30):
    upd(run("k0 colour 3 + c3 colour 1",qexp(jnp.array((A[...,None]*n3+B[...,None]*np.array([1.,0,0]))*d*.6))))
tor=np.array([.9,-.5,.7,1.1])[None,:,None]*n3
for d in (1/2500,1/100):
    upd(run("worst k0 colour 3, toron colour 3",qexp(jnp.array(tor+A[...,None]*n3*d))))
    c=np.array([1.,0,0]); C=qm(qexp(jnp.array(A[...,None]*c*d*.3)),qexp(jnp.array(np.broadcast_to(tor,(81,4,3))))); upd(run("worst k0 colour 1 over a toron colour 3",C))
print("largest ratios seen: links",mx[:8]," squares",mx[8:]); print("theorem, first row    : links",lk," squares",thm)
