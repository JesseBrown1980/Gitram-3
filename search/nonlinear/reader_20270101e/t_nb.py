# N_b(c) for the whole lattice, c = n w (response of one kind), b pushed to the edge of K
import numpy as np, jax, jax.numpy as jnp, sys
from su2 import *
L=Lat(3); rng=np.random.default_rng(2); d=1/2500; names="i0 i1 i2 i3 c0 c1 c2 c3 s0 s1 s2 f0 f1 f2 k0 k1 k2".split()
sig=np.array([.542,.614,.731,.856,.950,1.798,2.568,3.238])*d; rho=np.array([.997,.926,.943,1.5,1.559,1.635,2.3,2.98,3.70])*d; phi=np.array([2.192,2.906,3.634])*d
par={16:.126+.001+.282+.255}
A=np.load("A_3_16.npy").reshape(81,4); B=np.load("A_3_7.npy").reshape(81,4)
C=qexp(jnp.array((A[...,None]*np.array([0,0,1.])+B[...,None]*np.array([1.,0,0]))*d*.7)); F,_=L.F(C); L.setup()
b0,_=L.solve(C); Hn=jax.jit(lambda v:L._H(v,C)); lin=jax.jit(lambda b,c:jnp.sum(L.D(c,C)*(L.D(b,C)+F)))
def viol(b):
    nb=np.linalg.norm(np.array(b),axis=-1); D=np.array(L.D(b,C)); nd=np.linalg.norm(D,axis=-1); nf=np.linalg.norm(D+np.array(F),axis=-1)
    return max((nb/sig[L.lk]).max(),(nd/rho[L.sk]).max(),(nf/np.concatenate([[1e9]*6,phi])[L.sk]).max())
def toK(b):
    lo,hi=0,1. 
    if viol(b)<=1:
        hi=1
        while viol(b0+(b-b0)*hi)<=1: hi*=1.5
    for _ in range(25):
        m=(lo+hi)/2
        if viol(b0+(b-b0)*m)<=1: lo=m
        else: hi=m
    return b0+(b-b0)*lo
def N(b,c): return float(jnp.sum(L.grad(b,C)*c)-lin(b,c))
import subprocess
for k in (16,7):
    subprocess.run(["./resp","3",str(k),"w_3.bin"],stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL); w=np.fromfile("w_3.bin").reshape(-1,4)
    c=L.proj(jnp.array(w[...,None]*np.array([0,1.,0])))
    for sg in (1,-1):
        b=toK(b0+L.proj(jnp.array(rng.normal(size=(L.NS,4,3))*d))); r=[abs(N(b,c))/d]
        for it in range(40):
            e=1e-4; gr=(L.proj(L.grad(b+e*c,C))-L.proj(L.grad(b-e*c,C)))/(2*e)-Hn(c); gr=sg*gr; gr=gr/jnp.max(nrm_:=jnp.linalg.norm(gr,axis=-1)); b=toK(b+gr*2*d); r.append(abs(N(b,c))/d)
        print(names[k],"sign",sg,"|N_b(c)|/delta random %.4f, after ascent %.4f"%(r[0],max(r)),"bound of parts 2 to 5:",par.get(k,"about 0.55"),"viol %.3f"%viol(b),flush=True)
