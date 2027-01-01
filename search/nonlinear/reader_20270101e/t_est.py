# direct tests of the single estimates of section 5 (floating point)
import numpy as np, jax, jax.numpy as jnp, json
from su2 import *
rng=np.random.default_rng(3)
# 1. one corner square, all orders: exact dS_p[c] - <Dc,Db+F> against parts 2+3+4 (no shift), pushed by ascent
def sq(b,C1,C4,F): return qm(qm(qm(qm(qexp(b[...,0,:]),qexp(Ad(C1,b[...,1,:]))),qexp(F)),qexp(-Ad(C4,b[...,2,:]))),qexp(-b[...,3,:]))
def Dq(b,C1,C4): return b[...,0,:]+Ad(C1,b[...,1,:])-Ad(C4,b[...,2,:])-b[...,3,:]
nrm=lambda v:jnp.sqrt(jnp.sum(v*v,-1)+1e-60)
def parts(b,c,F,C1,C4):
    S=lambda b:0.5*jnp.sum((sq(b,C1,C4,F)-jnp.array([1.,0,0,0]))**2,-1)
    dS=jax.jvp(S,(b,),(c,))[1]; lin=jnp.sum(Dq(c,C1,C4)*(Dq(b,C1,C4)+F),-1)
    th=nrm(qlog(sq(b,C1,C4,F))); B=nrm(b); c_=nrm(c); f=nrm(F); s2=(jnp.sum(B,-1)**2-jnp.sum(B*B,-1))/2
    way=th*(B[...,0]*c_[...,0]+(2*B[...,0]+B[...,1])*c_[...,1]+(2*B[...,3]+B[...,2])*c_[...,2]+B[...,3]*c_[...,3])
    dc=nrm(Dq(c,C1,C4)); return dS-lin,way+dc*(th**3/6+1.1*(s2+f*jnp.sum(B,-1))),dc
def ratio(v,C1,C4,size):
    b=size*v[...,0:4,:]/jnp.maximum(1,nrm(v[...,0:4,:]))[...,None]; c=v[...,4:8,:]; F=size*v[...,8,:]/jnp.maximum(1,nrm(v[...,8,:]))[...,None]
    a,bd,_=parts(b,c,F,C1,C4); return jnp.abs(a)/bd
g=jax.jit(jax.value_and_grad(lambda v,C1,C4,size:jnp.sum(ratio(v,C1,C4,size))),static_argnums=3)
for size in (0.0013,0.03):
    n=4000; v=jnp.array(rng.normal(size=(n,9,3))); q=lambda:(lambda h:jnp.array(h/np.linalg.norm(h,axis=1,keepdims=True)))(rng.normal(size=(n,4))); C1,C4=q(),q()
    r0=float(jnp.max(ratio(v,C1,C4,size))); m=jnp.zeros_like(v); best=0
    for it in range(400):
        val,gr=g(v,C1,C4,size); gr=gr/(nrm(gr.reshape(n,-1))[:,None,None]+1e-30); m=.9*m+gr; v=v+.02*m; best=max(best,float(jnp.max(ratio(v,C1,C4,size))))
    print(f"one square, lengths {size}: |dS - linear| / (parts 2+3+4): random {r0:.3f}, after ascent {best:.3f}",flush=True)
# 2. velocity around the square alone (part 2)
def wayr(v,C1,C4,size):
    b=size*v[...,0:4,:]/jnp.maximum(1,nrm(v[...,0:4,:]))[...,None]; c=v[...,4:8,:]; F=size*v[...,8,:]/jnp.maximum(1,nrm(v[...,8,:]))[...,None]
    S=lambda b:0.5*jnp.sum((sq(b,C1,C4,F)-jnp.array([1.,0,0,0]))**2,-1); dS=jax.jvp(S,(b,),(c,))[1]; Im=sq(b,C1,C4,F)[...,1:]; B=nrm(b); c_=nrm(c)
    way=nrm(Im)*(B[...,0]*c_[...,0]+(2*B[...,0]+B[...,1])*c_[...,1]+(2*B[...,3]+B[...,2])*c_[...,2]+B[...,3]*c_[...,3]); return jnp.abs(dS-jnp.sum(Dq(c,C1,C4)*Im,-1))/way
g2=jax.jit(jax.value_and_grad(lambda v,C1,C4,size:jnp.sum(wayr(v,C1,C4,size))),static_argnums=3)
v=jnp.array(rng.normal(size=(n,9,3))); m=jnp.zeros_like(v); best=0
for it in range(600):
    val,gr=g2(v,C1,C4,0.01); gr=gr/(nrm(gr.reshape(n,-1))[:,None,None]+1e-30); m=.9*m+gr; v=v+.02*m; best=max(best,float(jnp.max(wayr(v,C1,C4,0.01))))
print(f"part 2 alone, after ascent {best:.4f}")
