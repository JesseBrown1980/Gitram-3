# the proposition without any credit for what happens in Y:  G = sum_good (s(W)-s(W')) - sum_touch s(W')  >=  -(t'|Y|)?   nonlinear, adversarial
import numpy as np, jax, jax.numpy as jnp
import t_formula2 as T
from su2 import *
from t_formula2 import L,n,r,eta,eps,d1,eps0,adam
key=jax.random.PRNGKey(23); rng=np.random.default_rng(3)
for Y in ([(0,0,0,0)],[(0,0,0,0),(1,0,0,0),(2,1,1,0)]):
    S=T.setup(Y); key,k1,k2=jax.random.split(key,3); C=L.coarse(k1,eps); v=jax.random.normal(k2,(3,)*4+(4,3)); v=v/nrm(v)[...,None]*eta; good=jnp.asarray(S['good']); up=jnp.asarray(S['up'])
    allowed=(54*.75*eps0**2*np.exp(r)*S['uB'].sum()+864*5.5*eps0**2*len(Y))
    def G(b):
        s0,s1,_,_,W2=T.parts(S,b,v,C); return jnp.where(good,s0-s1,-s1).sum(), jnp.where(good,up*s0,0).sum(), W2
    # 1. tiny fields that play against the curvature of C: maximise -G/allowed
    f=lambda z: -G(1e-9*z)[0]/allowed
    best,zb=adam(f,jnp.asarray(rng.normal(size=(n,)*4+(4,3)))*.1,120,.05)
    print('|Y|',len(Y),'tiny fields: largest increase of the action / allowed (t prime of this torus): start',float(f(zb*0)),'after ascent %.4f'%best,flush=True)
    # 2. fields at the largest allowed size: largest square owned by a good block that touches only good blocks has the angle delta_1
    def full(z):
        b=L.project(z); b,_=T.outer(S,b,v); W,_=L.links(b,0*v,C); q=jnp.where(good,T.norms(ql(L.plaq(W))),0); return b*(d1/q.max())
    def h(z):
        g,u,_=G(full(z)); return -g/u
    for name in ('random','near the bad block','smooth, three colours'):
        z=rng.normal(size=(n,)*4+(4,3))
        if name[0]=='n': z=z*np.exp(-2.*np.maximum(0,np.abs((np.indices((n,)*4)-1+4)%9-4).max(0)-2))[...,None,None]
        if name[0]=='s':
            x=np.indices((n,)*4)
            for a in range(4):
                for c in range(3): z[...,a,c]=np.cos(2*np.pi*x[(a+1+c)%4]/n+a+c)
        st=float(h(jnp.asarray(z))); best,zb=adam(h,jnp.asarray(z),100,.03); g,u,W2=G(full(zb)); top=float(T.norms(ql(L.plaq(W2))).max())
        print('   ',name,': smallest (saved)/(sum u_p s_p): start %.4f'%(-st),'after ascent %.4f (proof: 0.076)'%(-best),' largest square of W prime %.6f (<=0.00070)'%top,flush=True)
