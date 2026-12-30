"""step 2 of the sharper bound: the literal claim <y,A_f y> >= (1-Lam)|y|^2 against the proved one <Y,A_f kappa Y kappa^-1> >= 1-Lam; adversarial fields, angle 1/36"""
from adv import *
from own_num import Lam
import sys
L=Lat(4,2); rng=np.random.default_rng(int(sys.argv[1])); d=1/36; f0=(0,0); zero=jnp.zeros((L.ns,4,3)); c0=L.csites[0]
def kappa(W):
    M=L.blockmeans(W); Qx,Qy=L.frames(W); Qx=Qx[f0];Qy=Qy[f0]; u=W.reshape(-1,4)[L.cr[f0]]; hf=halfq(qm(qm(Qx,u),qc(Qy)))
    e0=np.array([1,0,0,0]); b1=L.idx(c0+e0); b2=L.idx(c0+2*e0); Qc=qm(W[b1,0],W[b2,0])
    tot=0
    for k,t in enumerate(L.t):
        for z0 in (-1,0,1):
            x=c0+np.array([2,*t]); p=jnp.array([1.,0,0,0])
            for s in range(1+z0): p=qm(p,W[L.idx(x),0]); x=x+e0
            tot=tot+qm(qm(qm(hf[k],Qy[k]),p),qm(qc(M[L.idx(x)]),qc(Qc)))/81
    return nz(tot),tot
def Qc_(W):
    e0=np.array([1,0,0,0]); return qm(W[L.idx(c0+e0),0],W[L.idx(c0+2*e0),0])
def Af(W,y):
    C=nz(L.V(W)); R=L.tau_rot(W); g=lambda b: qm(qc(C),L.V(qm(W,qe(b))))[...,1:]
    return jax.jvp(g,(zero,),(L.tau(R,jnp.zeros((L.nbk,4,3)).at[f0].set(y)),))[1][f0]
Y=jnp.array(rng.normal(size=3)); Y=Y/jnp.linalg.norm(Y)
Afw=lambda W,y: rot(Qc_(W),Af(W,y))      # value carried from the target centre to the window frame
Jlit=lambda W: 1-Y@Afw(W,Y)
def Jkap(W): k,_=kappa(W); return 1-Y@Afw(W,rot(k,Y))
Jk=lambda W: jnp.sum(kappa(W)[0][1:]**2)
for name,J in (('literal: 1-<y,Ay>',Jlit),('with kappa: 1-<Y,A Ad(k)Y>',Jkap),('|Im kappa|^2',Jk)):
    best=-1
    for st in range(2):
        b=rescale(L,jnp.array(rng.normal(size=(L.ns,4,3))*.01),d)
        v,b=ascend(L,J,b,d,150,.05); W=qe(rescale(L,b,d)); vals=[float(f(W)) for f in (Jlit,Jkap,Jk)]; best=max(best,vals[[Jlit,Jkap,Jk].index(J)])
        print(name,'values lit/kap/|Im k|^2',vals,'over Lambda %.4f %.4f'%(vals[0]/Lam,vals[1]/Lam),flush=True)
