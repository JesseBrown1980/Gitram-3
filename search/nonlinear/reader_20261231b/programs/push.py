# points of Omega pushed towards the worst case; single estimates and the final constants of the theorem (floating point)
import sys, time, math
from num import *
from const import main as cmain
kind=sys.argv[1]; T0=time.time()
f=Field(kind); L=f.L;O=f.O;Ch=f.Ch;n=O.n; rng=np.random.default_rng(11)
o,V=cmain(Xinv=1/(X0*(1+1e-6)),kfile='/home/claude/readers31/D/gr3/search/nonlinear/set/kappa_s72_600_300.txt')
MW,DMU,GI,GC=o['muW'],o['dmu'],o['gamma_int'],o['gamma_cr']
gi_shell=V['gi']; Lk=V['L']; il={l:i for i,l in enumerate(Lk)}
def say(*a): print(*a,'  [%.0f s]'%(time.time()-T0),flush=True)
up=lambda a: qm(Ch.U,qexp(a.reshape(L.V,4,3)))
def corners(W):
    q=jnp.stack([W[:,L.pa],W[L.f1,L.pb],qc(W[L.f2,L.pa]),qc(W[:,L.pb])]); r=lambda k:jnp.roll(q,-k,0); return qm(qm(q,r(1)),qm(r(2),r(3)))   # 4,V,6,4
U4=np.asarray(corners(Ch.U))
def stats(z,name):
    Ch.at(z); W=np.asarray(O.up(Ch.U,Ch.ja)); W4=np.asarray(corners(jnp.array(W))); ang=L.angles(W); th=[ang[f.ncross==k].max() for k in (0,2,4)]
    d=np.linalg.norm(W4[...,1:]-U4[...,1:],axis=-1).max(0); dd=[d[f.ncross==k].max() for k in (0,2,4)]
    mu=np.linalg.norm(Ch.mu.reshape(-1,3),axis=1).max(); dm=np.linalg.norm((Ch.mu-f.mu0).reshape(-1,3),axis=1).max(); g=np.linalg.norm(Ch.r.reshape(-1,3),axis=1)
    v=f.viol(z); y=np.linalg.norm(Ch.y.reshape(-1,3),axis=1).max()
    cr=~L.internal
    # gradient on internal links by its own bound (shell)
    q=0
    shf=np.zeros(L.E)
    for x in range(L.V):
        for a in range(4):
            if L.off[x][a]<1: shf[4*x+a]=gi_shell[il[(tuple(int(t) for t in L.off[x]),a)]]
    q=(g[~cr]/shf[~cr]).max()
    say('%-34s |z|/R %.3f |Phi|/r %.3f |y|/Y %.3f | angle/bound in %.3f face %.3f corner %.3f | change/bound %.3f %.3f %.3f | mu %.3f dmu %.3f | grad int %.3f cross %.3f'%(name,v[0],v[1],y/Y0,th[0]/BND['theta_f'],th[1]/BND['theta_f'],th[2]/BND['theta_c'],dd[0]/BND['Df'],dd[1]/BND['Df'],dd[2]/BND['Dc'],mu/MW,dm/DMU,q,g[cr].max()/GC))
stats(np.zeros(n),'z=0')
def climb(gfun,z,name,it=3,its=120):
    for k in range(it): z=f.lp(gfun(z),its)
    stats(z,name); return z
def quant(fun):
    """gradient in z of fun(a)"""
    gr=jax.jit(jax.grad(fun))
    def g(z): Ch.at(z); return Ch.dwT(np.asarray(gr(Ch.ja)))
    return g
Zs={}
start=f.lp(rng.normal(size=n),80); stats(start,'random')
sq={k:np.argwhere(f.ncross==k) for k in (0,2,4)}
for k,nm in ((4,'corner'),(2,'face'),(0,'inside')):
    p,q=sq[k][rng.integers(len(sq[k]))]; Zs[nm]=climb(quant(lambda a,p=p,q=q:jnp.linalg.norm(L.plaq(up(a))[p,q,1:])),start,'push angle '+nm)
# lift
def gy(z,e=3*5+1):
    Ch.at(z); u=np.zeros(192); yf=Ch.y.reshape(-1,3); i=np.argmax(np.linalg.norm(yf,axis=1)); u[3*i:3*i+3]=yf[i]/np.linalg.norm(yf[i]); return -Ch.J.T@(Ch.Ai.T@u)
Zs['lift']=climb(gy,start,'push the lift |y|',6)
def gmu(z):
    Ch.at(z); d=(Ch.mu-f.mu0).reshape(-1,3); i=np.argmax(np.linalg.norm(d,axis=1)); u=np.zeros(192); u[3*i:3*i+3]=d[i]/np.linalg.norm(d[i]); return Ch.dwT(np.asarray(O.hvp(Ch.U,Ch.C,Ch.ja,Ch.jmu,jnp.array(Ch.tau@(Ch.Ai@u)))))
Zs['mu']=climb(gmu,start,'push the multiplier',4)
def ggr(cross):
    def g(z):
        Ch.at(z); r_=Ch.r.reshape(-1,3)*((~L.internal if cross else L.internal)[:,None]); i=np.argmax(np.linalg.norm(r_,axis=1)); e=np.zeros(n); e[3*i:3*i+3]=r_[i]/np.linalg.norm(r_[i]); return Ch.H(e) if False else Ch.dwT(np.asarray(O.hvp(Ch.U,Ch.C,Ch.ja,Ch.jmu,jnp.array(Ch.dw(e)))))
    return g
Zs['grad_int']=climb(ggr(False),start,'push the gradient, internal',4); Zs['grad_cr']=climb(ggr(True),start,'push the gradient, crossing',4)
np.savez('push_%s.npz'%kind,**Zs)
