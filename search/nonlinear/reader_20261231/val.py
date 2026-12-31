"""validation of my chart and the density terms at the new constants (T48 background, |z| = 1/480).  Side 6, floating point."""
import sys; sys.path.insert(0,'/home/claude/readers31/B/work/own')
import const as K
from th2 import *
from est import Jm,ap
name=sys.argv[1]; inv,R,ci,cc=SETS[name]; L=Lat(6); O=Ops(L); f=np.load('bg_%d_random.npz'%inv); Ch=Chart(L,O,f['U'],f['C']); rng=np.random.default_rng(9); TU=L.T(Ch.U)
rows=np.nonzero(np.abs(L.off).sum(1))[0]; pos=-np.ones(L.V,int); inb=np.zeros(L.V,int)
for b in range(L.nc): r=rows[L.block[rows]==b]; pos[r]=np.arange(80)
xs=np.arange(L.E)//4; ys=np.stack(L.f,1).reshape(-1); il=np.nonzero(L.internal)[0]
def logJ(z):
    Ch.at(z); a=Ch.a; W=np.asarray(O.up(Ch.U,Ch.ja)); t=np.linalg.norm(a.reshape(-1,3),axis=1); link=2*np.log(np.sinc(t/np.pi)).sum()
    face=-sum(np.linalg.slogdet(Ch.A[3*i:3*i+3,3*i:3*i+3])[1] for i in range(4*L.nc)); r=np.linalg.norm(np.asarray(O.V(jnp.array(W))),axis=-1); mean=3*np.log(r).sum()
    Ji=np.linalg.inv(Jm(a)); Wi=np.swapaxes(Rm(W).reshape(-1,3,3),1,2); TJ=TU@Ji; TJW=TJ@Wi; block=0; M=np.zeros((L.nc,240,240))
    for l in il:
        x,y,b=xs[l],ys[l],L.block[xs[l]]; ends=[(pos[x],-1.,-TJW[l]),(pos[y],1.,TJ[l])]
        for p,sg,_ in ends:
            if p<0: continue
            for q,_,m in ends:
                if q>=0: M[b,3*p:3*p+3,3*q:3*q+3]+=sg*m
    block=np.linalg.slogdet(M)[1].sum(); return np.array([block,face,link,mean]),r.min()
z=Ch.P(rng.normal(size=O.n)); z*=R/norms(L,z).max(); w=Ch.P(rng.normal(size=O.n)); w/=np.linalg.norm(w)
F=lambda z:float(O.S(Ch.U,jnp.array(Ch.lift(z)[0]))); h=.2; Ch.at(z); q=w@Ch.H(w); fd=(F(z+h*w)-2*F(z)+F(z-h*w))/h**2; fd2=(F(z+2*h*w)-2*F(z)+F(z-2*h*w))/(4*h*h); print(name,'D2F: formula %.10f, second difference (extrapolated) %.10f'%(q,(4*fd-fd2)/3),flush=True)
faces=np.zeros(12*L.nc); faces[3]=1; dirs={'random':w,'one crossing link':None,'one link next to a centre':None,'gradient of a face average':Ch.J0.T@faces}
e=np.zeros(O.n); e[3*np.nonzero(~L.internal)[0][7]]=1; dirs['one crossing link']=e; e=np.zeros(O.n); c=L.centres[0]; e[4*3*c]=1; dirs['one link next to a centre']=e
for k,v in dirs.items():
    v=Ch.P(v); v=v/np.linalg.norm(v); h=.02/norms(L,v).max(); p,_=logJ(z+h*v); o,r=logJ(z); m,_=logJ(z-h*v); d=(p-2*o+m)/h**2
    print('  D2 log J, %-28s blocks %+.4f faces %+.4f links %+.4f means %+.4f   sum %+.4f   (bound 270; |V| >= %.6f)'%((k,)+tuple(d)+(d.sum(),r)),flush=True)
