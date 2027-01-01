import numpy as np
from itertools import product
from math import *
# small tori: kinds, 864, sums over blocks and faces, weight ratios
r=1/35
def tor(LB,Y):
    g=np.indices((LB,)*4); d=np.full((LB,)*4,999)
    for y in Y: d=np.minimum(d,sum(np.minimum((g[i]-y[i])%LB,(y[i]-g[i])%LB) for i in range(4)))
    return d
c=lambda k: 1/tanh(k*r/2)
rng=np.random.default_rng(0)
for LB in (3,4,5,8):
    for m in (1,2,5):
        Y=[tuple(rng.integers(0,LB,4)) for _ in range(m)]; Y=list(set(Y)); d=tor(LB,Y)
        J=-408*np.log(1-np.exp(-r*d[d>0])).sum()
        for a in range(4):
            e=np.minimum(d,np.roll(d,-1,axis=a)); J+=-78*np.log(1-np.exp(-r*e[e>0])).sum()
        print('torus',LB,'|Y|',len(Y),'log Jacobian/|Y| %.3e <= 1.805e10'%(J/len(Y)),'sum u/|Y| %.1f <= 2.41e7'%(np.exp(-r*d).sum()/len(Y)))
# infinite lattice by direct count with cut-off (own count): blocks at distance m in Z^4 and faces by smaller distance
M=6000; one=np.array([1.]+[2.]*M); 
def conv(a,b): return np.convolve(a,b)[:M+1]
from scipy.signal import fftconvolve
def conv(a,b): return fftconvolve(a,b)[:M+1]
two=conv(one,one); three=conv(two,one); four=conv(two,two); edge=4*conv(np.full(M+1,2.),three); m=np.arange(M+1)
lg=-np.log(-np.expm1(-r*m[1:])); print('direct count: blocks at distance 1,2',four[1:3].round(3),'faces',edge[:2].round(3),'Jacobian %.5e'%(408*(four[1:]*lg).sum()+78*(edge[1:]*lg).sum()),'(1.805e10); sum u_B %.5e'%(four*np.exp(-r*m)).sum())
# weights: largest ratio (weight of a cost)/(weight of a square used to bound it)
LB=5; worst=[0,0]
from su2 import Lat
L=Lat(LB); n=L.n
for Y in ([(0,0,0,0)],[(0,0,0,0),(1,1,0,0)],[(0,0,0,0),(2,1,1,3)]):
    d=tor(LB,Y).reshape(-1); T=L.T.reshape(-1,4); dp=d[T]; lo,hi=dp.min(1),dp.max(1); cost=np.where(lo>0,np.exp(-r*(lo+hi)/2),1.)
    # squares used: inside squares of the outer blocks of T(p), between squares of pairs of outer blocks of T(p): smallest weight is e^{-r max}
    use=np.exp(-r*hi); q=cost/use; worst=[max(worst[0],q[lo>0].max()),max(worst[1],q[lo==0].max())]
print('weight ratio: good squares %.5f = e^(%.3f r); squares touching Y %.5f = e^(%.3f r)'%(worst[0],log(worst[0])/r,worst[1],log(worst[1])/r))
k=L.kind.reshape(-1); print('kinds per block',[int((k==t).sum()/LB**4) for t in (1,2,4)],'squares touching block 0:',int((L.T.reshape(-1,4)==0).any(1).sum()))
L3=Lat(3); print('3 blocks per direction: kinds',[int((L3.kind==t).sum()/81) for t in (1,2,4)],'touching',int((L3.T.reshape(-1,4)==0).any(1).sum()))
# constant of (2) at face squares against 0.55 r^2
print('3/2 rho_f^2 = %.4e, 0.55 r^2 = %.4e; 3/2 rho_c^2 = %.4e'%(1.5*(exp(r/2)-1)**2,.55*r*r,1.5*(exp(r)-1)**2))
