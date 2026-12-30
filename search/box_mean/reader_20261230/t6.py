"""test 6: H, far4 from my own sums (floating point) against the numbers final.py uses; closed chains of label 2, 3 by direct integration"""
import sys; sys.path[:0]=['/home/claude/readers/r136/work/prog']
import numpy as np, means, final
from scipy.special import ive
from scipy.integrate import quad
from rat import Q
from mine import *
beta=.95; b=Q(950,1000); f=lambda x:x.hi/2**160
r=[ive(2*j+1,8*beta)/ive(1,8*beta) for j in range(8)]
# conditional mean of |chi_n(U1 U2)|^2 with both staples aligned, by direct Haar integration in the two class angles and the relative axis
def rhoang(t): return np.exp(8*beta*(np.cos(t)-1))*np.sin(t)**2
x,w=np.polynomial.legendre.leggauss(80); t=(x+1)*np.pi/2; w=w*np.pi/2; c,cw=np.polynomial.legendre.leggauss(60); cw=cw/2
p=w*rhoang(t); p/=p.sum()
T1,T2,C=np.meshgrid(t,t,c,indexing='ij'); W=p[:,None,None]*p[None,:,None]*cw[None,None,:]
h=np.cos(T1)*np.cos(T2)-np.sin(T1)*np.sin(T2)*C; h=np.clip(h,-1,1); th=np.arccos(h)
for n in (1,2,3):
    chi=np.sin((n+1)*th)/np.maximum(np.sin(th),1e-12)
    print('closed chain of two links, label',n,'direct',(W*chi**2).sum(),'formula',1+sum((2*j+1)*r[j]**2 for j in range(1,n+1)))
a=[ive(n+1,beta)/ive(1,beta) for n in range(8)]
for E,pw in ((6,2),(4,1)):
    s={}; ex={}
    for (n,k),(fl,lab,size,form) in zip(means.label_sets(E),means.sets(E)):
        v=means.value(form,[Q(1)]+[Q(int(x*2**52)+1,2**52) for x in r[1:7]]); K=np.prod([a[x] for x in lab])**pw
        g=tuple(sum(n[8*d+x] for x in range(8) if not x>>d&1)&1 for d in range(3)); assert sum(g)==fl
        s[fl]=s.get(fl,0)+size*K*v.n/v.d
        # every member of the orbit: flux sector by sector
        orb={tuple(n[m[i]] for i in range(24)) for m in perms()}; assert len(orb)==size==k
        for q in orb:
            g=tuple(sum(q[8*d+x] for x in range(8) if not x>>d&1)&1 for d in range(3)); ex[g]=ex.get(g,0)+K*v.n/v.d
    print('E',E,'one sector by listing',{g:round(x,12) for g,x in sorted(ex.items())})
    print('   program',[f(means.total(E,k,b,lambda m:final.at(b).a[m].power(pw))) for k in range(4)])
