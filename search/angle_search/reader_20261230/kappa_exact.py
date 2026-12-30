# My own check of the inputs of the return constant, with exact rationals (fractions). No code shared with the repo.
from fractions import Fraction as Fr
from itertools import product, permutations
from math import comb
# 1. ground eigenvalue bracket by shells and the ratio 9.28
def shells(lam):
    f=[Fr(0),Fr(1)]
    for j in (1,2,3):
        f.append(((8-j-lam)*f[j]-j*f[j-1])/(2*(4-j)))
    res=(4-lam)*f[4]-4*f[3]
    return f,res
lo,hi=Fr(8521,10**5),Fr(8522,10**5)
print("residual signs", float(shells(lo)[1]), float(shells(hi)[1]))
n=[comb(4,j)*2**j for j in range(5)]
def ratio(lam):
    f,_=shells(lam)
    return sum(n[j]*j*j*(j-1)*(f[j-1]+f[j])**2 for j in range(1,5))/8/sum(n[j]*f[j]**2 for j in range(1,5)), f
for l in (lo,hi):
    r,f=ratio(l); print("ratio",float(r),"shells",[float(x) for x in f])
# interval: f_j are monotone (decreasing) in lam? take worst corners
fl,fh=shells(lo)[0],shells(hi)[0]
mx=[max(a,b) for a,b in zip(fl,fh)]; mn=[min(a,b) for a,b in zip(fl,fh)]
R=sum(n[j]*j*j*(j-1)*(mx[j-1]+mx[j])**2 for j in range(1,5))/8/sum(n[j]*mn[j]**2 for j in range(1,5))
print("interval ratio upper",float(R), R<Fr(928,100))
print("sqrt(9.28)/0.996 <3.06:", Fr(928,100)<(Fr(306,100)*Fr(249,250))**2, (9.28**.5)/.996, "with exact ratio", float(R)**.5/.996)
# note f as function of lam inside bracket: derivative sign via polynomials -> monotone checked by sampling
import random
for _ in range(200):
    l=lo+(hi-lo)*Fr(random.randrange(10**6),10**6); f=shells(l)[0]
    assert all(mn[j]<=f[j]<=mx[j] for j in range(5))
# 2. block mean length
def inv(p): return sum(1 for i in range(len(p)) for j in range(i+1,len(p)) if p[i]>p[j])
for j in range(2,5):
    ps=list(permutations(range(j))); print("mean sq inversions",j, Fr(sum(inv(p)**2 for p in ps),len(ps)))
print("|M|^2 at 1/30 >=", float(1-Fr(67,12)/900), "need", float(Fr(249,250)**2), 1-Fr(67,12)/900>Fr(249,250)**2)
# 3. J norm
v=[0,1,9,24,32]
for j in range(1,5):
    s=j*Fr((j-1)**2,4)*(v[j]+v[j-1])+(2*(4-j)*Fr(j*j,4)*(v[j]+v[j+1]) if j<4 else 0)
    print("shell",j,"J*J v",float(s),"<=",15.75*v[j], s<=Fr(63,4)*v[j])
print("sqrt(63/4)/r0<=4", Fr(63,4)<=(4*Fr(249,250))**2)
# 4. projection
d=Fr(1,30); c=1-(3*d/(2*Fr(249,250)))**2/2
print("projection", float(lo*c*c), lo*c*c>=Fr(849,10**4))
# 5. final condition
def cond(k,p,u,eps=Fr(306,100),P=Fr(849,10**4),E=4):
    R=1/(2*k); a=(1/p-1)*eps**2
    L=1-p-P+(a-E*E)*u; C=P-a*u-p*R*R
    return L,C,L*C-E*E*R*R*u
for U in (0,Fr(1,1296),Fr(1,1600),Fr(1,900),Fr(1,1156)):
    for k,p in ((Fr(97,100),Fr(16,100)),(Fr(113,100),Fr(23,100)),(Fr(89,100),Fr(13,100))):
        print(float(U),float(k),[float(x) for x in cond(k,p,Fr(U))])
# best p for given kappa (continuous), smallest kappa allowed at 1/36, with 3.06 and with sharper input
import numpy as np
def best(delta,eps,P,E=4.):
    lo,hi=0.5,2.
    for _ in range(60):
        k=(lo+hi)/2; ok=False
        for p in np.linspace(.01,.6,2000):
            R=1/(2*k); a=(1/p-1)*eps**2; u=delta**2
            L=1-p-P+(a-E*E)*u; C=P-a*u-p*R*R
            if L>0 and C>0 and L*C>E*E*R*R*u and R>eps*delta: ok=True;break
        if ok: hi=k
        else: lo=k
    return hi
print("smallest kappa at 1/36 by this method",best(1/36,3.06,.0849),"at 1/34",best(1/34,3.06,.0849),"at 1/30",best(1/30,3.06,.0849),"at 0",best(1e-9,3.06,.0849))
# largest epsilon constant tolerated at kappa=.97
for eps in (3.06,3.065,3.07,3.071,3.072,3.075,3.08):
    ok=any(all(x>0 for x in cond(.97,p,1/1296,eps,.0849)) for p in np.linspace(.1,.25,3001)); print("eps",eps,ok)
