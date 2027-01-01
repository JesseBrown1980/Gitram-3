# exploration (floating point): rate of decay from the folded majorant matrix
import numpy as np, itertools, math, sys
from itertools import product, permutations
AX=range(4); sh=lambda x,a,k=1: tuple(x[j]+(k if j==a else 0) for j in AX)
mod=lambda x: tuple((t+1)%3-1 for t in x)
L={}
for x in product((-1,0,1),repeat=4):
    for a in AX: L[x,a]=len(L)
n=len(L); cross=lambda x,a: x[a]==1
# path means of the face in direction 0 from centre 0 to 3e0
M,N={}, {}
for z in product((-1,0,1),repeat=4):
    od=list(permutations([a for a in AX if z[a]]))
    for l in od:
        for r in od:
            x=(0,0,0,0);p=[]
            for a,s in [(a,z[a]) for a in l]+[(0,1)]*3+[(a,-z[a]) for a in reversed(r)]:
                y=sh(x,a,s);e=(min(x,y),a)
                if p and p[-1]==(e,-s): p.pop()
                else: p.append((e,s))
                x=y
            w=1/81/len(od)**2
            for e,_ in p: M[e]=M.get(e,0)+w; N[e]=N.get(e,0)+w*len(p)
def swap(x,a): 
    t=list(x); t[0],t[a]=t[a],t[0]; return tuple(t)
sw=lambda b,a: a if b==0 else (0 if b==a else b)
al0,al,X,th=1.0003,0.98974,0.001269,0.0079
fi,fc=.38,.0229
I=np.eye(n)
Cf=np.zeros((4,n))   # c_f and lift, face in direction a (source block = this block), folded
for a in AX:
    for (x,b),m in M.items():
        y=swap(x,a); bb=sw(b,a); k=L[mod(y),bb]
        Cf[a,k]+= (0 if (b==0 and x[0]==1) else al0*m) + X/al*N[x,b]*(1 if not(b==0 and x[0]==1) else 1)
# crossing a-hat: z_cr <= |x|+C ; lift uses z_cr: small, add factor
Cf*=1+X/al*6
A=np.zeros((n,n))
for (x,a),k in L.items():
    A[k,k]=1
    if cross(x,a): A[k]+=Cf[a]
Gm=np.array([ (fc if cross(x,a) else fi)**-.5 for (x,a) in L])
QC=np.zeros((n,n)); QF=np.zeros((n,n)); lf=np.zeros(n)
for x in product((-1,0,1),repeat=4):
    for a in AX:
        for b in range(a+1,4):
            four=[L[x,a],L[mod(sh(x,a)),b],L[mod(sh(x,b)),a],L[x,b]]
            r=A[four].sum(0); k=(x[a]==1)+(x[b]==1)
            if k==2: QC+=np.outer(r,r)
            if k==1: QF+=np.outer(r,r)
def nrm(Q): 
    Q=Q*np.outer(Gm,Gm); return np.linalg.eigvalsh(Q)[-1]
print('corner',nrm(QC),'face',nrm(QF))
# second-order lift: theta * sum over crossing links of squares of |y''|, y''<= (1/al) E_P (sum a')^2 ; 6 squares per crossing link
print('sum m^2 face', sum(v*v for v in M.values()))
QL=np.zeros((n,n))
for a in AX:
    r=np.zeros(n)
    for (x,b),m in N.items(): 
        k=L[mod(swap(x,a)),sw(b,a)]; QL+=0
    # E(sum_P a')^2 <= sum n_l a_l^2
    for (x,b),m in N.items():
        k=L[mod(swap(x,a)),sw(b,a)]; QL+=m*np.outer(A[k],A[k])
print('lift',6*27*th/al*nrm(QL))
for mu in (1/40,1/50,1/60,1/64,1/80,1/100,1/128):
    e=2*math.sinh(mu)**2*(nrm(QC)+6*27*th/al*nrm(QL))+2*math.sinh(mu/2)**2*nrm(QF); print(mu**-1,e)
