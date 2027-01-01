# exploration: true decay of the covariance at the flat field, by coarse momentum
import numpy as np, math
from itertools import product
exec(open('rate2.py').read().split("al0,al,X,th")[0])
Lk=list(L); S=[x for x in product((-1,0,1),repeat=4)]; SI={x:i for i,x in enumerate(S)}
def phase(x,k): # coarse translation of a site/link base x outside the block
    m=mod(x); t=[(x[j]-m[j])//3 for j in AX]; return m,np.exp(1j*sum(k[j]*t[j] for j in AX))
def prop(k):
    H=np.zeros((324,324),complex)
    for x in S:
        for a in AX:
            for b in range(a+1,4):
                v=np.zeros(324,complex)
                for (y,d,s) in ((x,a,1),(sh(x,a),b,1),(sh(x,b),a,-1),(x,b,-1)):
                    m,p=phase(y,k); v[L[m,d]]+=s*p
                H+=np.outer(v.conj(),v)
    C=[]
    for x in S:
        if x==(0,0,0,0): continue
        v=np.zeros(324,complex)
        for a in AX:
            if x[a]<1: v[L[x,a]]+=1
            if x[a]>-1: v[L[sh(x,a,-1),a]]-=1
        C.append(v)
    for a in AX:
        v=np.zeros(324,complex)
        for (x,b),m in M.items():
            y,bb=swap(x,a),sw(b,a); q,p=phase(y,k); v[L[q,bb]]+=p*Msg[x,b]
        C.append(v)
    C=np.array(C); u,s,vh=np.linalg.svd(C); Nn=vh[np.sum(s>1e-9):].conj().T
    h=Nn.conj().T@H@Nn
    return Nn@np.linalg.solve(h,Nn.conj().T), np.linalg.eigvalsh(h)[0]
# signed means
Msg={}
for z in product((-1,0,1),repeat=4):
    from itertools import permutations
    od=list(permutations([a for a in AX if z[a]]))
    for l in od:
        for r in od:
            x=(0,0,0,0);p=[]
            for a,s in [(a,z[a]) for a in l]+[(0,1)]*3+[(a,-z[a]) for a in reversed(r)]:
                y=sh(x,a,s);e=(min(x,y),a)
                if p and p[-1]==(e,-s): p.pop()
                else: p.append((e,s))
                x=y
            for e,s in p: Msg[e]=Msg.get(e,0)+s/81/len(od)**2
n1=12
G0={}
lo=9
# covariance along one coarse axis: integrate k2..k4 on a coarse grid of 4, k1 on n1
acc=np.zeros((n1,324,324),complex)
g=4
import itertools
for i in range(n1):
    for kk in product(range(g),repeat=3):
        if tuple(kk)!=tuple(sorted(kk)): continue
        mult=len(set(itertools.permutations(kk)))
        # use symmetry only for eigen floor; do the full sum for three permutations
        for q in set(itertools.permutations(kk)):
            P,e=prop([2*np.pi*i/n1]+[2*np.pi*t/g for t in q]); lo=min(lo,e); acc[i]+=P/g**3/n1
for d in range(n1//2+1):
    D=sum(acc[i]*np.exp(-2j*np.pi*i*d/n1) for i in range(n1)); print(d, 'largest covariance', np.abs(D).max())
print('lowest eigenvalue', lo)
