# sec. 7: smallest curvature of the free groups (b inside good blocks, x on faces between good blocks) when every square that no good block owns is bent by pi (sign -1), all others flat (sign +1). one component, float.
import numpy as np
from itertools import product
def run(good,freeze=True):
    good=set(good); bl=lambda s: tuple(t//3 for t in s)
    add=lambda s,m,k=1: tuple(s[j]+(k if j==m else 0) for j in range(4))
    sites=[tuple(3*b[i]+z[i] for i in range(4)) for b in good for z in product(range(3),repeat=4)]
    links=[(s,m) for s in sites for m in range(4) if bl(add(s,m)) in good]; ix={l:i for i,l in enumerate(links)}
    rows=[];sign=[]
    seen=set()
    for (s,m) in links:
        for k in range(4):
            if k==m: continue
            for c in (s,add(s,k,-1)):
                a,b=min(m,k),max(m,k)
                if (c,a,b) in seen: continue
                seen.add((c,a,b)); r={}
                for l,e in (((c,a),1),((add(c,a),b),1),((add(c,b),a),-1),((c,b),-1)):
                    if l in ix: r[ix[l]]=e
                rows.append(r); sign.append(1 if bl(c) in good else -1)
    n=len(links); A=np.zeros((n,n))
    for r,sg in zip(rows,sign):
        for i,e in r.items():
            for j,f in r.items(): A[i,j]+=sg*e*f
    C=[]
    for s in sites:
        r=np.zeros(n)
        for m in range(4):
            if (s,m) in ix and bl(add(s,m))==bl(s): r[ix[(s,m)]]+=1
            l=(add(s,m,-1),m)
            if l in ix and bl(l[0])==bl(s): r[ix[l]]-=1
        C.append(r)
    for b in good:
        for m in range(4):
            if add(b,m) in good:
                r=np.zeros(n)
                for (s,mm),i in ix.items():
                    if mm==m and bl(s)==b and bl(add(s,m))!=b: r[i]=1
                C.append(r)
    C=np.array(C); u,sv,vt=np.linalg.svd(C); N=vt[(sv>1e-9).sum():].T
    w=np.linalg.eigvalsh(N.T@A@N); return w[0],(w<-1e-9).sum(),len(w),sign.count(-1)
print("one good block:",run([(0,0,0,0)]))
print("two good blocks:",run([(0,0,0,0),(1,0,0,0)]))
print("row of three:",run([(0,0,0,0),(1,0,0,0),(2,0,0,0)]))
print("square of four:",run([(0,0,0,0),(1,0,0,0),(0,1,0,0),(1,1,0,0)]))
