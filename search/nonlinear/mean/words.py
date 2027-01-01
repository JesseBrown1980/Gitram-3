# sums over the paths of one face, by link class (exploration)
import itertools, math
from itertools import permutations, product
E={}
def words():
    for z in product((-1,0,1),repeat=4):
        o=list(permutations([a for a in range(4) if z[a]]))
        for l in o:
            for r in o:
                x=(0,0,0,0); w=[]
                for a,s in [(a,z[a]) for a in l]+[(0,1)]*3+[(a,-z[a]) for a in reversed(r)]:
                    y=tuple(x[j]+s*(j==a) for j in range(4)); e=(min(x,y),a)
                    if w and w[-1]==(e,-s): w.pop()
                    else: w.append((e,s))
                    x=y
                yield 1/(81*len(o)**2),w
cr3=lambda v:((v+1)%3)-1
def lc(e): x,a=e; return (4 if cr3(x[a])==1 else 0)+sum(cr3(x[j])!=0 for j in range(4) if j!=a)
P2=[[0.0]*8 for _ in range(8)]; M8=[0.0]*8; ks={}; row={}; tr={}
for w,p in words():
    n=len(p); cn=[0]*8
    for e,_ in p: cn[lc(e)]+=1
    for i,(e,s) in enumerate(p):
        M8[lc(e)]+=w; rr=row.setdefault(e,[0.0]*8); tr[e]=tr.get(e,0)+w*n*n
        for j,(f,t) in enumerate(p):
            P2[lc(e)][lc(f)]+=w; rr[lc(f)]+=w
            if i!=j: ks[e,f]=ks.get((e,f),0)+w*s*t*(1 if j<i else -1)
KS=[[0.0]*8 for _ in range(8)]
for (e,f),v in ks.items(): KS[lc(e)][lc(f)]+=abs(v)
# a unit on one link: sum over its faces of the rows
def views(x,b):
    """an internal link (block centre 0) seen in the windows of its eight faces"""
    for a in range(4):
        for side in (0,1):
            sw=lambda k:a if k==0 else (0 if k==a else k); y=[x[sw(k)] for k in range(4)]; y[0]+=3*side; yield (tuple(y),sw(b))
ROW=[[0.0]*8 for _ in range(8)]; TRmax=[0.0]*8
for x in product((-1,0,1),repeat=4):
    for b in range(4):
        if x[b]<1: vs=list(views(x,b))
        else: vs=[((1,)+tuple(x[j] for j in range(4) if j!=b),0)]
        c=lc((x,b)); s=[sum(row.get(e,[0.0]*8)[k] for e in vs) for k in range(8)]; ROW[c]=[max(p,q) for p,q in zip(ROW[c],s)]; TRmax[c]=max(TRmax[c],sum(tr.get(e,0) for e in vs))
# the grounded block: largest column sums of deg * |K|
import numpy as np
S=[v for v in product((-1,0,1),repeat=4) if any(v)]; at={v:i for i,v in enumerate(S)}; Ls=[(v,a) for v in product((-1,0,1),repeat=4) for a in range(4) if v[a]<1]
Bm=np.zeros((216,80))
for l,(v,a) in enumerate(Ls):
    y=tuple(v[j]+(j==a) for j in range(4))
    if any(v): Bm[l,at[v]]=1
    if any(y): Bm[l,at[y]]=-1
Kk=abs(np.linalg.solve(Bm.T@Bm,Bm.T)); di=np.array([sum((v[a]<1)+(v[a]>-1) for a in range(4)) for v in S]); C1=(di@Kk).max(); C2=((8-di)@Kk).max()
if __name__=='__main__': print('C1',C1,'C2',C2,'M8',M8,'P2',sum(map(sum,P2)),'KS',sum(map(sum,KS)),'TRmax',TRmax,'ROW',[sum(r) for r in ROW])
