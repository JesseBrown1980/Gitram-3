# Own geometry in whole numbers (fractions). Nothing of the draft's programs was read before this was written.
from fractions import Fraction as F
from itertools import product, permutations
from collections import defaultdict
def conn(z):
    st=[]
    for i,c in enumerate(z): st+=[(i,c)]*abs(c)
    return list(set(permutations(st)))
def face_paths(mu):
    """paths centre 0 -> centre 3e_mu. list of (weight, [(site,dir,sign)...]) reduced"""
    out=[]
    for z in product((-1,0,1),repeat=4):
        C=conn(z); w=F(1,81*len(C)**2)
        for a in C:
            for b in C:
                steps=[(i,s) for i,s in a]+[(mu,1)]*3+[(i,-s) for i,s in reversed(b)]
                x=[0]*4; L=[]
                for i,s in steps:
                    if s==1: l=(tuple(x),i); x[i]+=1
                    else: x[i]-=1; l=(tuple(x),i)
                    if L and L[-1]==(l,-s): L.pop()
                    else: L.append((l,s))
                assert x==[3 if i==mu else 0 for i in range(4)]
                out.append((w,L))
    return out
def kind(l,mu):
    (x,i)=l; y=list(x); y[i]+=1
    inB=lambda p:all(-1<=c<=1 for c in p)
    inB2=lambda p:all((-1<=c<=1) if j!=mu else (2<=c<=4) for j,c in enumerate(p))
    a=0 if inB(x) else 1 if inB2(x) else None; b=0 if inB(y) else 1 if inB2(y) else None
    assert a is not None and b is not None
    return 'x' if a!=b else ('A' if a==0 else 'B')
if __name__=="__main__":
    loadint=defaultdict(F); loadvis=defaultdict(F)
    for mu in range(4):
        P=face_paths(mu)
        assert sum(w for w,_ in P)==1
        EL=sum(w*len(L) for w,L in P); EL2=sum(w*len(L)**2 for w,L in P); mx=max(len(L) for _,L in P)
        mean=defaultdict(F); lc=defaultdict(F); ncr=set()
        for w,L in P:
            ncr.add(sum(kind(l,mu)=='x' for l,_ in L))
            for l,s in L:
                mean[l]+=w*s; k=kind(l,mu)
                if k=='x': lc[l]+=w*len(L)
                else:
                    (x,i)=l
                    if k=='B': x=tuple(c-3*(j==mu) for j,c in enumerate(x))
                    loadint[(x,i)]+=w*len(L); loadvis[(x,i)]+=w
        cr=[l for l in mean if kind(l,mu)=='x']
        assert len(cr)==27 and all(mean[l]==F(1,27) for l in cr) and ncr=={1}
        # identity: mean restricted to one block is a gradient <=> all curls zero
        bad=0
        for blk in 'AB':
            off=3 if blk=='B' else 0
            def m(x,i):
                x=tuple(c+off*(j==mu) for j,c in enumerate(x)); return mean.get((x,i),F(0))
            for x in product((-1,0,1),repeat=4):
                for i in range(4):
                    for j in range(i+1,4):
                        if x[i]<1 and x[j]<1:
                            xi=tuple(c+(k==i) for k,c in enumerate(x)); xj=tuple(c+(k==j) for k,c in enumerate(x))
                            if m(x,i)+m(xi,j)-m(xj,i)-m(x,j)!=0: bad+=1
        print("mu",mu,"paths",len(P),"E|P|",EL,"E|P|^2",EL2,"max",mx,"curls of mean !=0:",bad,"max crossing load E|P|1(l)",max(lc.values()),float(max(lc.values())), "sum",sum(lc.values()))
    print("links",len(loadint),"max load E|P|vis over faces (each block face counted from both sides)",max(loadint.values()),float(max(loadint.values())),"max visits",float(max(loadvis.values())))
    byn=defaultdict(F)
    for (x,i),v in loadint.items():
        n=sum(1 for j in range(4) if j!=i and x[j]); byn[n]=max(byn[n],v)
    print({n:float(v) for n,v in byn.items()})
