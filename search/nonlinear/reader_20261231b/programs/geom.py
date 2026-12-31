# own geometry: one block, one window; floats + Fractions. Written from own derivation (no code of the draft).
import itertools, numpy as np
from fractions import Fraction as Fr
from collections import defaultdict
AX=range(4)
def add(x,i,s=1):
    y=list(x); y[i]+=s; return tuple(y)
def shortest(u,v):
    """all shortest words from u to v as lists of (axis,sign)"""
    steps=[]
    for i in AX:
        d=v[i]-u[i]; steps+= [(i,1 if d>0 else -1)]*abs(d)
    return sorted(set(itertools.permutations(steps)))
def walk(x,steps):
    """links used: ((base),axis,orientation)"""
    out=[]
    for (i,s) in steps:
        if s>0: out.append((x,i,1)); x=add(x,i)
        else: x=add(x,i,-1); out.append((x,i,-1))
    return out,x
def reduce(w):
    st=[]
    for l in w:
        if st and st[-1][0]==l[0] and st[-1][1]==l[1] and st[-1][2]==-l[2]: st.pop()
        else: st.append(l)
    return st
def path_stats():
    """face from centre 0 to centre 3e0. returns occ[l]=E1[l in P], occn[l]=E|P|1[l in P], E|P|,E|P|^2"""
    occ=defaultdict(Fr); occn=defaultdict(Fr); E1=Fr(0);E2=Fr(0); words=defaultdict(Fr)
    c=(0,0,0,0); c2=(3,0,0,0)
    for v in itertools.product((-1,0,1),repeat=4):
        P1=shortest(c,v); v2=add(v,0,3); P2=shortest(v2,c2)
        for a in P1:
            for b in P2:
                w,_=walk(c,list(a)+[(0,1)]*3+list(b))
                words[tuple(reduce(w))]+=Fr(1,81*len(P1)*len(P2))
    for w,p in words.items():
        n=len(w); E1+=p*n; E2+=p*n*n
        ls=[l[:2] for l in w]; assert len(set(ls))==n
        for l in ls: occ[l]+=p; occn[l]+=p*n
    return dict(occ),dict(occn),E1,E2,len(words),max(map(len,words)),dict(words)
if __name__=="__main__":
    occ,occn,E1,E2,n,m,_=path_stats()
    print(E1,E2,n,m)
