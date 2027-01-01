# all shortest-connector paths of one face (axis 0), block centred at 0 and 3e0; my own enumeration
import itertools, numpy as np, json
from collections import defaultdict
from fractions import Fraction
def conn(z):
    steps=[]
    for j in range(4):
        if z[j]: steps+= [(j,z[j])]*abs(z[j])
    return sorted(set(itertools.permutations(steps)))
def links_from(x,steps):
    x=list(x);out=[]
    for j,s in steps:
        if s>0: out.append((tuple(x),j,+1)); x[j]+=1
        else: x[j]-=1; out.append((tuple(x),j,-1))
    return out,tuple(x)
def reduce(w):
    st=[]
    for l in w:
        if st and st[-1][0]==l[0] and st[-1][1]==l[1] and st[-1][2]==-l[2]: st.pop()
        else: st.append(l)
    return st
P=[]
for z in itertools.product((-1,0,1),repeat=4):
    c=conn(z)
    for p in c:
        for q in c:
            a,x=links_from((0,0,0,0),p); b,y=links_from(x,[(0,1)]*3)
            d,e=links_from((3,0,0,0),q)
            assert e==y
            w=a+b+[(l,j,-s) for (l,j,s) in reversed(d)]
            P.append((reduce(w),1.0/(81*len(c)**2)))
def off(v): return (v+1)%3-1
def kind(l,j):
    n=sum(1 for i in range(4) if i!=j and off(l[i])!=0); return n+(4 if off(l[j])==1 else 0)
if __name__=="__main__":
    print(len(P),sum(p[1] for p in P), sum(len(w)*p for w,p in P)*81, sum(len(w)**2*p for w,p in P)*81, max(len(w) for w,p in P))
    # first-order mean is gradient on internal links? check: kind-resolved
    # K_P as counts by kind; q[l][k]=E[1_{l in P} n_k(P)]
    q=defaultdict(lambda:np.zeros(8)); m=defaultdict(float); g=defaultdict(float)
    Epair=np.zeros((8,8)); cnts=defaultdict(float)
    for w,p in P:
        n=np.zeros(8)
        for l,j,s in w: n[kind(l,j)]+=1
        cnts[tuple(n.astype(int))]+=p
        for l,j,s in w: q[(l,j)]+=p*n; m[(l,j)]+=p; g[(l,j)]+=p*s
    # sum over the 8 faces of an internal link: orbit sum. use block-0 symmetric images
    def images(l,j):
        # faces +a, -a for a=0..3 of the block containing l (internal link l,j in block 0)
        tot=np.zeros(8); mm=0
        for a in range(4):
            # permute axis a to 0
            perm=list(range(4)); perm[0],perm[a]=perm[a],perm[0]
            l2=[l[perm[i]] for i in range(4)]; j2=perm.index(j)
            # face +: block 0 is source
            k=(tuple(l2),j2)
            if k in q: tot=tot+q[k]; mm+=m[k]
            # face -: block is target; shift by +3e0
            l3=list(l2); l3[0]+=3; k=(tuple(l3),j2)
            if k in q: tot=tot+q[k]; mm+=m[k]
        return tot,mm
    Q=np.zeros((8,8)); Mm=np.zeros(8)
    for l in itertools.product((-1,0,1),repeat=4):
        for j in range(4):
            if l[j]<1:
                t,mm=images(l,j); k=kind(l,j); Q[k]=np.maximum(Q[k],t); Mm[k]=max(Mm[k],mm)
    for t in itertools.product((-1,0,1),repeat=3):
        k=((1,)+t,0); kk=kind(*k); Q[kk]=np.maximum(Q[kk],q[k]); Mm[kk]=max(Mm[kk],m[k])
    np.set_printoptions(precision=4,suppress=True,linewidth=150)
    print(Q); print("load",Mm)
    json.dump({"Q":Q.tolist(),"M":Mm.tolist(),"c":[[list(map(int,k)),v] for k,v in cnts.items()]},open("paths.json","w"))
