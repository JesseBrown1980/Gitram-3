# Own geometry, whole numbers only. Torus with 3 blocks per direction (9^4 sites). No code of the draft was read.
from fractions import Fraction as F
from itertools import product, permutations
from collections import Counter, defaultdict
import math
L=9
def blk(s): return tuple(c//3 for c in s)
def loc(s): return tuple(c%3-1 for c in s)
def add(s,m,k=1):
    t=list(s); t[m]=(t[m]+k)%L; return tuple(t)
E=[0,1,2,3]
sites=list(product(range(L),repeat=4))
# --- kinds of squares, every orientation, every position in one block
kinds=Counter(); face_of_int=Counter(); inside_of_int=Counter(); corner_of_cr=Counter(); face_of_cr=Counter()
def sq_links(s,m,n): return [(s,m),(add(s,m),n),(add(s,n),m),(s,n)]
def T(s,m,n): return {blk(s),blk(add(s,m)),blk(add(s,n)),blk(add(add(s,m),n))}
def crossing(l): s,m=l; return blk(s)!=blk(add(s,m))
for s in sites:
    for m in E:
        for n in range(m+1,4):
            t=len(T(s,m,n)); own=blk(s)==(1,1,1,1)
            if own: kinds[t]+=1
            for l in sq_links(s,m,n):
                if t==2 and not crossing(l): face_of_int[l]+=1
                if t==1: inside_of_int[l]+=1
                if t==4: corner_of_cr[l]+=1
                if t==2 and crossing(l): face_of_cr[l]+=1
print("squares per block by |T|:",dict(kinds))
bad=0
for s in sites:
    for m in E:
        z=loc(s); nn=sum(1 for i in E if i!=m and z[i]!=0)
        l=(s,m)
        if crossing(l):
            if (corner_of_cr[l],face_of_cr[l])!=(nn,6-nn): bad+=1
        else:
            if (face_of_int[l],inside_of_int[l])!=(nn,6-nn): bad+=1
print("links whose number of corner/face/inside squares is not (k,6-k) resp. (n,6-n):",bad, "of",len(sites)*4)
# --- paths of a face, for all four directions
def words(z):
    steps=[]
    for i,c in enumerate(z):
        steps+= [(i,1 if c>0 else -1)]*abs(c)
    return sorted(set(permutations(steps)))
def face_paths(mu):
    """list of (weight, reduced word as list of (link,sign)); start centre (4,4,4,4)"""
    out=[]
    c0=(4,4,4,4); c1=add(c0,mu,3)
    for z in product((-1,0,1),repeat=4):
        W=words(z); w=F(1,81*len(W)*len(W))
        for a in W:
            for b in W:
                steps=list(a)+[(mu,1)]*3+[(i,-e) for (i,e) in reversed(b)]
                # letters
                s=c0; lets=[]
                for (i,e) in steps:
                    if e==1: l=(s,i); s=add(s,i)
                    else: s=add(s,i,-1); l=(s,i)
                    if lets and lets[-1]==(l,-e): lets.pop()
                    else: lets.append((l,e))
                assert s==c1
                out.append((w,lets))
    return out
FP={mu:face_paths(mu) for mu in E}
for mu in E:
    P=FP[mu]
    print("direction",mu,"paths",len(P),"sum w",sum(w for w,_ in P),"E|P|",sum(w*len(p) for w,p in P),"E|P|^2",sum(w*len(p)**2 for w,p in P),
          "max",max(len(p) for _,p in P),"max internal",max(sum(1 for l,_ in p if not crossing(l)) for _,p in P),
          "crossings per path",set(sum(1 for l,_ in p if crossing(l)) for _,p in P),
          "repeated links",any(len(set(l for l,_ in p))<len(p) for _,p in P))
# --- mean over the paths = gradient inside one block; weight of crossing links
for mu in E:
    m=defaultdict(F)
    for w,p in FP[mu]:
        for l,e in p: m[l]+=w*e
    cr=[v for l,v in m.items() if crossing(l)]
    print("direction",mu,"crossing weights",set(cr),len(cr),end="; ")
    for b in {(1,1,1,1),blk(add((4,4,4,4),mu,3))}:
        # potential by integration from the centre and check on all links
        pot={}
        S=[s for s in sites if blk(s)==b]; c=tuple(3*x+1 for x in b)
        pot[c]=F(0); todo=[c]
        while todo:
            s=todo.pop()
            for i in E:
                for e in (1,-1):
                    t=add(s,i,e)
                    if blk(t)==b and t not in pot:
                        l=(s,i) if e==1 else (t,i)
                        pot[t]=pot[s]+e*m.get(l,F(0)); todo.append(t)
        ok=all(pot[add(s,i)]-pot[s]==m.get((s,i),F(0)) for s in S for i in E if blk(add(s,i))==b)
        print("gradient in block",b,ok,end="; ")
    print()
# --- loads: for a link, sum over ALL faces of  E_P[|P| 1(l in P)]  and E_P[1(l in P)]
load=defaultdict(F); visit=defaultdict(F)
for mu in E:
    for w,p in FP[mu]:
        n=len(p)
        for l,e in p:
            # shift by blocks so that the link lies in the block (1,1,1,1) (crossing links: start point there)
            s,i=l; s0=tuple(x%3+3 for x in s); k=(s0,i)
            load[k]+=w*n; visit[k]+=w
inn={l:v for l,v in load.items() if not crossing(l)}; cro={l:v for l,v in load.items() if crossing(l)}
print("links loaded: internal",len(inn),"crossing",len(cro))
print("largest load of an internal link over all eight faces",max(inn.values()),float(max(inn.values())),"smallest",float(min(inn.values())))
print("largest load of a crossing link",max(cro.values()),float(max(cro.values())), "smallest",float(min(cro.values())))
print("largest visits internal",float(max(visit[l] for l in inn)),"crossing",set(visit[l] for l in cro))
# per direction (is there a hidden choice of orientation?)
for i in E: print(" internal links of direction",i,"max load",float(max(v for l,v in inn.items() if l[1]==i)), " crossing", float(max(v for l,v in cro.items() if l[1]==i)))
# one-sided: only the four faces that start in the block
one=defaultdict(F)
for mu in E:
    for w,p in FP[mu]:
        for l,e in p:
            if blk(l[0])==(1,1,1,1) and not crossing(l): one[l]+=w*len(p)
print("load if only the four outgoing faces are counted:",float(max(one.values())))
import pickle; pickle.dump((dict(load),dict(visit)),open("load.pkl","wb"))
