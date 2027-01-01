# own geometry of one block / of the window of two neighbouring blocks (second reader)
import itertools, math
from fractions import Fraction as Fr
from collections import defaultdict
import numpy as np
def add(x,a,s=1): y=list(x); y[a]+=s; return tuple(y)
class Region:
    def __init__(s, nb):            # nb=1 block {-1,0,1}^4 ; nb=2 window x0 in -1..4
        s.nb=nb
        s.sites=[x for x in itertools.product(range(-1,2+3*(nb-1)),*[range(-1,2)]*3)]
        S=set(s.sites); s.si={x:i for i,x in enumerate(s.sites)}
        s.links=[(x,a) for x in s.sites for a in range(4) if add(x,a) in S]
        s.li={l:i for i,l in enumerate(s.links)}
        s.sq=[(x,a,b) for x in s.sites for a in range(4) for b in range(a+1,4) if add(add(x,a),b) in S and add(x,a) in S and add(x,b) in S]
        s.cross=[i for i,(x,a) in enumerate(s.links) if nb==2 and a==0 and x[0]==1]
        s.cset=set(s.cross)
        s.int=[i for i in range(len(s.links)) if i not in s.cset]
        s.centres=[(0,0,0,0),(3,0,0,0)][:nb]
        n=len(s.links)
        # curl: (x,a)+(x+a,b)-(x+b,a)-(x,b)
        s.sqw=[[(s.li[(x,a)],1),(s.li[(add(x,a),b)],1),(s.li[(add(x,b),a)],-1),(s.li[(x,b)],-1)] for x,a,b in s.sq]
        C=np.zeros((len(s.sq),n))
        for p,w in enumerate(s.sqw):
            for l,e in w: C[p,l]+=e
        s.C=C
        # internal gradient (B eta)_l = eta_x-eta_y on internal links only
        D=np.zeros((n,len(s.sites)))
        for i in s.int:
            x,a=s.links[i]; D[i,s.si[x]]+=1; D[i,s.si[add(x,a)]]-=1
        s.D=D
    def centre(s,x): return s.centres[0] if x[0]<=1 else s.centres[1]
    def rel(s,x): c=s.centre(x); return tuple(x[i]-c[i] for i in range(4))
    def j(s,l):  # nonzero transverse coordinates
        x,a=s.links[l]; r=s.rel(x); return sum(1 for i in range(4) if i!=a and r[i])
def words(z):   # all shortest words from 0 to z (coordinates in -1,0,1), uniform
    st=[(a,z[a]) for a in range(4) if z[a]]
    return list(itertools.permutations(st))
def face_paths(R):
    """all paths of V_f : offset z uniform in 81, independent connectors. returns dict word->weight, word=tuple of steps"""
    P=defaultdict(Fr)
    for z in itertools.product((-1,0,1),repeat=4):
        W=words(z); w=Fr(1,81*len(W)**2)
        for A in W:
            for B in W:
                wd=list(A)+[(0,1)]*3+[(a,-s) for a,s in reversed(B)]
                P[tuple(wd)]+=w
    return P
def reduce_word(w):
    o=[]
    for st in w:
        if o and o[-1][0]==st[0] and o[-1][1]==-st[1]: o.pop()
        else: o.append(st)
    return tuple(o)
def to_links(R,w,start=(0,0,0,0)):
    x=start; out=[]
    for a,s in w:
        if s==1: out.append((R.li[(x,a)],1)); x=add(x,a)
        else: x=add(x,a,-1); out.append((R.li[(x,a)],-1))
    return out,x
def mean_row(R,P=None):
    P=P or face_paths(R); m=np.zeros(len(R.links)); pos=defaultdict(Fr)
    for w,c in P.items():
        L,e=to_links(R,w); assert e==(3,0,0,0)
        for l,s in L: pos[l]+=c*s
    for l,c in pos.items(): m[l]=float(c)
    return m,pos
