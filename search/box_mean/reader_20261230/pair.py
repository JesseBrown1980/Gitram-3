"""own version of the pairing expression, point by point: returns list of (coefficient, loops), a loop = list of (link, direction)"""
import itertools, math
from fractions import Fraction as Fr
from mine import *
CATA=lambda k: math.comb(2*k,k)//(k+1)
def dfac(k):
    r=1
    for i in range(1,2*k,2): r*=i
    return r
def match(v):
    if not v: yield []; return
    a=v[0]
    for i in range(1,len(v)):
        for r in match(v[1:i]+v[i+1:]): yield [(a,v[i])]+r
def terms(n):
    """NO reduction of chains: every site carries its pairings.  coefficient prod (n+1)/2^n prod C_k/(2k-1)!! , average over permutations"""
    use=[i for i in range(24) if n[i]]
    c=Fr(1)
    for i in use: c*=Fr(n[i]+1,2**n[i])*Fr(1,math.factorial(n[i]))
    sites=[]
    for x in range(8):
        e=[(i,s,k) for i in use for s in (0,1) if (A[i],B[i])[s]==x for k in range(n[i])]
        if e:
            c*=Fr(CATA(len(e)//2),dfac(len(e)//2))
            sites.append([p for p in match(e) if all(a[:2]!=b[:2] for a,b in p)])
    out=[]
    for turn in itertools.product(*[list(itertools.permutations(range(n[i]))) for i in use]):
        t=dict(zip(use,turn))
        for join in itertools.product(*sites):
            mate={}
            for p in join:
                for a,b in p: mate[a]=b; mate[b]=a
            seen=set(); loops=[]
            for s in mate:
                if s in seen: continue
                lp=[]; e=s
                while e not in seen:
                    i,sd,k=e
                    o=(i,1,t[i][k]) if sd==0 else (i,0,t[i].index(k))
                    seen.add(e); seen.add(o); lp.append((i,sd)); e=mate[o]
                loops.append(lp)
            out.append(loops)
    return c,out
def chi(U,lp):
    m=None
    for i,s in lp:
        q=conj(U[:,i]) if s else U[:,i]
        m=q if m is None else qmul(m,q)
    return 2*m[:,0]
def pointwise(n,U):
    c,ts=terms(n); r=0
    memo={}
    for loops in ts:
        v=1
        for lp in loops:
            k=tuple(lp)
            if k not in memo: memo[k]=chi(U,lp)**2
            v=v*memo[k]
        r=r+v
    return float(c)*r, float(c)*sum(4**len(l) for l in ts)
