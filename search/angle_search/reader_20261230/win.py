# Own window code (numpy, floating point), written from the notes. Shares no code with the repository.
import numpy as np, itertools
from itertools import product, permutations, combinations
from math import factorial
from fractions import Fraction as Fr
def add(x,a,k=1): y=list(x); y[a]+=k; return tuple(y)
SITE=[(t,)+r for t in range(-1,5) for r in product((-1,0,1),repeat=3)]; SI={x:i for i,x in enumerate(SITE)}
LINK=[(x,a) for x in SITE for a in range(4) if add(x,a) in SI]; LI={l:i for i,l in enumerate(LINK)}; N=len(LINK)
SQ=[(x,a,b) for x in SITE for a in range(4) for b in range(a+1,4) if add(add(x,a),b) in SI]; QI={s:i for i,s in enumerate(SQ)}; P=len(SQ)
RING=np.array([[LI[x,a],LI[add(x,a),b],LI[add(x,b),a],LI[x,b]] for x,a,b in SQ]); SG=np.array([1,1,-1,-1])
XX=np.array([SI[x] for x,a in LINK]); YY=np.array([SI[add(x,a)] for x,a in LINK])
CR=np.array([a==0 and x[0]==1 for x,a in LINK]); MIDSQ=np.array([a==0 and x[0]==1 for x,a,b in SQ])
B1,B2=(1,0,0,0),(2,0,0,0)
MC=(Fr(3,2),0,0,0)
dev=np.array([float(sum(abs(x[j]-MC[j]) for j in range(4) if j!=a)/2) for x,a in LINK])
def cen(x): return (0,0,0,0) if x[0]<=1 else (3,0,0,0)
# ---- quaternions
def qm(p,q):
    a,b,c,d=np.moveaxis(p,-1,0); e,f,g,h=np.moveaxis(q,-1,0)
    return np.stack([a*e-b*f-c*g-d*h,a*f+b*e+c*h-d*g,a*g-b*h+c*e+d*f,a*h+b*g-c*f+d*e],-1)
def qc(p): return p*np.array([1,-1,-1,-1.])
def qexp(v):
    t=np.linalg.norm(v,axis=-1,keepdims=True); return np.concatenate([np.cos(t),v*np.sinc(t/np.pi)],-1)
def qlog(q):
    n=np.linalg.norm(q[...,1:],axis=-1,keepdims=True); t=np.arctan2(n,q[...,:1]); return q[...,1:]*np.where(n>1e-300,t/np.maximum(n,1e-300),1)
def ad(q):
    w,x,y,z=np.moveaxis(q,-1,0)
    return np.stack([np.stack([1-2*(y*y+z*z),2*(x*y-w*z),2*(x*z+w*y)],-1),np.stack([2*(x*y+w*z),1-2*(x*x+z*z),2*(y*z-w*x)],-1),np.stack([2*(x*z-w*y),2*(y*z+w*x),1-2*(x*x+y*y)],-1)],-2)
def skew(v):
    x,y,z=np.moveaxis(v,-1,0); o=0*x
    return np.stack([np.stack([o,-z,y],-1),np.stack([z,o,-x],-1),np.stack([-y,x,o],-1)],-2)
def norm(v): return np.linalg.norm(v,axis=-1)
# ---- lattice words
def letters(b,v): return [(a,1 if v[a]>b[a] else -1) for a in range(4) for _ in range(abs(v[a]-b[a]))]
def go(x,l):
    a,s=l
    if s>0: return add(x,a),LI[x,a]
    y=add(x,a,-1); return y,LI[y,a]
def sqat(p,l1,l2):
    (a,s),(b,t)=l1,l2; z=list(p)
    if s<0: z[a]-=1
    if t<0: z[b]-=1
    return QI[tuple(z),min(a,b),max(a,b)]
def others(start,w,k):
    x=start; tot=0.; c=None
    for m,l in enumerate(w):
        if m==k: c=x
        x,e=go(x,l)
        if m not in (k,k+1): tot+=dev[e]
    return c,tot
G2=np.where(MIDSQ,(dev[RING[:,0]]+dev[RING[:,2]])/2,0.)
def link_strips():
    s=np.zeros((N,P)); cost=np.zeros(N)
    for l,(x,i) in enumerate(LINK):
        y=add(x,i)
        for b in (B1,B2):
            out=abs(y[i]-b[i])>abs(x[i]-b[i]); far=y if out else x
            ws=sorted(set(permutations(letters(b,far)))); ni=sum(1 for q in ws[0] if q[0]==i)
            wt=.5/len(ws)/ni
            for w0 in ws:
                for m in range(len(w0)):
                    if w0[m][0]!=i: continue
                    w=list(w0)
                    for k in range(m,len(w)-1):
                        if w[k+1][0]!=i:
                            c,t=others(b,w,k); p=sqat(c,w[k],w[k+1]); j=w[k+1][0]
                            sg=w[k][1]*w[k+1][1]*(-1 if i<j else 1)       # after - before in units of F
                            s[l,p]+=wt*sg*(1 if out else -1); cost[l]+=wt*(t+G2[p])
                        w[k],w[k+1]=w[k+1],w[k]
    return s,cost
def site_strips():
    th=np.zeros((len(SITE),P)); cost=np.zeros(len(SITE))
    def swap(start,w,k,wt,si,extra=0):
        """exchange letters k,k+1 of w; adds wt * (after - before) to row si"""
        a,s=w[k]; b,t=w[k+1]
        if a==b: w[k],w[k+1]=w[k+1],w[k]; return
        c,o=others(start,w,k); p=sqat(c,w[k],w[k+1])
        th[si,p]+=wt*s*t*(-1 if a<b else 1); cost[si]+=abs(wt)*(o+G2[p]+(dev[RING[p,0]]+dev[RING[p,2]] if extra else 0))
        w[k],w[k+1]=w[k+1],w[k]
    for si,v in enumerate(SITE):
        c=cen(v)
        if v==c: continue
        for b in (B1,B2):
            side=1 if c[0]>b[0] else -1; naxis=abs(c[0]-b[0]); lt=letters(c,v)
            back=(0,-side) in lt
            if back:                       # Im N = Im(moved) - (moved - N)
                ws=sorted(set(permutations(lt)))
                for w0 in ws:
                    w=list(w0); k=w.index((0,-side))
                    while k: swap(c,w,k-1,-.5/len(ws),si,1); k-=1
                naxis-=1
            lb=letters(b,v); ws=sorted(set(permutations(lb))); n0=abs(v[0]-b[0]); picks=list(combinations(range(n0),naxis))
            for w0 in ws:                  # words b->v have mean r_v (real); moved words are axis^naxis + path
                pl=[k for k,l in enumerate(w0) if l[0]==0]
                for pk in picks:
                    w=list(w0)
                    for t,q in enumerate(pk):
                        k=pl[q]
                        while k>t: swap(b,w,k-1,.5/len(ws)/len(picks),si); k-=1
    return th,cost
def site_rad():
    """k_v with 1-r_v <= k_v delta^2, from the mean squared inversion distance of two sampled words (from the farther base)"""
    out={}
    def dist(u,w):
        lab=lambda s:[(l,s[:i].count(l)) for i,l in enumerate(s)]
        a,b=lab(u),lab(w); q=[b.index(t) for t in a]
        return sum(1 for i in range(len(q)) for j in range(i+1,len(q)) if q[i]>q[j])
    for n in range(3):
        for s in range(4):
            near=[(0,)+w for w in set(permutations([0]*n+list(range(1,s+1))))]; farr=list(set(permutations([0]*(n+1)+list(range(1,s+1)))))
            pool=[(w,.5/len(near)) for w in near]+[(w,.5/len(farr)) for w in farr]
            q=sum(p*r*dist(u,w)**2 for u,p in pool for w,r in pool); out[n,s]=125*q/498
    return out
def paths():
    """shortened words centre->centre: (letters list, weight, squares to the straight path)"""
    res=[]
    for z in product((-1,0,1),repeat=4):
        ax=[a for a in range(4) if z[a]]; perms=list(permutations(ax))
        for p in perms:
            for q in perms:
                w=[(a,z[a]) for a in p]+[(0,1)]*3+[(a,-z[a]) for a in reversed(q)]
                x=(0,0,0,0); o=[]
                for l in w:
                    x,e=go(x,l)
                    if o and o[-1]==(e,-l[1]): o.pop()
                    else: o.append((e,l[1]))
                area=0
                for j in ax:
                    if j:
                        f=lambda r: z[0] if z[0] and r.index(0)<r.index(j) else 0
                        area+=abs(3+f(q)-f(p))
                tr=[a for a in ax if a]
                area+=sum(1 for a,b in combinations(tr,2) if (p.index(a)<p.index(b))!=(q.index(a)<q.index(b)))
                res.append((o,1/81/len(perms)**2,area))
    return res
WORDS=paths()
class Words:
    def __init__(s):
        s.by={}
        for o,w,n in WORDS: s.by.setdefault(len(o),[]).append((o,w,n))
        s.pack=[]
        for n,l in sorted(s.by.items()):
            s.pack.append((np.array([[e for e,_ in o] for o,_,_ in l]),np.array([[t for _,t in o] for o,_,_ in l]),np.array([w for _,w,_ in l]),np.array([a for _,_,a in l])))
W=Words()
# ---- frames
ORD={}
def base_means(U,b):
    """mean over shortest paths from b by recursion on the last letter"""
    if b not in ORD: ORD[b]=sorted(range(len(SITE)),key=lambda i:sum(abs(SITE[i][k]-b[k]) for k in range(4)))
    M=np.zeros((len(SITE),4))
    for i in ORD[b]:
        x=SITE[i]; n=[x[k]-b[k] for k in range(4)]; tot=sum(map(abs,n))
        if tot==0: M[i]=[1,0,0,0]; continue
        for a in range(4):
            if n[a]>0: y=add(x,a,-1); M[i]+=abs(n[a])/tot*qm(M[SI[y]],U[LI[y,a]])
            elif n[a]<0: y=add(x,a,1); M[i]+=abs(n[a])/tot*qm(M[SI[y]],qc(U[LI[x,a]]))
    return M
def frame(U):
    g=U[LI[B1,0]]; M=.5*base_means(U,B1)+.5*qm(g[None],base_means(U,B2)); r=norm(M); Q=M/r[:,None]
    return qm(qm(Q[XX],U),qc(Q[YY])),r,Q
def plaq(U): return qm(qm(U[RING[:,0]],U[RING[:,1]]),qc(qm(U[RING[:,3]],U[RING[:,2]])))
def angle(U): p=plaq(U); return np.arctan2(norm(p[:,1:]),p[:,0])
def field(A,d):
    s=d*1e-6/angle(qexp(A*1e-6)).max()
    for _ in range(40): s*=d/angle(qexp(A*s)).max()
    return qexp(A*s)
def Fvec(V):
    """common vector per square: difference along the outward two-step paths, times the step signs, imaginary part (V in the frame)"""
    out=np.zeros((P,3)); A,B,C,D=[V[RING[:,k]] for k in range(4)]       # lower a-link, right b-link, upper a-link, left b-link
    for p,(x,a,b) in enumerate(SQ):
        def E(sa,sb):
            # outward from the corner nearest to the base
            u=A[p] if sa>0 else qc(A[p]); up=C[p] if sa>0 else qc(C[p])
            first=B[p] if sa>0 else D[p]; second=D[p] if sa>0 else B[p]     # b-link reached after the a step / at the start corner
            v=first if sb>0 else qc(first); w0=second if sb>0 else qc(second)
            if sb<0: u,up=up,u                                               # start corner is an upper corner
            return sa*sb*(qm(u,v)-qm(w0,up))
        def sgn(k,base): return 1 if x[k]>=base else -1
        sb=1 if x[b]>=0 else -1
        if a==0:
            if x[0]==1: e=.5*(E(1,sb)+E(-1,sb))
            else: e=E(1 if x[0]>=2 else -1,sb)
        else: e=E(1 if x[a]>=0 else -1,sb)
        out[p]=e[1:]
    return out
