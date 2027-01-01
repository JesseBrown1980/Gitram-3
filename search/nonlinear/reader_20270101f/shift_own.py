# own test of the bounds for s', s'' (with directions v'), by exact order-2 Taylor arithmetic on all 81 x (mean of shortest paths). float.
import numpy as np
from itertools import product
from formula_t2 import T2, mul, expo
rng=np.random.default_rng(2)
S=list(product((-1,0,1),repeat=4))
links=[(p,a) for p in S for a in range(4) if p[a]<1]; at={l:i for i,l in enumerate(links)}
go=lambda p,a,k=1: tuple(p[j]+(k if j==a else 0) for j in range(4))
G=np.zeros((216,81)); ix={p:i for i,p in enumerate(S)}
for i,(p,a) in enumerate(links): G[i,ix[p]]-=1; G[i,ix[go(p,a)]]+=1
PB=np.eye(216)-G@np.linalg.pinv(G)
conj=np.array([1,-1,-1,-1.])
def inv(t): return T2(*[c*conj for c in t.c])   # all coefficients real-linear; inverse of unit = conjugate
one=T2(*[np.array([1.,0,0,0])]+[np.zeros(4)]*3)
def add(a,b): return T2(*[x+y for x,y in zip(a.c,b.c)])
def sc(a,k): return T2(*[x*k for x in a.c])
def means(E):      # mean of the shortest paths centre -> z
    M={(0,0,0,0):one}
    for z in sorted(S,key=lambda p:sum(map(abs,p))):
        if z==(0,0,0,0): continue
        act=[a for a in range(4) if z[a]]; t=None
        for a in act:
            y=go(z,a,-z[a]); e=E[at[(y,a)]] if z[a]==1 else inv(E[at[(z,a)]])
            w=M[y]*e; t=w if t is None else add(t,w)
        M[z]=sc(t,1/len(act))
    return M
def face_mean(E1,Ex,E2):  # Ex: dict transverse -> element of the crossing link
    M1,M2=means(E1),means(E2); tot=None
    for z in S:
        st=M1[z]; p=z
        for k in range(3):
            if p[0]==1: st=st*Ex[p[1:]]; p=(-1,)+p[1:]; side=2
            else: st=st*((E1 if k<1-z[0] else E2)[at[(p,0)]]); p=go(p,0)
        st=st*inv(M2[z]); tot=st if tot is None else add(tot,st)
    return sc(tot,1/81)
TR=list(product((-1,0,1),repeat=3))
def solve(b1,b2,x,v,d1,d2):  # s as order-2 Taylor: s0,s_t,s_u,s_tu
    s=[v[0].copy(),v[1].copy(),v[2].copy(),np.zeros(3)]
    E1=[expo(b1[0][i],b1[1][i],b1[2][i],0*b1[0][i]) for i in range(216)]
    E2=[expo(b2[0][i],b2[1][i],b2[2][i],0*b2[0][i]) for i in range(216)]
    ev=inv(expo(v[0],v[1],v[2],0*v[0]))
    for it in range(12):
        Ex={t:expo(x[0][j]+s[0],x[1][j]+s[1],x[2][j]+s[2],s[3]) for j,t in enumerate(TR)}
        m=face_mean(E1,Ex,E2)*ev
        r=[c[1:] for c in m.c]; s=[a-b for a,b in zip(s,r)]
        if max(np.abs(q).max() for q in r)<1e-15: break
    return s
def cap(f,l): return f*(l/np.linalg.norm(f,axis=-1).max())
best=np.zeros(4)
for scale in (30.,400.):
    for trial in range(40):
        kind=trial%4
        def fld(l,n=216):
            f=rng.normal(size=(n,3))
            if kind==1: f=np.outer(rng.choice([-1,1],n),rng.normal(size=3))
            if kind==2: f=np.outer(rng.choice([-1,1],n),[1,0,0])+.3*rng.normal(size=(n,3))
            if kind==3: f=np.cross(f,rng.normal(size=3))
            f=PB@f if n==216 else f-f.mean(0)
            return cap(f,l) if l else f
        Li,Lx=1.6e-5*scale,6.3e-5*scale
        b1=[fld(Li),fld(0),fld(0)]; b2=[fld(Li),fld(0),fld(0)]; x=[fld(Lx,27),fld(0,27),fld(0,27)]
        w=rng.choice([0,1,5]); v=[1e-12*rng.normal(size=3),w*rng.normal(size=3),w*rng.normal(size=3)]
        if kind==2: v[1]*=.0
        s=solve(b1,b2,x,v,None,None); N=np.linalg.norm
        K0=10*Li+Lx+N(s[0])
        # path sums: use the mean by visits for s' and the crude E_P[(sum)^2] via Cauchy-free direct enumeration over z with maximal/mean sums
        vis=globals().setdefault("VIS",None)
        if vis is None:
            from collections import defaultdict; from itertools import permutations
            P=[]
            for z in S:
                o=sorted(set(permutations([a for a in range(4) if z[a]])))
                for a in o:
                    for c in o:
                        p=(0,0,0,0); let=[]; side=0
                        for (i,e) in [(i,z[i]) for i in a]+[(0,1)]*3+[(i,-z[i]) for i in reversed(c)]:
                            if side==0 and i==0 and e==1 and p[0]==1: l=("x",TR.index(p[1:])); p=(-1,)+p[1:]; side=1
                            else:
                                q=go(p,i,e); l=(side,at[(min(p,q),i)]); p=q
                            if let and let[-1]==l: let.pop()
                            else: let.append(l)
                        P.append((1/81/len(o)**2,let))
            VIS=P
        def sums(k,with_s):
            n1,n2,nx=N(b1[k],axis=1),N(b2[k],axis=1),N(x[k],axis=1)+(N(s[k]) if with_s else 0)
            return np.array([sum((nx if l[0]=="x" else (n1 if l[0]==0 else n2))[l[1]] for l in p) for _,p in VIS])
        W=np.array([w_ for w_,_ in VIS])
        bs1=(K0*(W*sums(1,False)).sum()+N(v[1]))/(1-K0)
        A,Bq=sums(1,True)+N(v[1]),sums(2,True)+N(v[2])
        bs2=(W*A*Bq).sum()/(1-K0)
        bs0=1.01*N(v[0])+.56*K0**2
        best=np.maximum(best,[N(s[0])/bs0,N(s[1])/bs1,N(s[3])/bs2,0])
    print("scale %g: reached of the bounds: s %.3f  s' %.3f  s''(mixed) %.3f"%(scale,*best[:3]),flush=True)
