"""test 3: exact conditional mean of sum |s|^2 given all links outside A, against the bound of the lemma for that A.
A link of label 1 enters |s|^2 with degree 2, so the mean over its law (class function of U V, first moment r = I_3/I_1) is exact with the four points
1, i, j, k and weights (1+3r)/4, (1-r)/4.  The bound: own strands (pair.py), counts by links, no program of the note; the program's value for the same A is compared too.
Links of label >= 2 on closed chains are left out of A here (test 4)."""
import sys, itertools; sys.path[:0]=['/home/claude/readers/r136/work/prog']
import numpy as np, means
from scipy.special import ive
from rat import Q
from mine import *
from pair import *
beta=float(sys.argv[1]); steps=int(sys.argv[2]); F=int(sys.argv[3]); rng=np.random.default_rng(int(beta*1000))
R=lambda k: np.where(k>1e-9, ive(3,np.maximum(k,1e-9))/ive(1,np.maximum(k,1e-9)),0)
r1=float(R(np.array(8*beta)))
near=[{j for p in PLQ if i in p for j in p if j!=i} for i in range(24)]
assert all(near[i]==means.NEAR[i] for i in range(24))
E4=np.eye(4)
def cond(n,a,U,sg):
    """exact mean given the links outside a"""
    a=list(a); f=len(U); W=np.ones((f,1)); X=U[:,None]
    for l in a:
        S=staple(U,l,sg); k=np.linalg.norm(S,axis=1); z=k<1e-12; V=S/np.where(z,1,k)[:,None]; V[z]=[1,0,0,0]; V=conj(V); r=R(2*beta*k)
        w=np.stack([(1+3*r)/4]+[(1-r)/4]*3,1)
        X=np.repeat(X,4,axis=1).copy(); m=X.shape[1]//4
        for j in range(4):
            X[:,j::4,l]=qmul(np.broadcast_to(E4[j],V.shape),V)[:,None]
        W=np.repeat(W,4,axis=1)*np.tile(w,(1,m))
    Y=X.reshape(-1,24,4); r=np.concatenate([rho(n,Y[i:i+20000]) for i in range(0,len(Y),20000)])
    return (r.reshape(f,-1)*W).sum(1)
def mybound(n,a):
    c,ts=terms(n); s=0
    for loops in ts:
        v=1
        for lp in loops: v*=1+3*r1**sum(1 for i,_ in lp if i in a and n[i]==1)
        s+=v
    return float(c)*s
def progbound(n,a):
    closed,tm,ch,col=means.loops(n)
    form=([(m,len(a&set(l))) for m,l in closed],[(c,[sum(len(a&set(ch[j][3])) for j in one) for one in key]) for key,c in sorted(tm.items())],col)
    r=[Q(1)]+[Q(round(float(ive(2*j+1,8*beta)/ive(1,8*beta))*2**50)+1,2**50) for j in range(1,7)]
    v=means.value(form,r); return v.n/v.d
top=[]
for E in (4,6):
    for (n,k) in means.label_sets(E):
        free=[i for i in range(24) if n[i]==1]
        ch=means.reduce(n)
        As=[]
        def look(i,a):
            if i==len(free): As.append(frozenset(a)); return
            look(i+1,a)
            if not a&near[free[i]]: look(i+1,a|{free[i]})
        look(0,frozenset())
        # one A per value of the program's bound, all sizes; the maximal ones
        d={}
        for a in As:
            d.setdefault((len(a),round(progbound(n,a),9)),a)
        res=[]
        for (sz,pb),a in sorted(d.items(),key=lambda x:x[0]):
            if not a: continue
            sz=len(a); f=max(2,F>>(2*max(0,sz-2))); mb=mybound(n,a) if E==4 or not any(x>1 for x in n) or True else None
            best=0
            for tw in ((0,0,0),(1,0,0),(1,1,0),(1,1,1)):
                sg=twist_signs(tw)
                U=haar(rng,(f,24)); U[0]=[1,0,0,0]
                if f>2: U[1:f//2]=U[1:f//2]*.2+np.array([1,0,0,0]); U/=np.linalg.norm(U,axis=-1,keepdims=True)
                v=cond(n,a,U,sg); al=v[0]
                e=.5
                for _ in range(steps):              # hill climbing, every field on its own
                    T=U+e*rng.normal(size=U.shape)*(rng.random((f,24,1))<.3); T/=np.linalg.norm(T,axis=-1,keepdims=True); t=cond(n,a,T,sg); g=t>v
                    U[g]=T[g]; v[g]=t[g]; e*=.9 if g.mean()<.2 else 1.05
                if tw==(0,0,0): aligned=al
                best=max(best,v.max())
            res.append((sz,aligned,best,pb,mb)); top.append(best/pb)
            assert best<=pb*(1+1e-7), ('LEMMA FALSE',n,a,best,pb)
            assert aligned<=pb*(1+1e-7)
        if not res: continue
        mx=max(res,key=lambda x:x[2]/x[3])
        w=min(res,key=lambda x:x[3])
        print(E,''.join(map(str,n)),'A tried',len(res),'| closest: |A|=%d aligned %.6f climbed %.6f program %.6f own strands %.6f'%mx,'| least bound: |A|=%d aligned %.6f climbed %.6f program %.6f own %.6f'%w,flush=True)
print('beta',beta,'r1',r1,'largest quotient',max(top))
