"""test 5: the sums over pairs themselves.  Fields from W (weight beta) by heat bath; k_E(i,j) = sum over states s of energy E in one flux sector of K_s s(U_i) conj s(U_j).
   sum_{s in E, t in E'} K_s K_t |W_st|^2 = z^2 mean over i != j of k_E(i,j) conj k_E'(i,j)   (unbiased), z = int W."""
import sys,time; sys.path[:0]=['/home/claude/readers/r136/work/prog']
import numpy as np
from scipy.special import ive
from mine import *
beta=float(sys.argv[1]); tw=tuple(int(c) for c in sys.argv[2]); F=int(sys.argv[3]); z=float(sys.argv[4]); top=int(sys.argv[5]); rng=np.random.default_rng(int(sys.argv[6]))
a=[float(ive(n+1,beta)/ive(1,beta)) for n in range(14)]
def sets(E):
    """label sets of energy E from the cycle space"""
    inpath={0:0}; tree=set()
    while len(inpath)<8:
        for i in range(24):
            p,q=A[i],B[i]
            if (p in inpath)!=(q in inpath):
                if q in inpath: p,q=q,p
                inpath[q]=inpath[p]|1<<i; tree.add(i)
    cyc=np.zeros(1,np.int64)
    for i in range(24):
        if i not in tree: cyc=np.concatenate([cyc,cyc^(1<<i^inpath[A[i]]^inpath[B[i]])])
    w=np.array([sum((cyc>>i)&1 for i in range(24))])[0]
    out=set()
    for c,h in zip(cyc,w):
        if h>E or (E-h)&1: continue
        for m in itertools.combinations_with_replacement(range(24),(E-h)//2):
            n=[int(c>>i&1) for i in range(24)]
            for i in m: n[i]+=2
            if all(ninv([n[i] for i in range(24) if n[i] and x in (A[i],B[i])]) for x in range(8)): out.add(tuple(n))
    return out
def flux(n): return tuple(sum(n[8*d+x] for x in range(8) if not x>>d&1)&1 for d in range(3))
sg=twist_signs(tw); U=haar(rng,(F,24)); U[:F//2]=[1,0,0,0]
for _ in range(40): sweep(rng,U,beta,sg)
cache={}
def DD(i,n):
    if (i,n) not in cache: cache[i,n]=D(U[:,i],n)
    return cache[i,n]
k={}; count={}
for E in ([2] if top>2 else [])+list(range(4,top+1,2)):
    t0=time.time(); buf={}
    def flushb(f):
        M=np.concatenate(buf[f]).astype(np.complex64); g=M.T@M.conj(); k[f,E]=k.get((f,E),0)+g; buf[f]=[]
    for n in sets(E):
        f=flux(n); K=np.prod([a[x] for x in n if x]); s=amps(n,U,DD); buf.setdefault(f,[]).append(np.sqrt(K)*s); count[f,E]=count.get((f,E),0)+len(s)
        if sum(len(x) for x in buf[f])>1500: flushb(f)
    for f in list(buf):
        if buf[f]: flushb(f)
    print('E',E,{f:c for (f,e),c in count.items() if e==E},'%.0f s'%(time.time()-t0),flush=True)
B0=10; idx=np.arange(F)*B0//F
perm=rng.permutation(F); idx=idx[perm]
def pairmean(M):
    """mean over i != j with a jackknife over blocks of fields"""
    M=M.real.astype(float).copy(); np.fill_diagonal(M,0)
    S=np.array([[M[np.ix_(idx==p,idx==q)].sum() for q in range(B0)] for p in range(B0)]); N=np.array([(idx==p).sum() for p in range(B0)])
    full=S.sum()/(F*(F-1)); jk=[]
    for p in range(B0):
        r=S.sum()-S[p].sum()-S[:,p].sum()+S[p,p]; m=F-N[p]; jk.append(r/(m*(m-1)))
    jk=np.array(jk); return full,np.sqrt((B0-1)/B0*((jk-jk.mean())**2).sum())
tot={}
for f in sorted({f for f,e in k}):
    for e in (4,6,8,10):
        for g in (4,6,8,10):
            if (f,e) in k and (f,g) in k and g>=e:
                m,er=pairmean(k[f,e]*k[f,g].conj()); print('PAIR twist',tw,'flux',f,'E',e,g,'%.6e +- %.1e'%(z*z*m,z*z*er),flush=True)
