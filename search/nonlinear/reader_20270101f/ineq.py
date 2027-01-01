# Own proof of (a),(b),(c): A = RHS-LHS+penalty; rounded Cholesky, exact remainder, all four orientations for (c).
import numpy as np, itertools, sys
from scipy.linalg import eigh, null_space
def region(blocks):
    S=set()
    for b in blocks: S|={tuple(3*b[i]+z[i] for i in range(4)) for z in itertools.product(range(3),repeat=4)}
    return S
def add(s,m,k=1): t=list(s); t[m]+=k; return tuple(t)
def build(blocks):
    S=region(blocks); links=[(s,m) for s in sorted(S) for m in range(4) if add(s,m) in S]
    ix={l:i for i,l in enumerate(links)}
    bl=lambda s: tuple(c//3 for c in s)
    cross=np.array([bl(s)!=bl(add(s,m)) for s,m in links])
    n=np.array([sum(1 for i in range(4) if i!=m and s[i]%3!=1) for s,m in links])
    Cin=[];Cbt=[]
    for s in sorted(S):
        for m in range(4):
            for k in range(m+1,4):
                if add(s,m) in S and add(s,k) in S and add(add(s,m),k) in S:
                    r=np.zeros(len(links),dtype=np.int64)
                    r[ix[(s,m)]]+=1; r[ix[(add(s,m),k)]]+=1; r[ix[(add(s,k),m)]]-=1; r[ix[(s,k)]]-=1
                    bs={bl(s),bl(add(s,m)),bl(add(s,k)),bl(add(add(s,m),k))}
                    (Cin if len(bs)==1 else Cbt).append(r)
    D=[]
    for s in sorted(S):
        r=np.zeros(len(links),dtype=np.int64)
        for m in range(4):
            l=(s,m)
            if l in ix and not cross[ix[l]]: r[ix[l]]+=1
            l=(add(s,m,-1),m)
            if l in ix and not cross[ix[l]]: r[ix[l]]-=1
        D.append(r)
    return links,cross,n,np.array(Cin),(np.array(Cbt) if Cbt else np.zeros((0,len(links)),dtype=np.int64)),np.array(D)
def prove(A,name):   # A integer symmetric
    m=len(A); ev=np.linalg.eigvalsh(A.astype(float)); lam=ev[0]
    if lam<=0: print(name,"NOT positive",lam); return False
    sh=lam/2; L=np.linalg.cholesky(A.astype(float)-sh*np.eye(m))
    B=26; Li=np.rint(L*2**B).astype(np.int64)     # entries < 2^5*2^26
    # exact product by splitting in python ints (object)
    hi=Li>>13; lo=Li-(hi<<13)
    f=lambda X,Y: (X.astype(np.float64)@Y.T.astype(np.float64)) # exact below 2^53
    for X in (hi,lo): assert np.abs(X).max()**2*m<2**52
    HH=f(hi,hi).astype(np.int64).astype(object); HL=f(hi,lo).astype(np.int64).astype(object); LL=f(lo,lo).astype(np.int64).astype(object)
    P=HH*2**26+(HL+HL.T)*2**13+LL
    R=A.astype(object)*2**(2*B)-P      # A = P + R; need R >= 0 : diagonal dominance
    Ra=np.abs(R); diag=np.array([R[i,i] for i in range(m)],dtype=object)
    off=Ra.sum(axis=1)-np.array([Ra[i,i] for i in range(m)],dtype=object)
    ok=all(diag[i]>off[i] for i in range(m))
    print(name,"smallest eigenvalue %.5f"%lam,"PROVED by exact product" if ok else "remainder too large")
    return ok
def best(num,den,C):  # sup of x'num x / x'den x on ker C
    N=null_space(C.astype(float)); return eigh(N.T@num@N,N.T@den@N,eigvals_only=True)[-1]
if __name__=="__main__":
    links,cross,n,Ci,_,D=build([(0,0,0,0)])
    G=Ci.T@Ci; I=np.eye(len(links),dtype=np.int64)
    print("block:",len(links),"links",len(Ci),"squares")
    prove(100*G-199*I+6400*D.T@D,"(a) 100/199")
    prove(5*G-4*np.diag(n)+320*D.T@D,"(b) 5/4    ")
    print("best (a) %.6f  (b) %.6f"%(best(I,G,D),best(np.diag(n),G,D)))
    for m in range(4):
        b=[0]*4; b[m]=1
        links,cross,n,Ci,Cb,D=build([(0,0,0,0),tuple(b)])
        X=np.diag(cross.astype(np.int64)); e=cross.astype(np.int64)
        A=270*Cb.T@Cb+51*Ci.T@Ci-100*X+6400*(D.T@D+np.outer(e,e))
        if m==0: print("two blocks:",len(links),"links",len(Ci),"inside",len(Cb),"between")
        prove(A,"(c) direction %d"%m)
        C=np.vstack([D,e[None,:]])
        print("   worst field: left/right = %.5f"%best(X.astype(float),(2.7*Cb.T@Cb+.51*Ci.T@Ci),C))
