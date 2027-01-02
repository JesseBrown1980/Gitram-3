# floating-point check of the three flat inequalities (a),(b),(c) used in Lemma 1 (measured, not evidence)
import numpy as np, scipy.linalg as sl
from itertools import product
def region(mu=None):
    ext=[3]*4
    if mu is not None: ext[mu]=6
    S=[tuple(s) for s in product(*[range(e) for e in ext])]; idx={s:i for i,s in enumerate(S)}
    def up(s,i): t=list(s); t[i]+=1; return tuple(t)
    L=[(s,i) for s in S for i in range(4) if up(s,i) in idx]; li={l:k for k,l in enumerate(L)}
    Sq=[(s,i,j) for s in S for i in range(4) for j in range(i+1,4) if up(up(s,i),j) in idx]
    C=np.zeros((len(Sq),len(L)))
    for q,(s,i,j) in enumerate(Sq):
        C[q,li[(s,i)]]+=1; C[q,li[(up(s,i),j)]]+=1; C[q,li[(up(s,j),i)]]-=1; C[q,li[(s,j)]]-=1
    blk=lambda s:0 if mu is None else s[mu]//3
    cr=np.array([blk(s)!=blk(up(s,i)) for s,i in L]); 
    T=np.array([len({blk(s),blk(up(s,i)),blk(up(s,j))}) for s,i,j in Sq])
    # divergence inside blocks
    D=np.zeros((len(S),len(L)))
    for k,(s,i) in enumerate(L):
        if not cr[k]: D[idx[s],k]-=1; D[idx[up(s,i)],k]+=1
    n=np.array([sum(1 for j in range(4) if j!=i and s[j]%3!=1) for s,i in L])
    return C,D,cr,T,n
C,D,cr,T,n=region()
N=sl.null_space(D); M=N.T@C.T@C@N
print("(a) best",sl.eigh(N.T@N,M,eigvals_only=True)[-1],"(b) best",sl.eigh(N.T@np.diag(n*1.0)@N,M,eigvals_only=True)[-1])
for mu in range(4):
    C,D,cr,T,n=region(mu)
    D2=np.vstack([D,cr*1.0]); N=sl.null_space(D2)
    R=2.7*C[T==2].T@C[T==2]+0.51*C[T==1].T@C[T==1]
    X=np.diag(cr*1.0)
    # the mean of x need not vanish jointly with div; x has sum 0
    ev=sl.eigh(N.T@X@N,N.T@R@N+1e-12*np.eye(N.shape[1]),eigvals_only=True)[-1]
    print("(c) mu",mu,"largest ratio",ev)
