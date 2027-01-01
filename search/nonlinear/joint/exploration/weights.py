# exploration (floating point): the cost of the weights e^(mu x_1) at the flat field, by coarse momentum, against the bound; second derivative of the action in the coordinates (z_B, x_f)
import numpy as np, math
from itertools import product, permutations
src=open('flat.py').read(); exec(src.split("def prop(k)")[0]); exec("Msg={}\n"+src.split("Msg={}")[1].split("n1=12")[0])
fi,fx=.38,.0229858
cen={}
for a in AX: cen[a]=tuple(.5*(j==a) for j in AX)
def parts(k,mu):
    """matrices for momentum k and weight e^(mu x1): A maps components to links; returns A_plus, A_minus and the squares"""
    out=[]
    for s in (1,-1):
        kk=[k[0]-1j*s*mu]+list(k[1:])      # e^{i k t} -> e^{i k t + s mu t}
        A=np.zeros((324,324),complex)
        for (x,a),i in L.items():
            if not cross(x,a): A[i,i]=1
        # crossing links of face a: x_f (already orthogonal to constants) weighted by its midpoint, shift c_f
        for a in AX:
            ids=[L[x,a] for x in S if x[a]==1]
            P=np.eye(27)-np.ones((27,27))/27
            w=np.exp(s*mu*cen[a][0])
            for i,p in zip(ids,P):
                for j,q in zip(ids,p): A[i,j]+=w*q
            r=np.zeros(324,complex)
            for (x,b),m in Msg.items():
                if b==0 and x[0]==1: continue
                y,bb=swap(x,a),sw(b,a); q,p=phase(y,kk); r[L[q,bb]]-=m*p
            for i in ids: A[i]+=r
        D=[]
        for x in S:
            for a in AX:
                for b in range(a+1,4):
                    v=np.zeros(324,complex)
                    for (y,d,sg) in ((x,a,1),(sh(x,a),b,1),(sh(x,b),a,-1),(x,b,-1)):
                        m,p=phase(y,kk); v=v+sg*p*A[L[m,d]]
                    D.append(v)
        out.append(np.array(D))
    return out
# internal block condition and mean-zero condition: orthonormal basis of the components
C=[]
for x in S:
    if x==(0,0,0,0): continue
    v=np.zeros(324)
    for a in AX:
        if x[a]<1: v[L[x,a]]+=1
        if x[a]>-1: v[L[sh(x,a,-1),a]]-=1
    for a in AX:                                   # only the internal links
        for y in S:
            if y[a]==1: v[L[y,a]]=0
    C.append(v)
for a in AX:
    v=np.zeros(324)
    for x in S:
        if x[a]==1: v[L[x,a]]=1
    C.append(v)
u,s,vh=np.linalg.svd(np.array(C)); Nn=vh[np.sum(s>1e-9):].T
g=np.array([fx if cross(x,a) else fi for (x,a) in L])
GG=Nn.T@np.diag(g)@Nn; Lc=np.linalg.cholesky(GG); Li=np.linalg.inv(Lc)
import random
random.seed(1)
ks=[(0,0,0,0),(np.pi,0,0,0),(.5,0,0,0),(np.pi/2,np.pi/2,0,0),(np.pi,np.pi,np.pi,np.pi),(0,np.pi,np.pi,np.pi)]+[tuple(random.uniform(-np.pi,np.pi) for _ in range(4)) for _ in range(8)]
for mu in (0.01,0.05,0.1,0.3,1.0):
    worst=0;low=9
    for k in ks:
        Dp,Dm=parts(k,mu); D0,_=parts(k,0)
        M=Nn.T@(Dm.conj().T@Dp)@Nn; M0=Nn.T@(D0.conj().T@D0)@Nn
        H=(M+M.conj().T)/2
        d=Li@(H-M0)@Li.T.conj(); worst=max(worst,-np.linalg.eigvalsh(d)[0]); low=min(low,np.linalg.eigvalsh(Li@H@Li.T)[0])
    print('mu %.2f: largest loss %.4f (bound %.3f); lowest value of the weighted form %.3f (needed 1 - loss)'%(mu,worst,.4833*(math.sinh(mu)/math.sinh(.01))**2,low))
