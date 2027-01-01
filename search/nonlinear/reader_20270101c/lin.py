import numpy as np, itertools
from fractions import Fraction as Fr
from geom import *
from scipy.optimize import linprog
import scipy.sparse as sp
R1=Region(1); R2=Region(2)
print("links,squares,sites",len(R1.links),len(R1.sq),len(R1.sites),"|",len(R2.links),len(R2.sq),len(R2.sites),len(R2.cross))
P=face_paths(R2); print("words",len(P),"tot",sum(P.values()))
Ered=sum(c*len(reduce_word(w)) for w,c in P.items()); Ered2=sum(c*len(reduce_word(w))**2 for w,c in P.items()); print("E|P| reduced",Ered,"E|P|^2",Ered2,"unreduced",sum(c*len(w) for w,c in P.items()), "max",max(len(reduce_word(w)) for w in P))
m,pos=mean_row(R2,P)
print("mean row on crossing", set(np.round(m[R2.cross]*27,12)))
# Hodge identity
for R in (R1,):
    L=R.C.T@R.C+R.D@R.D.T
    # predicted: for component a: L_a + sum path laplacians
    n=len(R.links); M=np.zeros((n,n))
    for i,(x,a) in enumerate(R.links):
        M[i,i]+=2
        for s in(1,-1):
            k=R.li.get((add(x,a,s),a)); 
            if k is not None: M[i,k]-=1
        for b in range(4):
            if b==a: continue
            for s in(1,-1):
                k=R.li.get((add(x,b,s),a))
                if k is not None: M[i,k]-=1; M[i,i]+=1
    print("Hodge identity error one block",abs(L-M).max())
# LP for constant: max b_l  s.t. |C b|<=1, div b=0 at the noncentral sites, mean b=0 ; and the dual min sum|g|
def lp(R,l,mean=None,nc=True):
    n=len(R.links)
    ctr=[R.si[c] for c in R.centres]
    S=[i for i in range(len(R.sites)) if i not in ctr] if nc else list(range(len(R.sites)))
    Aeq=R.D[:,S].T; 
    if mean is not None: Aeq=np.vstack([Aeq,mean])
    c=np.zeros(n); c[l]=-1
    r=linprog(c,A_ub=sp.csr_matrix(np.vstack([R.C,-R.C])),b_ub=np.ones(2*len(R.sq)),A_eq=sp.csr_matrix(Aeq),b_eq=np.zeros(len(Aeq)),bounds=(None,None),method='highs')
    return -r.fun,r.x
if __name__=="__main__":
    seen={}
    for l in R1.int:
        j=R1.j(l)
        if j in seen and len(seen[j])>1: continue
        v,_=lp(R1,l); seen.setdefault(j,[]).append(v)
    print("internal, LP optimum by j (two links each)",seen)
    ext={}
    for l in R2.cross:
        k=R2.j(l); v,x=lp(R2,l,m)
        ext.setdefault(k,[]).append(v)
        if len(ext[k])==1: np.save(f"win_c{k}.npy",x); 
    print("crossing, LP optimum by k, all 27",{k:(min(v),max(v),len(v)) for k,v in ext.items()})
    # with slack m: dual value of the mean equals exactly 1? test mean b = 1
    for k in range(4):
        l=[q for q in R2.cross if R2.j(q)==k][0]
        # certificate by curlTcurl + grad gradT
        e=-m.copy(); e[l]+=1
        L=R2.C.T@R2.C+R2.D@R2.D.T
        h=np.linalg.lstsq(L,e,rcond=None)[0]; g=R2.C@h; v=R2.D.T@h
        print("k",k,"certificate sum|g|",abs(g).sum(),"residual",abs(R2.C.T@g+R2.D@v-e).max(), "rank",np.linalg.matrix_rank(L),"v at centres",v[[R2.si[c] for c in R2.centres]])
    for j in range(4):
        l=[q for q in R1.int if R1.j(q)==j][0]
        L=R1.C.T@R1.C+R1.D@R1.D.T; e=np.zeros(len(R1.links)); e[l]=1; h=np.linalg.solve(L,e); print("j",j,"sum|g| internal",abs(R1.C@h).sum())
    # K
    B=R1.D.copy(); ctr=R1.si[(0,0,0,0)]; S=[i for i in range(81) if i!=ctr]; B=B[:,S]
    K=np.linalg.solve(B.T@B,B.T); jj=np.array([R1.j(l) for l in range(216)])
    s1=(abs(K)@(jj/2)); s2=abs(K).sum(1)
    sh=lambda i:sum(1 for c in R1.sites[S[i]] if c)
    for q in range(1,5):
        I=[i for i in range(80) if sh(i)==q]; print("shell",q,"sum|K|j/2",s1[I].min(),s1[I].max(),"sum|K|",s2[I].min(),s2[I].max())
