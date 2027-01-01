# the linear problem, own matrices: smallest kappa with  sum_good(F^2-F'^2) - sum_touch F'^2 >= kappa * sum_good u_p F^2  (one colour, flat C); also own total cost constant
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla, sys
from itertools import product
from su2 import Lat, PL
LB=int(sys.argv[1]); L=Lat(LB); n=L.n; Nl=4*n**4
def basis():
    Z=np.linalg.svd(L.D)[0][:,80:]; H=np.linalg.svd(np.ones((1,27)))[2][1:].T; R=[];C=[];V=[];grp=[];col=0
    lab=np.arange(Nl).reshape((n,)*4+(4,))
    for ib,b in enumerate(product(range(LB),repeat=4)):
        rows=L.gidx[ib]; R.append(np.repeat(rows,136)); C.append(np.tile(np.arange(136),216)+col); V.append(Z.ravel()); col+=136; grp+=[(ib,-1)]*136
        sl=tuple(slice(3*t,3*t+3) for t in b)
        for a in range(4):
            rows=lab[sl][...,a][L.t[a][sl]==1]; assert len(rows)==27
            R.append(np.repeat(rows,26)); C.append(np.tile(np.arange(26),27)+col); V.append(H.ravel()); col+=26; grp+=[(ib,a)]*26
    return sp.csr_matrix((np.concatenate(V),(np.concatenate(R),np.concatenate(C))),shape=(Nl,col)),grp
Q,grp=basis(); lab=np.arange(Nl).reshape((n,)*4+(4,)); m=6*n**4; r_=[];c_=[];v_=[]; rl=np.arange(m).reshape((n,)*4+(6,))
for k,(a,c) in enumerate(PL):
    for e,s in ((lab[...,a],1),(np.roll(lab[...,c],-1,a),1),(np.roll(lab[...,a],-1,c),-1),(lab[...,c],-1)): r_.append(rl[...,k].ravel()); c_.append(e.ravel()); v_.append(np.full(n**4,s))
D=sp.csr_matrix((np.concatenate(v_),(np.concatenate(r_),np.concatenate(c_))),shape=(m,Nl))@Q
Y=eval(sys.argv[3]) if len(sys.argv)>3 else [(0,0,0,0)]
for r in map(float,sys.argv[2].split(',')):
    d,uB,uf,up,lo=L.weights(Y,r); ub=uB.reshape(-1); uff=uf.reshape(-1,4); w=np.array([ub[b] if a<0 else uff[b,a] for b,a in grp]); keep=w<1
    Dk=D[:,keep]; g=(lo.ravel()>0); dg=sp.diags(g.astype(float)); W=sp.diags(1-w[keep]); D2=Dk@W
    A=(Dk.T@dg@Dk-D2.T@D2).tocsr(); M=(Dk.T@sp.diags(g*up.ravel())@Dk).tocsr()
    # smallest eigenvalue of A - kappa M, bisection in kappa (sign only)
    lo_,hi=-1.,2.
    for it in range(12):
        k=(lo_+hi)/2; e=sla.eigsh(A-k*M,k=1,which='SA',tol=1e-7,maxiter=20000,return_eigenvectors=False)[0]
        if e>0: lo_=k
        else: hi=k
    print('blocks per direction',LB,'|Y|',len(Y),'rate %.4f'%r,'unknowns',keep.sum(),'smallest saved share between %.4f and %.4f (the proof needs > 0; its bound is 0.076)'%(lo_,hi),flush=True)
