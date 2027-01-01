from torus import *
import scipy.sparse as sp, time
from scipy.optimize import linprog
t=T(2); t.K()
n=t.N*4; lid=lambda x,a:x*4+a
rows=[];cols=[];vals=[];p=0
x=np.arange(t.N)
for a,b in t.planes:
    r=p+x; p+=t.N
    for c,v in((lid(x,a),1),(lid(t.nx[:,a],b),1),(lid(t.nx[:,b],a),-1),(lid(x,b),-1)):
        rows.append(r);cols.append(c);vals.append(np.full(t.N,v))
C=sp.csr_matrix((np.concatenate(vals),(np.concatenate(rows),np.concatenate(cols))),shape=(p,n))
# divergence at noncentral sites
L=[(l,c) for l,c in zip(*t.blinks)]
rr=[];cc=[];vv=[]
for c in range(t.nb):
    for i in range(216):
        xx,a=t.blinks[0][c*216+i],t.blinks[1][c*216+i]
        for j in np.nonzero(t.B[i])[0]: rr.append(c*80+j);cc.append(lid(xx,a));vv.append(t.B[i,j])
D=sp.csr_matrix((vv,(rr,cc)),shape=(t.nb*80,n))
# mean rows, flat: by perturbing the identity numerically is wasteful: use structure
one=np.zeros((t.N,4,4)); one[...,0]=1
M=sp.lil_matrix((t.nb*4,n))
from geom import face_paths
P=face_paths(None)
for a in range(4):
    perm=[a]+[q for q in range(4) if q!=a]
    for w,c in P.items():
        pos=t.cs.copy()
        for q,s in w:
            d=perm[q]; e=np.eye(4,dtype=int)[d]
            if s==1: src=t.idx(pos); pos=pos+e
            else: pos=pos-e; src=t.idx(pos)
            for f in range(t.nb): M[f*4+a,lid(src[f],d)]+=float(c)*s
M=M.tocsr()
sp.save_npz('torC.npz',C);sp.save_npz('torD.npz',D);sp.save_npz('torM.npz',M)
res={}
for kind in ('c3','c2','c1','c0','i3'):
    k=int(kind[1])
    a=0; cand=[i for i in range(t.N) if t.jj[i,a]==k and (t.isint[i,a]==(kind[0]=='i'))]; l=lid(cand[0],a)
    c=np.zeros(n);c[l]=-1; T0=time.time()
    r=linprog(c,A_ub=sp.vstack([C,-C]),b_ub=np.ones(2*p),A_eq=sp.vstack([D,M]),b_eq=np.zeros(D.shape[0]+M.shape[0]),bounds=(None,None),method='highs-ipm')
    print(kind,"torus LP optimum",-r.fun,"time",round(time.time()-T0,1),flush=True)
    np.save(f'ext_{kind}.npy',np.append(r.x,l))
