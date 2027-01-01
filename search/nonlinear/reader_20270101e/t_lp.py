# worst coarse field (one colour, linear) for one fine square or link: LP over coarse 1-forms A with |dA|<=1; then real SU(2) fields in that direction
import numpy as np, subprocess, sys, scipy.sparse as sp
from scipy.optimize import linprog
def coarse(M):
    bg=np.indices((M,)*4).reshape(4,-1).T; sb=np.array([M**3,M**2,M,1]); up=np.stack([((bg+np.eye(4,dtype=int)[a])%M)@sb for a in range(4)],1)
    pl=[(a,c) for a in range(4) for c in range(a+1,4)]; R,C,V=[],[],[]
    for b in range(M**4):
        for k,(a,c) in enumerate(pl):
            r=6*b+k; R+=[r]*4; C+=[4*b+a,4*up[b,a]+c,4*up[b,c]+a,4*b+c]; V+=[1,1,-1,-1]
    return sp.csr_matrix((V,(R,C)),shape=(6*M**4,4*M**4)),pl
def worst(M,kind):
    subprocess.run(["./resp",str(M),str(kind),f"w_{M}.bin"],stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL,check=True)
    L=3*M; w=np.fromfile(f"w_{M}.bin").reshape(L,L,L,L,4); d,pl=coarse(M); g=np.zeros((M**4,6))
    sh=lambda f,a:np.roll(f,-1,a)
    for k,(a,c) in enumerate(pl):
        cu=w[...,a]+sh(w[...,c],a)-sh(w[...,a],c)-w[...,c]; f=np.moveaxis(cu,(a,c),(0,1))[2::3,2::3]  # M,M,L,L
        f=f.reshape(M,M,M,3,M,3).sum((3,5)); g[:,k]=np.moveaxis(f,(0,1),(a,c)).reshape(-1)
    g=-g.reshape(-1); m=M//2; own=6*(((m*M+m)*M+m)*M+m)
    if kind>=14: g[own]+=1          # Db+F on a corner square
    r=linprog(-(d.T@g),A_ub=sp.vstack([d,-d]),b_ub=np.ones(2*d.shape[0]),bounds=(None,None),method="highs")
    return r.x,-r.fun,np.abs(g).sum(),(d@r.x)
if __name__=="__main__":
    names="i0 i1 i2 i3 c0 c1 c2 c3 s0 s1 s2 f0 f1 f2 k0 k1 k2".split()
    for M in map(int,sys.argv[1].split(",")):
        for k in range(17):
            A,v,tot,F=worst(M,k); print(M,names[k],"attained in the linear theory %.4f   sum without Bianchi %.4f"%(v,tot),flush=True); np.save(f"A_{M}_{k}.npy",A)
