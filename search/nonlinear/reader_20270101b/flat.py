# flat field: T = curl^T curl on E in group coordinates, weighted form (6), covariance decay. floating point, own code
import numpy as np, itertools as it
from math import *
AX=range(4)
BL=list(it.product((-1,0,1),repeat=4)); S={x:i for i,x in enumerate(BL)}
IDX={(x,a):81*a+i for a in AX for i,x in enumerate(BL)}
def fold(x): return tuple((t+1)%3-1 for t in x)
def coarse(x): return np.array([(t+1)//3 for t in x])
def mv(x,a,k=1): y=list(x); y[a]+=k; return tuple(y)
inter=np.zeros(324,bool); grp=np.zeros(324,int); pos=np.zeros((5,4))
for (x,a),i in IDX.items():
    inter[i]=x[a]<1; grp[i]=0 if x[a]<1 else 1+a
for a in AX: pos[1+a,a]=0.5
# means m: for face a between block 0 and block e_a: internal links with signs: flat Dg: sum_P w sum sign*w_l
def words(a0):
    out={}
    for z in it.product((-1,0,1),repeat=4):
        nz=[a for a in AX if z[a]]; orders=list(it.permutations(nz)); W=1/(81*len(orders)**2)
        for le in orders:
            for ri in orders:
                x=(0,0,0,0)
                for a,s in [(a,z[a]) for a in le]+[(a0,1)]*3+[(a,-z[a]) for a in reversed(ri)]:
                    y=mv(x,a,s); l=(min(x,y),a); out[l]=out.get(l,0)+s*W; x=y
    return {l:v for l,v in out.items() if abs(v)>1e-15}
G=[words(a) for a in AX]
sq=[(x,a,b) for x in BL for a in AX for b in range(a+1,4)]
def sym(k):
    """k complex coarse momentum (4): curl matrix C(k) (486x324), mean matrix, all with field w_l(X)=exp(i k.X) w_l"""
    ph=lambda X: np.exp(1j*np.dot(k,X))
    C=np.zeros((486,324),complex); M=np.zeros((4,324),complex)
    for r,(x,a,b) in enumerate(sq):
        for l,s in (((x,a),1),((mv(x,a),b),1),((mv(x,b),a),-1),((x,b),-1)):
            C[r,IDX[(fold(l[0]),l[1])]]+=s*ph(coarse(l[0]))
    for a in AX:
        for (y,b),v in G[a].items(): M[a,IDX[(fold(y),b)]]+=v*ph(coarse(y))
    return C,M
# block divergence on 80 sites
Div=np.zeros((80,324)); sites=[x for x in BL if any(x)]; at={x:i for i,x in enumerate(sites)}
for (x,a),i in IDX.items():
    if x[a]<1:
        if x in at: Div[at[x],i]-=1
        y=mv(x,a)
        if y in at: Div[at[y],i]+=1
def null(A):
    u,s,v=np.linalg.svd(A); r=(s>1e-10).sum(); return v[r:].T
ZB=null(Div[:, :]) ; 
# restrict ZB to internal links
DI=Div[:,inter]; zb=null(DI); ZBfull=np.zeros((324,zb.shape[1])); ZBfull[inter]=zb
XF=[]
for a in AX:
    I=np.where(grp==1+a)[0]; n=null(np.ones((1,27))); f=np.zeros((324,26)); f[I]=n; XF.append(f)
E=np.hstack([ZBfull]+XF); eg=np.array([0]*zb.shape[1]+sum([[1+a]*26 for a in AX],[]))
print("dim E per block/colour",E.shape[1])
phi=np.where(eg==0,0.38,0.022985)
def lift(k):
    """E->Z at momentum k: w = eta - tau_f (Mint eta)"""
    C,M=sym(k); L=np.eye(324,dtype=complex)
    for a in AX:
        I=np.where(grp==1+a)[0]; row=M[a].copy(); row[~inter]=0
        L[I]-=row[None,:]
    return C,M,L
def T(k):
    """bilinear: T(k) = (C L E)(-k)^T (C L E)(k); for complex k this is the weighted form"""
    C,M,L=lift(k); A=C@L@E
    C2,M2,L2=lift(-np.array(k)); Ab=C2@L2@E
    assert abs(M@L@E).max()<1e-12
    return Ab.T@A
if __name__=="__main__":
    lo=9;loss=0; rng=np.random.default_rng(1)
    ks=[np.array(k)*pi/2 for k in it.product((0,1,2),repeat=4) if list(k[1:])==sorted(k[1:])]
    si=1/np.sqrt(phi)
    pg=pos[eg]
    zlow=9
    for k in ks:
        T0=T(k); H0=si[:,None]*T0*si[None,:]; zlow=min(zlow,np.linalg.eigvalsh((H0+H0.conj().T)/2)[0])
        for mu in (0.01,):
          for d in ([1,0,0,0],[1,1,0,0],[1,1,1,1],[0,1,0,0]):
            # weight e^{mu d.x}: block phases via k -> k - i mu d, plus within-cell positions
            kk=k-1j*mu*np.array(d); w=np.exp(mu*pg@np.array(d))
            # T[e^phi eta, e^-phi eta] : left conj eta with e^{-phi}? take bilinear with both signs, symmetrised
            Tm=T(kk); Tm=(1/w)[:,None]*Tm*w[None,:]
            H=si[:,None]*Tm*si[None,:]; H=(H+H.conj().T)/2
            lo=min(lo,np.linalg.eigvalsh(H)[0]); loss=max(loss,np.linalg.eigvalsh((H0+H0.conj().T)/2-H)[-1])
    print("lowest of T relative to Phi",zlow,"weighted",lo,"largest loss",loss,"momenta",len(ks))
    # covariance at the flat field, torus of side 8, position space along axis 0
    n=8; cov={d:np.zeros((324,324),complex) for d in range(5)}
    import sys
    cnt=0
    from functools import lru_cache
    # use symmetry k->-k only; 8^4 momenta too many: use side 6 in axis 0 and 4 in the others
    n0=10;n1=4
    for k0 in range(n0):
        for kr in it.product(range(n1),repeat=3):
            if list(kr)!=sorted(kr): continue
            mult=len(set(it.permutations(kr)))
            k=np.array([2*pi*k0/n0]+[2*pi*t/n1 for t in kr])
            # symmetrise transverse directions only approximately: use mult weights, then max of entries of symmetrised is <= max; so do all
            for kp in set(it.permutations(kr)):
                k=np.array([2*pi*k0/n0]+[2*pi*t/n1 for t in kp])
                C,M,L=lift(k); A=C@L@E; t=A.conj().T@A; inv=np.linalg.inv(t); w=L@E
                g=w@inv@w.conj().T
                for d in cov: cov[d]+=g*np.exp(1j*k[0]*d)/(n0*n1**3)
    print("largest covariance entries at distance d along axis 0:",[float(abs(cov[d]).max()) for d in cov])
