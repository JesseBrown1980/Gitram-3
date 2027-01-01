import numpy as np, itertools as it
from math import pi
import flat as F
G=np.load('G.npy'); LK=[(tuple(int(t) for t in l[:4]),int(l[4])) for l in np.load('Glinks.npy')]
cr=np.array([l[1]==0 and l[0][0]==1 for l in LK]); Dg=np.where(cr,.025,.055); GD=G-np.diag(Dg)
print("lowest G-D",np.linalg.eigvalsh(GD)[0])
iv=np.linalg.inv(GD); kv=np.diag(iv)
def turn(l,a):
    s=lambda k:a if k==0 else(0 if k==a else k); x,b=l; return tuple(x[s(k)] for k in range(4)),s(b)
def emb(k,a):
    """459x324: window vector (direction a, source block 0) from the field at momentum k"""
    E=np.zeros((459,324),complex)
    for i,l in enumerate(LK):
        y,b=turn(l,a); E[i,F.IDX[(F.fold(y),b)]]+=np.exp(1j*np.dot(k,F.coarse(y)))
    return E
cor=np.array([(x[a]==1)and(x[b]==1) for x,a,b in F.sq])
def parts(k):
    C,M=F.sym(k); Ws=sum(emb(k,a).conj().T@GD@emb(k,a) for a in range(4)); Wg=sum(emb(k,a).conj().T@G@emb(k,a) for a in range(4))
    Cc=C[cor]; return C,M,Ws,Wg,Cc.conj().T@Cc
# 1. (2) at the flat field: D^2F - sum of windows - all corners >= 0 on the slice
ks=[np.array(k)*pi/2 for k in it.product((0,1,2),repeat=4) if list(k)==sorted(k)]
low=9
for k in ks:
    C,M,Ws,Wg,Q=parts(k); L=F.lift(k)[2]@F.E; q,_=np.linalg.qr(L)
    H=q.conj().T@(C.conj().T@C-Wg-Q)@q; low=min(low,np.linalg.eigvalsh((H+H.conj().T)/2)[0])
print("flat field, lowest eigenvalue of T - windows - all corner squares on the slice:",low)
# 2. separated sets against all blocks, form sum(G-D)+corners (floors left out): share of 1/sum(1/k) or k used
def form(k):
    C,M,Ws,Wg,Q=parts(k); return Ws+Q
kk=[np.array(k)*pi/2 for k in it.product(range(4),repeat=4)]
import random
random.seed(1); sel=[np.zeros(4),np.array([pi,0,0,0]),np.array([pi/2]*4)]+random.sample(kk,12)
P=np.array([pi]*4)
best={}
where={l:i for i,l in enumerate(LK)}
for k in sel:
    a,b=np.linalg.inv(form(k)),np.linalg.inv(form(k+P))
    for l,i in F.IDX.items():
        if F.inter[i]:
            s=0
            for d in range(4):
                for side in(0,1):
                    y,c=turn(l,d); y=list(y); y[0]+=3*side; s+=1/kv[where[tuple(y),c]]
            sep=(a[i,i]+b[i,i]).real/2*s; al=a[i,i].real*s
            best['sep']=max(best.get('sep',0),sep); best['all']=max(best.get('all',0),al,b[i,i].real*s)
print("one internal link in every second block (separated): largest share of the constant used %.4f; the same link in every block: %.4f"%(best['sep'],best['all']))
