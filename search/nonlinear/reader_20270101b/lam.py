# own construction of Q and lambda (floating point). Written before opening the draft's programs.
import numpy as np, itertools as it, sys
from math import sinh,sin,factorial
mu=float(sys.argv[1]) if len(sys.argv)>1 else 0.01
AX=range(4)
BL=list(it.product((-1,0,1),repeat=4))
IDX={}
for x in BL:
    for a in AX:
        IDX[(x,a)]=len(IDX)      # link from x in direction a, fundamental block; crossing if x[a]==1
assert len(IDX)==324
def fold(x): return tuple((t+1)%3-1 for t in x)
def mv(x,a,k=1): y=list(x); y[a]+=k; return tuple(y)
inter=np.array([x[a]<1 for (x,a) in IDX])
B=1/360; D=1.01*B
e=1057/54*D*D; xx=1-e; q=2*e/(2*xx-e); Lam=2*e+(1-xx+e)*q+q*q/2
nu2=5321/81; R=1/820; r=4*R
Y=0
for _ in range(200):
    X=R+Y; al=1-Lam-635/81*X; Y=nu2*R*R/(2*al)
thc=B+r+2*X*X+4*Y; thf=B+r+2*X*X+5*D*Y
print("Lam",Lam,"1/(1-Lam)",1/(1-Lam),"X",X,"alpha",al,"thc",thc,"thf",thf)
# paths for face in direction a: words in canonical axis 0, then permuted
def words(a0):
    out=[]
    per=[a0]+[a for a in AX if a!=a0]
    e0=per[0]
    for z in it.product((-1,0,1),repeat=4):
        nz=[a for a in AX if z[a]]
        orders=list(it.permutations(nz))
        for le in orders:
            for ri in orders:
                x=(0,0,0,0);w=[]
                for a,s in [(a,z[a]) for a in le]+[(e0,1)]*3+[(a,-z[a]) for a in reversed(ri)]:
                    y=mv(x,a,s); l=(min(x,y),a)
                    if w and w[-1]==(l,-s): w.pop()
                    else: w.append((l,s))
                    x=y
                assert x==mv((0,0,0,0),e0,3)
                out.append((1/(81*len(orders)**2),[l for l,s in w]))
    return out
def iscr(l,a): return l[1]==a and l[0][a]==1
Lrow={}   # Lrow[(a)] : common part c_f + y'_f of crossing links of face a, folded
W={}; cfrow={}; stats={}
for a in AX:
    ws=words(a)
    m=np.zeros(324); n=np.zeros(324); ncr=np.zeros(324); mcr=np.zeros(324); mint2=0; md={}
    for w,p in ws:
        for l in p:
            i=IDX[(fold(l[0]),l[1])]
            if iscr(l,a): ncr[i]+=w*len(p); mcr[i]+=w
            else:
                m[i]+=w; n[i]+=w*len(p); md[l]=md.get(l,0)+w
    c=m/(1-Lam)
    y=(X/al)*(n+ncr+ncr.sum()*c)
    cfrow[a]=c; Lrow[a]=c+y
    M=np.zeros((324,324))
    # group by set of links
    acc={}
    for w,p in ws:
        k=tuple(sorted(p)); acc[k]=acc.get(k,0)+w
    for p,w in acc.items():
        v=np.zeros(324)
        for l in p:
            i=IDX[(fold(l[0]),l[1])]
            v[i]+=1
            if iscr(l,a): v+=Lrow[a]
        M+=w*np.outer(v,v)
    W[a]=M
    stats[a]=(m.sum(),sum(t*t for t in md.values()),sum(t*t for l,t in md.items() if max(l[0][a],0)<=1 and l[0][a]<2), mcr.max(),ncr.sum())
print("sum m_int, sum m^2 both blocks, one block, m_cr, sum n_cr", stats[0])
def L(l):
    x,a=l
    i=IDX[(fold(x),a)]
    v=np.zeros(324); v[i]=1
    if fold(x)[a]==1: v=v+Lrow[a]
    return v
C=np.zeros((324,324)); F=np.zeros((324,324)); nc=nf=ni=0
C1=np.zeros((324,324)); 
for x in BL:
    for a in AX:
        for b in range(a+1,4):
            ls=[(x,a),(mv(x,a),b),(mv(x,b),a),(x,b)]
            k=(x[a]==1)+(x[b]==1)
            v=sum(L(l) for l in ls)
            if k==2:
                nc+=1; C+=np.outer(v,v); C1+=np.outer(v,v)
                for l in ls: C+=sin(thc)/al*W[l[1]]
            elif k==1:
                nf+=1; f=a if x[a]==1 else b
                F+=np.outer(v,v)+2*sin(thf)/al*W[f]
            else: ni+=1
print("corners, face squares, inside per block",nc,nf,ni)
beta=9**7
# |V_f| lower bound: 1-2e at angle of table 1/72 (coarse) 
d=1/72; e2=1057/54*(1.01*1.01*d)**2; r0=1-2*e2
ia=1/al
coef=3*(ia*(1+ia)+ia*ia)+3*((1+ia)/r0+1/r0**2)
G=np.zeros((324,324))
for a in AX:
    G+=coef*W[a]
    for x in BL:
        if x[a]==1:
            v=L((x,a)); G+=np.outer(v,v)+X*ia*W[a]
phi=np.where(inter,0.38,0.023*(1-Lam)**2)
print("phi_f",0.023*(1-Lam)**2)
Q=2*sinh(mu)**2*C+2*sinh(mu/2)**2*(F+G/beta)
s=1/np.sqrt(phi)
def lam(Q): return np.linalg.eigvalsh(s[:,None]*Q*s[None,:])[-1]
print("lambda",lam(Q),"corners only",lam(2*sinh(mu)**2*C),"corner first part only",lam(2*sinh(mu)**2*C1),"faces",lam(2*sinh(mu/2)**2*F),"density",lam(2*sinh(mu/2)**2*G/beta))
# norms for one link
mm=stats[0][1]
print("one link inside",1/0.38,"between",1/(0.023*(1-Lam)**2)+mm/(1-Lam)**2/0.38, "c_fB", (stats[0][2]/0.09)**.5/(1-Lam), (mm/2/0.09)**.5/(1-Lam))
np.save('Q.npy',Q)
