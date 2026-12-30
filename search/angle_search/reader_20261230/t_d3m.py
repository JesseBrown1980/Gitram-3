# numerical test of the old multiplier bound: Y.A Y >= 1 - 7225 d^2/72 for the face lift through the tree (transverse first, normal last), and the 54 inner squares against 72 d^2
import sys,time; sys.path.insert(0,"/home/claude/readers/r134/work")
from win import *
z_=np.load("/home/claude/readers/r134/work/strips.npz"); S_=z_["s"]; d=1/float(sys.argv[1]); rng=np.random.default_rng(1)
CURL=np.zeros((P,N)); 
for p in range(P): CURL[p,RING[p]]+=SG
PINV=np.linalg.pinv(CURL.T@CURL)
def lmo(g,it=250,rho=.3):
    g=g/(abs(g).max()+1e-300); Z=np.zeros((P,3)); u=np.zeros((P,3))
    for _ in range(it):
        A=PINV@(g/rho+CURL.T@(Z-u)); c=CURL@A; z=c+u; Z=z/np.maximum(1,norm(z))[:,None]; u=u+c-Z
    return A
def run(U):
    V,_,_=frame(U); T={}
    for t in product((-1,0,1),repeat=3):
        x=(2,)+t; q=np.array([1.,0,0,0])
        for a in (1,2,3):
            if x[a]: y=add(x,a,-x[a]); q=qm(q,V[LI[y,a]] if x[a]<0 and False else (qc(V[LI[y,a]]) if x[a]>0 else V[LI[x,a]])); x=y
        q=qm(q,V[LI[x,0]]); T[t]=q
    TM=np.array([T.get(LINK[l][0][1:],np.zeros(4)) if CR[l] else np.zeros(4) for l in range(N)])
    Vm=np.zeros(4); B=np.zeros((4,3)); I=np.eye(3)
    for ls,sg,w,ar in W.pack:
        n=ls.shape[1]; k=np.argmax(CR[ls],1); p=np.tile([1.,0,0,0],(len(ls),1)); s=p.copy()
        for i in range(n):
            u=V[ls[:,i]]*np.where(sg[:,i:i+1]>0,np.ones(4),np.array([1,-1,-1,-1.])); p=qm(p,u); s=np.where((i>k)[:,None],qm(s,u),s)
        t=TM[ls[np.arange(len(ls)),k]]; O=np.einsum('pab->pab',ad(qm(qc(s),t))); Vm+=(w[:,None]*p).sum(0)
        for j in range(3): x=np.c_[np.zeros(len(ls)),O[:,:,j]]; B[:,j]+=(w[:,None]*qm(p,x)).sum(0)
    C=Vm/norm(Vm); A=np.array([qm(qc(C),B[:,j])[1:] for j in range(3)]).T
    lo=np.linalg.eigvalsh((A+A.T)/2)[0]; inv=np.linalg.norm(np.linalg.inv(A),2)
    # inner squares
    e=1e-5; tot=np.zeros((54,3)); m=0
    a=np.zeros((N,3,3))
    for l in range(N):
        if CR[l]: a[l]=ad(TM[l])
    for j in range(3):
        f=lambda t:-plaq(qm(V,qexp(t*a[:,:,j])))[:,0]; g=(f(e)-f(-e))/(2*e); r=[q for q in range(P) if CR[RING[q]].sum()==2]; tot[:,j]=g[r]
    return lo,inv,norm(tot).sum(),V
pts=np.array([x for x,a in LINK],float); ax=np.array([a for x,a in LINK]); best=[9,0,0]; t0=time.time(); n=0
while time.time()-t0<float(sys.argv[2]):
    n+=1
    if n%3==0: A=rng.normal(size=(N,3))
    elif n%3==1: FF=rng.normal(size=(4,4,3)); FF-=FF.transpose(1,0,2); A=np.einsum('lb,lbk->lk',pts-np.array([1.5,0,0,0]),FF[:,ax].transpose(1,0,2))/2
    else: A=lmo(CURL.T@rng.normal(size=(P,3)))
    lo,inv,sq,V=run(field(A,d)); best=[min(best[0],lo),max(best[1],inv),max(best[2],sq)]
print("angle",sys.argv[1],"fields",n,"min Y.AY %.6f bound %.6f | max |A^-1| %.6f bound %.6f | inner squares %.6f against 72 d^2 = %.6f"%(best[0],1-7225*d*d/72,best[1],1/(1-7225*d*d/72),best[2],72*d*d))
