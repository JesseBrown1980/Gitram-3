# own first-order forms A^p, Z^p; checks S^p +- iA^p >= 0, S^M +- i mu M >= 0, both spin sectors of T^p, and A^p against the exact form X
import sys,time; sys.path.insert(0,"/home/claude/readers/r134/work")
from form import *
import scipy.linalg as sl
R_="/home/claude/readers/r134/"; which=sys.argv[1]
cfg={"134":(1/36,.1,.97,R_+"repo/tests/review134/table134.txt"),"133":(1/34,.01,1.13,R_+"repo/tests/review133/table133.txt"),"33":(1/33,.01,1.13,R_+"bound/t33.txt")}[which]
T=Table(cfg[3]); mb=None
if which=="33":
    D=1.01/33; e=1057/54*D*D; q=2*e/(2-3*e); mb=(54+99*D+24*D*D)/33/(1-2*e-2*e*q-q*q/2)
al=Allow(cfg[0],float(T.r),cfg[1],cfg[2],mb); G=buildG(T,al)
def Aform(p):
    """A with F.sum A_ij a_i x a_j"""
    M=np.zeros((N,N)); s=S_[:,p]
    for q in range(P):
        if T.sq[q]==0: continue
        R=RING[q]; eta=SG*s[R]
        if not eta.any(): continue
        for i in range(4):
            g=eta[(i-1)%4]-eta[(i+1)%4]
            if g:
                for j in range(4): M[R[i],R[j]]+=al.f*T.sq[q]*SG[i]*SG[j]*g
    R=RING[p]
    for i in range(4): j=(i+1)%4; M[R[i],R[j]]+=T.sq[p]*SG[i]*SG[j]
    M+=2*np.outer(al.shift@s,T.y[0])
    M+=2*al.T[:,p][:,None]*(T.de+T.q)
    return (M-M.T)/2
AP=[Aform(p) for p in range(P)]
# comparison with the exact form at small angle: X(eps)-X(0) = sum_p F_p . A^p + O(eps^2)
rng=np.random.default_rng(3); A=rng.normal(size=(N,3)); eps=1e-5
class Z0: pass
al0=Allow(1e-9,float(T.r),cfg[1],cfg[2]); 
U=field(A,eps); X1,info,_=exact(U,T,al0); X2,info2,_=exact(qc(U),T,al0); F=Fvec(info["V'"]); D=(X1-X2)/2
E=np.zeros((3*N,3*N)); eye=[skew(np.eye(3)[k]).T for k in range(3)]      # F.(x cross y) = x^T skew(F)^T y
for k in range(3): E+=np.kron(sum(F[p,k]*AP[p] for p in range(P)),eye[k])
# the exact form keeps cos-terms of size 1-r, the linear form uses f = 1-r-delta^2/2: rescale that part
print("first order: size",abs(E).max()/eps,"difference",abs(D-E).max()/eps)
ok=True
for k,(r,im,st) in enumerate(T.orb):
    ev=np.linalg.eigvalsh(T.Sp[k]+1j*AP[r])[0]; print("class",k,"min eig S+iA %.3e"%ev,flush=True); ok&=ev>0
M=np.zeros((N,N))
for ls,sg,w,ar in W.pack:
    n=ls.shape[1]
    for i in range(n):
        for j in range(i+1,n): np.add.at(M,(ls[:,i],ls[:,j]),w*sg[:,i]*sg[:,j]); np.add.at(M,(ls[:,j],ls[:,i]),-w*sg[:,i]*sg[:,j])
print("multiplier min eig",np.linalg.eigvalsh(T.SM+1j*al.mu*M)[0])
def Qform(hs,q):
    """<q, second variation of the path mean> with link logs hs, as a 3N x 3N symmetric matrix"""
    Y=np.zeros(9*N*N)
    for ls,sg,w,ar in W.pack:
        n=ls.shape[1]; pre=np.zeros((len(ls),4)); pre[:,0]=1; ads=[]; keep=(hs[ls]!=0).any((1,2))
        ls,sg,w,pre=ls[keep],sg[keep],w[keep],pre[keep]
        if not len(ls): continue
        for i in range(n):
            lh=qexp(hs[ls[:,i]]*np.where(sg[:,i:i+1]>0,1,-1)/2); mid=qm(pre,lh); ads.append(ad(mid)*sg[:,i][:,None,None]); pre=qm(mid,lh)
        q1=qm(np.broadcast_to(q,pre.shape),qc(pre)); K=skew(q1[:,1:]).transpose(0,2,1)
        for i in range(n):
            for j in range(i,n):
                B=-q1[:,0][:,None,None]*np.eye(3) if i==j else 2*np.einsum('pab,pbc,pad->pdc',K,ads[j],ads[i])-2*q1[:,0][:,None,None]*np.einsum('pab,pac->pbc',ads[i],ads[j])
                kk=((3*ls[:,i][:,None,None]+np.arange(3)[None,:,None])*3*N+3*ls[:,j][:,None,None]+np.arange(3)[None,None,:])
                Y+=np.bincount(kk.ravel(),(B*w[:,None,None]).ravel(),9*N*N)
    Y=Y.reshape(3*N,3*N); return .5*(Y+Y.T)
for k,(r,im,st) in enumerate(T.orb):
    t=time.time(); e=1e-3; hs=np.zeros((N,3)); hs[:,2]=S_[:,r]; H=[]
    for q in (np.array([1.,0,0,0]),np.array([0,1.,0,0]),np.array([0,0,0,1.])):
        D=(Qform(e*hs,q)-Qform(-e*hs,q))/(2*e)
        if q[3]: D+=(al.mean@S_[:,r])*np.kron(al.sq,np.eye(3))      # B0 sum m_l h_l, along h = e_3
        H.append(D*al.mu*al.d)
    big=np.kron(np.eye(2),np.kron(T.Tp[k],np.eye(3)))+np.kron(np.array([[1,0],[0,-1]]),H[2])+np.kron(np.array([[0,-1j],[1j,0]]),H[0])+np.kron(np.array([[0,1],[1,0]]),H[1])
    try: sl.cholesky(big,lower=True,overwrite_a=True,check_finite=False); res="positive"
    except sl.LinAlgError as er: res="NOT POSITIVE"; ok=False
    print("pair class",k,res,"%.0fs"%(time.time()-t),flush=True)
print("all splittings hold:",ok)
