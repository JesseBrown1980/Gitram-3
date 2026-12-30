import sys,time; sys.path.insert(0,"/home/claude/readers/r134/work")
from form import *
R_="/home/claude/readers/r134/"
T=Table(R_+"repo/tests/review134/table134.txt"); al=Allow(1/36,.125,.1,.97); rng=np.random.default_rng(5)
A=rng.normal(size=(N,3)); U=field(A,1/36*3)      # a larger field, so that terms are visible
mu=np.array([.3,-1.1,.7]); t=time.time(); X,info,pf=exact(U,T,al,mu); print("time exact",time.time()-t)
V=info["V'"]; h=info["h"]; hf=qexp(h/2); a=rng.normal(size=(N,3)); av=a.reshape(-1)
def var(s): return qm(qm(hf,qexp(s*a)),hf)
def fd2(f,e=1e-3): return (-f(2*e)+16*f(e)-30*f(0)+16*f(-e)-f(-2*e))/(12*e*e)
def fd1(f,e=1e-3): return (f(-2*e)-8*f(-e)+8*f(e)-f(2*e))/(12*e)
S=lambda s:1-plaq(var(s))[:,0]
idx=(3*RING[:,:,None]+np.arange(3)).reshape(P,12)
q2=np.einsum('pi,pij,pj->p',av[idx],info["S2"],av[idx]); print("D2S",abs(fd2(S)-q2).max(),abs(q2).max())
def hol(c):
    def f(s):
        Vv=var(s); r=[Vv[RING[:,0]],Vv[RING[:,1]],qc(Vv[RING[:,2]]),qc(Vv[RING[:,3]])]; L=[r[(c+k)%4] for k in range(4)]; return qm(qm(L[0],L[1]),qm(L[2],L[3]))
    return f
F2=sum(norm(fd1(hol(c)))**2 for c in range(4))/4; q1=np.einsum('pi,pij,pj->p',av[idx],info["Fs"],av[idx]); print("F2",abs(F2-q1).max(),abs(q1).max())
def pm(s):
    Vv=var(s); tot=np.zeros(4)
    for ls,sg,w,ar in W.pack:
        p=np.zeros((len(ls),4)); p[:,0]=1
        for i in range(ls.shape[1]): x=Vv[ls[:,i]]*np.where(sg[:,i:i+1]>0,np.ones(4),np.array([1,-1,-1,-1.])); p=qm(p,x)
        tot+=(w[:,None]*p).sum(0)
    return tot
print("V",abs(pm(0)-info["V"]).max(),"Z",abs(fd1(pm)-info["Z"]@av).max())
C=info["C"]; d2=fd2(pm); lhs=mu@qm(qc(C),d2)[1:]; print("mu.D2g",lhs,av@pf(mu)@av)
Zq=fd1(pm); con=qm(qc(C),Zq)[1:]; Z0,Zv=Zq[0],Zq[1:]; v=info["V"][1:]/info["V"][0]
print("mean row: |Im(C^-1 Z)| ->", con, " Z - v x Z - Z0 v", Zv-np.cross(v,Zv)-Z0*v)
# block frame directly from the unframed field with unframed velocities a_right at the end of the link
Vf,r,Q=frame(U); 
for c0 in ((0,0,0,0),(3,0,0,0)):
    M=base_means(U,c0); Qb=M/np.maximum(norm(M),1e-9)[:,None]; g=None; e=0
    for l,(x,ax) in enumerate(LINK):
        if CR[l] or cen(x)!=c0: continue
        i,j=XX[l],YY[l]; qe=qm(qm(Qb[i],U[l]),qc(Qb[j])); half=qe+np.array([1,0,0,0]); half/=norm(half)
        # window midpoint a -> right velocity in the window frame Ad(e^{-h/2}) a -> unframed Ad(Q_y^-1)
        ar=ad(qc(Q[j]))@ad(qc(hf[l]))@a[l]; b=ad(half)@ad(Qb[j])@ar
        b2=ad(info["R"][l])@a[l]; G0_=ad(qm(Q[SI[c0]],np.array([1,0,0,0.])))
        e=max(e,abs(G0_@b-b2).max())
    print("block velocity b_e, block",c0,"error up to one rotation",e)
