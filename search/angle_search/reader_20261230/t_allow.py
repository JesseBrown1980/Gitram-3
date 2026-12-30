# compare every allowance with the exact quantity, and the exact window form with G; random, structured and adversarial fields with largest angle exactly delta
import sys,time; sys.path.insert(0,"/home/claude/readers/r134/work")
from form import *
import scipy.linalg as sl
R_="/home/claude/readers/r134/"; which=sys.argv[1]; seed=int(sys.argv[2]); limit=float(sys.argv[3])
cfg={"134":(1/36,.1,.97,R_+"repo/tests/review134/table134.txt"),"133":(1/34,.01,1.13,R_+"repo/tests/review133/table133.txt"),"33":(1/33,.01,1.13,R_+"bound/t33.txt")}[which]
T=Table(cfg[3]); mb=None
if which=="33":
    D=1.01/33; e=1057/54*D*D; q=2*e/(2-3*e); mb=(54+99*D+24*D*D)/33/(1-2*e-2*e*q-q*q/2)
al=Allow(cfg[0],float(T.r),cfg[1],cfg[2],mb); G=buildG(T,al); G3=np.kron(G,np.eye(3)); d=al.d; rng=np.random.default_rng(seed)
CURL=np.zeros((P,N))
for p in range(P): CURL[p,RING[p]]+=SG
PINV=np.linalg.pinv(CURL.T@CURL)
def lmo(g,it=400,rho=None):
    """maximise g.A with |(curl A)_p| <= 1 (ADMM)"""
    g=g/ (abs(g).max()+1e-300); Z=np.zeros((P,3)); u=np.zeros((P,3)); rho=.3
    for _ in range(it):
        A=PINV@(g/rho+CURL.T@(Z-u)); c=CURL@A; z=c+u; Z=z/np.maximum(1,norm(z))[:,None]; u=u+c-Z
    return A
M0=np.zeros((N,N))
for ls,sg,w,ar in W.pack:
    n=ls.shape[1]
    for i in range(n):
        for j in range(i+1,n): np.add.at(M0,(ls[:,i],ls[:,j]),w*sg[:,i]*sg[:,j]); np.add.at(M0,(ls[:,j],ls[:,i]),-w*sg[:,i]*sg[:,j])
qq,tt=al.quart(T.amp); amp3=np.repeat(T.amp,3)
errdiag=np.repeat(al.mu*(.5*al.D**2*qq+tt)/T.amp,3); errlow=np.kron(al.mu*(2942/81*al.D**2+al.loose)*al.sq,np.eye(3))
rec={}
def note(k,x): 
    x=float(x); 
    if x>rec.get(k,(-9,))[0]: rec[k]=(x,label)
def opn(M): return np.linalg.norm(M,ord=2,axis=(-2,-1))
def check(U,mu,full=True):
    X,info,pf=exact(U,T,al); V=info["V'"]; h=info["h"]; F=Fvec(V); pos=dev>0
    note("|h|/(d Delta)",(norm(h)[pos]/(dev[pos]*al.D)).max()); note("|F|/delta",norm(F).max()/d)
    pe=al.E>0; note("strips E",(norm(h-S_@F)[pe]/al.E[pe]).max())
    note("1-r_v <= k",((1-info["r"])).max()/(1-124/125))
    # corners: loop read at the corner after link i
    ring=[V[RING[:,0]],V[RING[:,1]],qc(V[RING[:,2]]),qc(V[RING[:,3]])]
    for i in range(4):
        L=[ring[(i+1+k)%4] for k in range(4)]; lp=qm(qm(L[0],L[1]),qm(L[2],L[3])); f=al.phi[:,i]>0; er=norm(lp[:,1:]-F)
        note("corner",(er[f]/(d*al.D*al.phi[f,i])).max()); assert er[~f].max(initial=0)<1e-12
    # site strips
    Nv,S=info["N"],info["S"]; g=CS>0; note("site strips",(norm(Nv[:,1:]-TH@F)[g]/(CS[g]*d*al.D)).max()); g=al.sig>0; note("sigma_v",(norm(S[:,1:])[g]/al.sig[g]).max())
    g=al.short>0; note("1-|N_v|",((1-norm(Nv))[g]/al.short[g]).max())
    Ad=ad(info["R"]); rot=skew(al.T@F); g=al.ee>0; note("block rotation ee",(opn(Ad-np.eye(3)-rot)[g]/al.ee[g]).max()); note("block size ze",(opn(Ad-np.eye(3))[g]/al.ze[g]).max())
    # curl
    half=qexp(h/2); hv=[half[RING[:,0]],half[RING[:,1]],qc(half[RING[:,2]]),qc(half[RING[:,3]])]
    ring=[V[RING[:,0]],V[RING[:,1]],qc(V[RING[:,2]]),qc(V[RING[:,3]])]; hF=S_@F; ts={}
    acc=[np.zeros((P,3,3)) for _ in range(4)]
    for c in range(4):
        o=[(c+k)%4 for k in range(4)]; L=[ring[k] for k in o]; H=[hv[k] for k in o]
        for k,t in zip(o,(ad(qc(qm(H[0],L[1]))),ad(qc(H[1])),ad(H[2]),ad(qm(L[2],H[3])))): acc[k]+=t/4; ts[c,k]=t
    for i in range(4):
        a,b=(i-1)%4,(i+1)%4; lin=.5*skew(SG[a]*hF[RING[:,a]]-SG[b]*hF[RING[:,b]])
        note("curl c_i",(opn(acc[i]-np.eye(3)-lin)/np.maximum(al.ci[:,i],1e-300))[al.ci[:,i]>0].max())
    # pair term: average over cuts of 2 Phi_c . sum_{i<j} v_i x v_j as bilinear forms
    PB={}
    for c in range(4):
        o=[(c+k)%4 for k in range(4)]; L=[ring[k] for k in o]; lp=qm(qm(L[2],L[3]),qm(L[0],L[1])); K=skew(lp[:,1:]).transpose(0,2,1)
        for x in range(4):
            for y in range(x+1,4):
                i,j=o[x],o[y]; B=.5*np.einsum('pai,pab,pbj->pij',ts[c,i],K,ts[c,j]); s=SG[i]*SG[j]
                if i<j: PB[i,j]=PB.get((i,j),0)+s*B
                else: PB[j,i]=PB.get((j,i),0)+s*B.transpose(0,2,1)
    KF=skew(F).transpose(0,2,1)
    for i in range(4):
        j=(i+1)%4; s=SG[i]*SG[j]
        B=PB[i,j]-s*KF if i<j else PB[j,i]-s*KF.transpose(0,2,1)
        note("pair neighbours",(opn(B)/al.pc[:,i]).max())
    note("pair opposite",max((opn(PB[0,2])/(2*d*d)).max(),(opn(PB[1,3])/(2*d*d)).max()))
    # mean row
    Z=info["Z"]; Zb=Z[1:].reshape(3,N,3).transpose(1,0,2)-al.mean[:,None,None]*np.eye(3); lin=skew(al.shift@hF); g=al.a_lin>0
    note("mean row, vector part",(opn(Zb-lin)[g]/al.a_lin[g]).max()); z0=norm(Z[0].reshape(N,3)); g=al.z0>0; note("mean row, scalar part Z0",(z0[g]/al.z0[g]).max()); note("|v|",norm(info["v"])/al.v)
    R0=info["R0"].reshape(3,N,3).transpose(1,0,2)-al.mean[:,None,None]*np.eye(3); g=al.a_mean>0; note("mean row, all",(opn(R0-lin)[g]/al.a_mean[g]).max())
    # window
    PF=[pf(np.eye(3)[k]) for k in range(3)]
    for tries in range(3):
        XX_=X-sum(mu[k]*PF[k] for k in range(3)); ev,vec=sl.eigh(XX_-G3,subset_by_index=[0,0],driver="evr"); x=vec[:,0]
        g=np.array([x@PF[k]@x for k in range(3)]); new=al.mu*g/norm(g)
        if norm(new-mu)<1e-6*al.mu: break
        mu=new
    note("MINUS smallest eigenvalue of X-G",-ev[0]); ev2,vec2=sl.eigh(XX_,subset_by_index=[0,0],driver="evr"); note("MINUS smallest eigenvalue of X",-ev2[0])
    if full and n%3==0:
        PFm=sum(mu[k]*PF[k] for k in range(3)); q=qm(info["C"],np.r_[0,mu]); flat=np.kron(M0,skew(q[1:]).T); e=1e-3
        lin=(Qform(e*hF,q)-Qform(-e*hF,q))/(2*e)+(q[1:]@(al.mean@hF))*np.kron(al.sq,np.eye(3)); err=PFm-flat-lin; allowed=np.diag(errdiag)+errlow; sup=np.arange(3*N)
        w_=sl.eigh(err[np.ix_(sup,sup)],allowed[np.ix_(sup,sup)],eigvals_only=True); note("multiplier, second order together",max(-w_[0],w_[-1]))
    return ev[0],ev2[0],x,vec2[:,0],mu,info,PF,F
def paircheck(mu,info,PF,F):
    """multiplier: exact pairing against flat + first order, error form of the note"""
    PFm=sum(mu[k]*PF[k] for k in range(3)); q=qm(info["C"],np.r_[0,mu]); flat=np.kron(M0,skew(q[1:]).T)
    return PFm,flat
def grad(x):
    """gradient of x^T X x to first order in the plaquette vectors"""
    v=x.reshape(N,3); g=np.zeros((P,3))
    # numerical: use the exact first-order forms A^p
    for p in range(P):
        M=AP[p]; g[p]=np.cross(v,M@v).sum(0)
    return g
exec(open(R_+"work/aform.py").read())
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
t0=time.time(); n=0; worst=9
while time.time()-t0<limit:
    n+=1; kind=("noise","constant","turning","aligned")[n%4]; label=kind
    pts=np.array([x for x,a in LINK],float); ax=np.array([a for x,a in LINK])
    if kind=="noise": A=rng.normal(size=(N,3))
    elif kind in("constant","turning"):
        FF=rng.normal(size=(4,4,3)); FF-=FF.transpose(1,0,2); A=np.einsum('lb,lbk->lk',pts-np.array([1.5,0,0,0]),FF[:,ax].transpose(1,0,2))/2
        if kind=="turning": A*=np.cos(pts@rng.normal(size=4)+rng.uniform(0,6))[:,None]
    else: A=lmo(CURL.T@rng.normal(size=(P,3)))
    U=field(A,d); mu=rng.normal(size=3); mu*=al.mu/norm(mu); e1,e2,x,y,mu,info,PF,F=check(U,mu); line=["%s %.4f/%.4f"%(kind,e1,e2)]
    for it in range(5):
        if time.time()-t0>limit: break
        label="%s adv%d"%(kind,it); vec=x if n%2 else y; A=lmo(-CURL.T@grad(vec)); U=field(A,d); e1,e2,x,y,mu,info,PF,F=check(U,mu); line.append("%.4f/%.4f"%(e1,e2))
    print(" ".join(line),flush=True)
print("fields: starts",n,"time",time.time()-t0)
for k,v in rec.items(): print("%-40s %.4f   %s"%(k,v[0],v[1]))
