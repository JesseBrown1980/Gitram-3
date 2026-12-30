# Item C: own recomputation of the lattice sums and numerical test of every step of the sharper multiplier bound
import sys,time; sys.path.insert(0,"/home/claude/readers/r134/work")
from win import *
from fractions import Fraction as Fr
z_=np.load("/home/claude/readers/r134/work/strips.npz"); S_=z_["s"]
devF=[Fr(sum(abs(Fr(x[j])-MC[j]) for j in range(4) if j!=a))/2 for x,a in LINK]
# ---- exact sums
ep=es=en2=Fr(0); cross=0; tot=Fr(0); neg=0
for o,w,n in WORDS:
    wt=Fr(round(w*46656),46656); tot+=wt; k=[i for i,(e,_) in enumerate(o) if CR[e]]; assert len(k)==1; k=k[0]; neg+=o[k][1]!=1
    Dp=sum(devF[e] for e,_ in o[:k])+devF[o[k][0]]/2; Ds=sum(devF[e] for e,_ in o[k+1:])+devF[o[k][0]]/2
    ep+=wt*Dp**2; es+=wt*Ds**2
print("weight",tot,"E D^2 first half",ep,"second half",es,"claimed 1057/54",ep==Fr(1057,54)==es,"reversed crossings",neg)
sites=list(product((-1,0,1),repeat=3)); one=two=0; sb=sac=Fr(0); INQ=[]
for v in sites:
    for j in range(3):
        for sg in (1,-1):        # the six squares of the crossing link at v that contain it
            u=list(v); u[j]+=sg
            if abs(u[j])>1: one+=1
        u=list(v); u[j]+=1
        if u[j]<=1:
            two+=1; x=(1,)+v; q=QI[x,0,j+1]; A,Bp,C,B=RING[q]; INQ.append(q); sb+=devF[B]+devF[Bp]; sac+=devF[A]*devF[C]
print("crossing links",CR.sum(),"squares with one",one,"with two",two,"sum d_B+d_B'",sb,"sum d_A d_C",sac)
INQ=np.array(INQ)
def bounds(delta):
    D=1.01*delta; e=1057/54*D*D; x=1-e; q=2*e/(2*x-e); lam=2*e+(1-x+e)*q+q*q/2
    return e,x,q,lam,(54*delta+99*delta*D+24*delta*D*D)/(1-lam),(54*delta+72*delta**2)/(1-7225*delta**2/72)
for i in (30,33,34,36): e,x,q,lam,new,old=bounds(1/i); print("1/%d: e %.5f q %.5f 1-Lambda %.5f new %.6f old %.6f ratio %.4f"%(i,e,q,1-lam,new,old,new/old))
# ---- numerical test
CURL=np.zeros((P,N)); 
for p in range(P): CURL[p,RING[p]]+=SG
PINV=np.linalg.pinv(CURL.T@CURL)
def lmo(g,it=300,rho=.3):
    g=g/(abs(g).max()+1e-300); Z=np.zeros((P,3)); u=np.zeros((P,3))
    for _ in range(it):
        A=PINV@(g/rho+CURL.T@(Z-u)); c=CURL@A; z=c+u; Z=z/np.maximum(1,norm(z))[:,None]; u=u+c-Z
    return A
KP=np.zeros((N,N)); KS=np.zeros((N,N))
for ls,sg,w,ar in W.pack:
    n=ls.shape[1]; k=np.argmax(CR[ls],1); pos=np.arange(n)[None]; cp=np.where(pos<k[:,None],1.,np.where(pos==k[:,None],.5,0.))*sg; cs=sg-cp
    for i in range(n):
        for j in range(n): np.add.at(KP,(ls[:,i],ls[:,j]),w*cp[:,i]*cp[:,j]); np.add.at(KS,(ls[:,i],ls[:,j]),w*cs[:,i]*cs[:,j])
def test(U,delta,rec,lab):
    e,x,q,lam,_,_=bounds(delta); D=1.01*delta; V,r,Q=frame(U); h=qlog(V); al=[];be=[];ww=[]
    for ls,sg,w,ar in W.pack:
        n=ls.shape[1]; k=np.argmax(CR[ls],1); p=np.tile([1.,0,0,0],(len(ls),1)); s=p.copy()
        for i in range(n):
            o=np.where(sg[:,i:i+1]>0,1,-1); hh=h[ls[:,i]]*o; one_=np.tile([1.,0,0,0],(len(ls),1)); hf=qexp(hh/2); fu=qexp(hh)
            a=np.where((i<k)[:,None],fu,np.where((i==k)[:,None],hf,one_)); b=np.where((i>k)[:,None],fu,np.where((i==k)[:,None],hf,one_)); p=qm(p,a); s=qm(s,b)
        al.append(p);be.append(s);ww.append(w)
    p=np.concatenate(al);s=np.concatenate(be);w=np.concatenate(ww)[:,None]; one_=np.array([1.,0,0,0])
    E=lambda t:(w*t).sum(0); m2=lambda t:(w[:,0]*norm(t)**2).sum()
    k=E(s); k/=norm(k); a=qm(p,k); b=qm(qc(k),s); ab=E(a); bb=E(b); a0=ab/norm(ab); Vm=E(qm(p,s)); C=Vm/norm(Vm)
    R={}
    R["E|p-1|^2 / e"]=m2(p-one_)/e; R["E|s-1|^2 / e"]=m2(s-one_)/e; R["E|alpha-a0|^2 / E|p-1|^2"]=m2(a-a0)/m2(p-one_); R["E|beta-1|^2 / E|s-1|^2"]=m2(b-one_)/m2(s-one_)
    R["(1-|abar|)/(e/2)"]=(1-norm(ab))/(e/2); R["(1-b)/(e/2)"]=(1-bb[0])/(e/2); R["imag part of b"]=norm(bb[1:]); R["|eps1|/e"]=norm(Vm-ab*bb[0])/e; R["|C-a0|/q"]=norm(C-a0)/q
    I3=np.zeros((3,4)); I3[:,1:]=np.eye(3); A=np.array([E(qm(qm(a,np.tile(y,(len(a),1))),b)) for y in I3]).T
    e2=np.array([A[:,j]-bb[0]*qm(ab,I3[j]) for j in range(3)]).T; R["|eps2|/e"]=np.linalg.norm(e2,2)/e
    R["|E aYb - a0Y|/(2e)"]=np.linalg.norm(A-np.array([qm(a0,y) for y in I3]).T,2)/(2*e)
    # E|aYb-a0Y|^2 as a form in Y
    T_=np.stack([qm(qm(a,np.tile(y,(len(a),1))),b)-qm(a0,y) for y in I3],-1); R["E|aYb-a0Y|^2/(4e)"]=np.linalg.eigvalsh(np.einsum('p,pki,pkj->ij',w[:,0],T_,T_))[-1]/(4*e)
    CY=np.array([qm(C,y) for y in I3]).T; M=CY.T@A; mn=np.linalg.eigvalsh((M+M.T)/2)[0]; R["(1-min <CY,A>)/Lambda"]=(1-mn)/lam
    # inside squares: derivative along a common midpoint velocity
    A_,Bp,C_,B=[RING[INQ,k_] for k_ in range(4)]; hA,hC=qexp(h[A_]/2),qexp(h[C_]/2)
    rho=qm(qm(hA,V[Bp]),qc(hC)); lmb=qm(qm(qc(hA),V[B]),hC); g=2*np.cross(rho[:,1:],lmb[:,1:])
    R["|rho-lambda|/delta"]=norm((rho-lmb)[:,1:]).max()/delta
    bd=(dev[B]+dev[Bp])*D+.5*dev[A_]*dev[C_]*D*D; R["|rho+lambda| / bound"]=(norm((rho+lmb)[:,1:])/bd).max(); 
    y=rng.normal(size=3); y/=norm(y); e_=1e-4
    def act(t):
        X=qm(qm(hA,qexp(np.tile(t*y,(54,1)))),hA); Z=qm(qm(hC,qexp(np.tile(t*y,(54,1)))),hC); return -qm(qm(X,V[Bp]),qc(qm(V[B],Z)))[:,0]
    R["derivative identity error"]=abs((act(e_)-act(-e_))/(2*e_)+g@y).max()
    R["sum of |square derivatives| / (99 d D + 24 d D^2)"]=norm(g).sum()/(99*delta*D+24*delta*D*D)
    R["norm of the sum / (99 d D + 24 d D^2)"]=norm(g.sum(0))/(99*delta*D+24*delta*D*D)
    for k_,v in R.items():
        if v>rec.get(k_,(-1,))[0]: rec[k_]=(v,lab)
    return V,h,g
rng=np.random.default_rng(7); pts=np.array([x for x,a in LINK],float); ax=np.array([a for x,a in LINK])
for inv in (30,33):
    d=1/inv; rec={}; t0=time.time(); n=0
    while time.time()-t0<float(sys.argv[1]):
        n+=1; kind=n%4
        if kind==0: A=rng.normal(size=(N,3))
        elif kind==1: FF=rng.normal(size=(4,4,3)); FF-=FF.transpose(1,0,2); A=np.einsum('lb,lbk->lk',pts-np.array([1.5,0,0,0]),FF[:,ax].transpose(1,0,2))/2
        elif kind==2: A=lmo(CURL.T@rng.normal(size=(P,3)))
        else: A=lmo(CURL.T@np.outer(rng.choice([-1,1],P),[0,0,1.]))
        U=field(A,d); V,h,g=test(U,d,rec,"start%d"%kind)
        for goal in (KP,KS,KP+KS,None,None):
            for it in range(4):
                F=CURL@A if it==0 else plaq(U)[:,1:]
                if goal is not None: gr=S_.T@(goal@(S_@F))
                else:            # bilinear sum over inside squares of (rho-lambda) x (rho+lambda): aligned with the current derivative
                    A_,Bp,C_,B=[RING[INQ,k_] for k_ in range(4)]; u=g.sum(0); u=u/norm(u) if norm(u)>1e-9 else np.array([1.,0,0]); hh=S_@F; sd=hh[B]+hh[Bp]; gr=np.zeros((P,3))
                    f=F[INQ]; gr[INQ]+=np.cross(sd,u); hb=np.zeros((N,3)); np.add.at(hb,B,np.cross(u,f)); np.add.at(hb,Bp,np.cross(u,f)); gr+=S_.T@hb
                U=field(lmo(CURL.T@gr),d); V,h,g=test(U,d,rec,"push")
    print("\nangle 1/%d, starts %d"%(inv,n))
    for k_,v in rec.items(): print("  %-52s %.6g  %s"%(k_,*v))
