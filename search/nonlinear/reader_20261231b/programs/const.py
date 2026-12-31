# own recomputation of all constants of DRAFT-3 from my own derivation. Floating point.
import itertools, math, sys, numpy as np
from collections import defaultdict
from geom import *
def main(B=480.,R=1/170.,r=1/177.,Xinv=141.,fi=.095,fc=.0075,beta=9.**7,KJ=380.,delta=1/72.,di=.06,dc=.03,room=1.12,kfile=None,verbose=True,theta_frames=None,opts={}):
    out={}
    X=1/Xinv
    occ,occn,E1,E2,_,_,_=path_stats(); E1=float(E1);E2=float(E2)
    thW=theta_frames or delta         # angle used for the frames at W
    def Lam(d):
        D=1.01*d; e=1057/54*D*D; x=1-e; q=2*e/(2*x-e); return 2*e+(1-x+e)*q+q*q/2
    def mub(d):
        D=1.01*d; return (54*d+99*d*D+24*d*D*D)/(1-Lam(d))
    LB=Lam(1/B); DB=1.01/B; al=1-LB-E1*X; Y=E2*R*R/2/al
    assert R+Y<X, (R+Y,X)
    thf=1/B+r+2*X*X+5*DB*Y; thc=1/B+r+2*X*X+4*Y
    Df=r+2*X*X+4*X/B+5*DB*Y; Dc=r+2*X*X+4*X/B+4*Y
    muU=mub(1/B); 
    muW=(54*thc+thf*(198*DB+216*X))/al
    dmu=(54*(Dc+X/B)+Df*198*DB+thf*216*X+muU*E1*X)/al
    out.update(alpha=al,Y=Y,RplusY=R+Y,X=X,theta_f=thf,theta_c=thc,delta=delta,muU=muU,muW=muW,dmu=dmu,allow=room*mub(delta))
    # block
    S=[x for x in itertools.product((-1,0,1),repeat=4)]; NC=[x for x in S if any(x)]; ix={x:i for i,x in enumerate(NC)}
    L=[(x,i) for x in S for i in AX if x[i]<1]; il={l:i for i,l in enumerate(L)}
    sh=lambda x:sum(1 for t in x if t)
    Bm=np.zeros((216,80))
    far=np.zeros(216)
    for k,(x,i) in enumerate(L):
        y=add(x,i)
        if x in ix: Bm[k,ix[x]]=1
        if y in ix: Bm[k,ix[y]]=-1
        far[k]=max(sh(x),sh(y))
    K=np.linalg.solve(Bm.T@Bm,Bm.T)
    C=2*(250/249*(2*far-1)+1)/math.sqrt(3.998)+1
    Ee=250/249*thW*(far-1)/2
    absB=abs(Bm)
    KE=abs(K)@np.diag(Ee)@absB
    out['frame_contr']=max(abs(np.linalg.eigvals(KE)))
    Om=np.linalg.solve(np.eye(80)-KE,abs(K)@np.diag(C))
    out['Omega_norm']=np.linalg.norm(Om,2)
    # q
    fr=np.diag(Ee)@absB@Om
    out['q']=C.max()+np.linalg.norm(fr,2); out['q_parts']=(C.max(),np.linalg.norm(fr,2))
    q=out['q'] if 'q' not in opts else opts['q']
    # face rows: for a block at 0 as source (sign +) or target (sign -) of direction mu
    def face_link(l,mu,src):   # link of window coordinates (axis 0 -> mu); window block 0 at 0
        pass
    def frow(face):            # face=(block centre c, mu): dict link-> (occ,occn) global links
        c,mu=face; d={}
        for (x,i),v in occn.items():
            y=list(x); y[0],y[mu]=y[mu],y[0]; ii={0:mu,mu:0}.get(i,i)
            d[(tuple(a+b for a,b in zip(y,c)),ii)]=float(v)
        return d
    def forow(face):
        c,mu=face; d={}
        for (x,i),v in occ.items():
            y=list(x); y[0],y[mu]=y[mu],y[0]; ii={0:mu,mu:0}.get(i,i)
            d[(tuple(a+b for a,b in zip(y,c)),ii)]=float(v)
        return d
    O=(0,0,0,0)
    faces=[(O,m) for m in AX]+[(add(O,m,-3),m) for m in AX]
    m_l=np.zeros(216); n_l=np.zeros(216); N8=np.zeros((8,216))
    for a,f in enumerate(faces):
        fr_,fo=frow(f),forow(f)
        for l,v in fr_.items():
            if l in il: N8[a,il[l]]=v; n_l[il[l]]+=v; m_l[il[l]]+=fo[l]
    for j in (1,2,3,4):
        s=far==j; out['shell%d'%j]=(int(s.sum()),m_l[s].max(),n_l[s].max())
    ncr=[v for (x,i),v in frow((O,0)).items() if i==0 and x[0]==1]; mcr=[v for (x,i),v in forow((O,0)).items() if i==0 and x[0]==1]
    assert len(ncr)==27; out['cross']=(max(mcr),max(ncr)); ncr=max(ncr); mcr=max(mcr)
    gi=(6*(Df+X/B)+muU*n_l*X+dmu*m_l*X**0)*(1+X*X)
    gc=(6*(Dc+X/B)+muU*ncr*X+dmu*mcr)*(1+X*X)
    out['gamma_int']=gi.max(); out['gamma_cr']=gc
    Sg=absB@Om                                     # sigma_l = X*Sg*|w|
    A=np.diag(gi)@Sg*X; M=A+A.T+3*X*X*Sg.T@np.diag(gi)@Sg+.7*X*np.diag(gi)
    out['loss2']=np.linalg.eigvalsh(M).max(); out['loss3']=8*di*2*q*X
    # injectivity
    Eu=250/249*delta*(far-1)/2
    out['inj']=max(abs(np.linalg.eigvals(abs(K)@np.diag(Eu+1.01*5.05*X)@absB)))
    # 2x2
    s=math.sqrt(2)*np.linalg.norm(np.diag([math.sqrt(sh(x)) for x in NC])@Om,2)
    n8=math.sqrt(2)*np.linalg.norm(N8,2)
    p=1/(1-27*ncr*X/al); q1=p*math.sqrt(27)*n8*X/al
    k_=KJ/beta
    # form in (u,v): a u^2 - 2 b u v + c v^2
    a=8*di*(1-2*X*X-2*q*X)-out['loss2']-3*gc*X*X*s*s-fi-k_-(fc+k_)*q1*q1
    b=(dc+gc)*s*X+(fc+k_)*p*q1
    c=dc*(1-2*X*X)-.7*gc*X-(fc+k_)*p*p
    out['twobytwo']=(a,c,b,a*c/(b*b)); out['q1']=(p,q1,s,n8)
    # ---- density
    # ------ rows on the infinite lattice
    cen=lambda x:tuple(3*round(t/3) for t in x)
    def omrow(x):
        c=cen(x); y=tuple(a-b for a,b in zip(x,c)); d={}
        if y in ix:
            for l,i in il.items():
                v=Om[ix[y],i]
                if v: d[(tuple(a+b for a,b in zip(l[0],c)),l[1])]=v
        return d
    iscr=lambda l: cen(l[0])!=cen(add(l[0],l[1]))
    def comb(*rows):
        d=defaultdict(float)
        for w,rw in rows:
            for l,v in rw.items(): d[l]+=w*v
        return d
    def nrm(d): return math.sqrt(sum(v*v/(fc if iscr(l) else fi) for l,v in d.items()))
    def face_of(l): return (cen(l[0]),l[1])
    out['_nrm']=nrm
    # kappa
    kl={};ks={}
    for line in open(kfile):
        t=line.strip().split('|')
        if t[0]=='link': kl[(tuple(map(int,t[1].split())),int(t[2]))]=int(t[3])/1e6
        if t[0]=='square': ks[(tuple(map(int,t[1].split())),tuple(map(int,t[2].split())))]=int(t[3])/1e6
    out['_k']=(kl,ks)
    return out,locals()
if __name__=="__main__":
    out,_=main(kfile='/home/claude/readers31/D/gr3/search/nonlinear/set/kappa_s72_600_300.txt')
    for k,v in out.items():
        if k[0]!='_': print(k,v)
    t=out['_k'][0]; print('k range',min(t.values()),max(t.values()))
