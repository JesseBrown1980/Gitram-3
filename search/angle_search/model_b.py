# window model at a fixed angle with proved termwise charges. floating point search only
import numpy as np, scipy.linalg as la, scipy.sparse as sp, pickle, sys, time
from fractions import Fraction as Fr
from scipy.optimize import linprog
from geom import W,LK,AT,SQ,SITES,sh,P,cen
Z=pickle.load(open('prep.pkl','rb')); G=pickle.load(open('geom.pkl','rb')); W_=np.load('pair.npz'); BT,PM,J4=W_['BT'],W_['PM'],W_['J4']; P3=np.load('pair3.npz'); EW=P3['EW']; mean=P3['mean']; S=P3['S']
CS,XS,nt,LKi,SQK,LKK,PS,PL_,LAM,GX,kr,cnt,reps,GR_=[Z[k] for k in ('CS','XS','nt','LKi','SQK','LKK','PS','PL_','LAM','GX','kr','cnt','reps','GR_')]
n=459; nc=len(LAM); ns=len(SQK); nl=len(LKK); DM=Z['DM']+np.outer(mean,mean); blk=np.array(G['blk']); cross=np.array(G['cross']); dl=np.array(G['d'],float); inn=blk!=2
# full symmetry of the window: add the mirror x0 -> 3-x0. rows carry a sign: the mean row is odd under the mirror
def _mirror():
    p=np.zeros(n,int); sg=np.ones(n)
    for l,(x,a) in enumerate(LK):
        y=(3-x[0],)+tuple(x[1:])
        if a==0: y=(y[0]-1,)+y[1:]; sg[l]=-1
        p[l]=AT[y,a]
    pc=np.zeros(nc,int); sr=np.ones(nc)
    for r in range(nc):
        im=np.zeros(n); im[p]=LAM[r]*sg
        hit=[(c,t) for c in range(nc) for t in (1,-1) if abs(LAM[c]*t-im).max()<1e-9]; pc[r],sr[r]=hit[0]
    return p,sg,pc,sr
_m=_mirror(); GX=[(p,s,pc,np.ones(nc)) for p,s,pc in GX]; GX=GX+[(p[_m[0]],_m[1]*s[_m[0]],pc[_m[2]],_m[3]) for p,s,pc,_ in GX]; assert _m[3][0]==-1 and (_m[3][1:]==1).all()
_sqv={frozenset(int(i) for i in (AT[x,a],AT[sh(x,a),b],AT[sh(x,b),a],AT[x,b])):r for r,(x,a,b) in enumerate(SQ)}
_L=[[AT[x,a],AT[sh(x,a),b],AT[sh(x,b),a],AT[x,b]] for x,a,b in SQ]; _seen=set(); _idx=[]; _c=[]
for q,r in enumerate(reps):
    if r in _seen: continue
    o={_sqv[frozenset(int(p[i]) for i in _L[r])] for p,_,_,_ in GX}; _seen|=o; _idx.append(q); _c.append(len(o))
assert sum(_c)==P; reps=[reps[q] for q in _idx]; cnt=_c; kr=[kr[q] for q in _idx]; R_=len(reps)
S130=np.array([10000,10000,10000,2412,3028,1834,1755,1320,1294,1189,578,526,274,648,378])/1e4
f_=lambda L:np.array([float(t) for t in L])
NU=np.zeros((n,n))                                       # NU[l,e]: coefficient of h_l in nu_x+nu_y of the internal link e
for e,q in enumerate(G['nu']):
    for l,t in q.items(): NU[l,e]=float(t)
BR=pickle.load(open('blockrot.pkl','rb')); tp=np.zeros((n,P)); STR=np.zeros(n)
for e,(x,a) in enumerate(LK):
    if G['blk'][e]==2: continue
    for z in (x,sh(x,a)):
        STR[e]+=float(BR['ER'][z])
        for r,t in BR['TH'][z].items(): tp[e,r]+=float(t)
L1=abs(tp).sum(1); L1x=np.zeros((n,2)); STx=np.zeros((n,2)); DB=np.zeros(n); PV=np.zeros((n,2)); _ms=[0,0,.5,19/6,67/6]
for e,(x,a) in enumerate(LK):
    if G['blk'][e]==2: continue
    c=cen(x); DB[e]=.5*sum(1 for j in range(4) if j!=a and x[j]!=c[j])
    for k,z in enumerate((x,sh(x,a))): L1x[e,k]=sum(abs(float(t)) for t in BR['TH'][z].values()); STx[e,k]=float(BR['ER'][z]); PV[e,k]=_ms[sum(1 for j in range(4) if z[j]!=c[j])]/(2*1.996)
TE=f_(G['T']); g_=f_(G['g']); vv=f_(G['v']); kv=G['kv']
def Elink(dlt):
    o=np.zeros(n); A=1.01
    for i,(x,a) in enumerate(LK):
        y=sh(x,a); k,j=((float(kv[x])+float(kv[y]))/2,24) if cross[i] else (max(float(kv[x]),float(kv[y])),6); o[i]=vv[i]*A*dlt**2+A*dl[i]*(k+A*A*dl[i]**2/j)*dlt**3
    return o
SQI=np.array([[AT[x,a],AT[sh(x,a),b],AT[sh(x,b),a],AT[x,b]] for x,a,b in SQ]); SGN=np.array([1,1,-1,-1.]); KEY=np.array([SQK.index(W['key'](x,(a,b))) for x,a,b in SQ])
# corner bookkeeping of a square: 0:(x,a) 1:(x+a,b) 2:(x+b,a) 3:(x,b). corners shared by (0,1),(1,2),(2,3),(3,0) are x+a, x+a+b, x+b, x
def corner_phi():
    o=np.zeros((P,4))
    for r,(x,a,b) in enumerate(SQ):
        q=SQI[r]; dq=dl[q]; dist=lambda y:min(abs(y[0]-1),abs(y[0]-2))+sum(map(abs,y[1:])); cs=[sh(x,a),sh(sh(x,a),b),sh(x,b),x]; D=[dist(y) for y in cs]
        inner=min(range(4),key=lambda i:D[i]); outer=(inner+2)%4; prs=[(0,1),(1,2),(2,3),(3,0)]
        two=min(dq[prs[inner][0]]+dq[prs[(outer)][0]] if False else 1e9,1e9)
        # outward two-step paths from the inner corner: through each middle corner
        mids=[(inner+1)%4,(inner+3)%4]; path=[dq[prs[m][0]]+dq[prs[m][1]] for m in mids]
        for c in range(4): o[r,c]=(path[mids.index(c)] if c in mids else min(path))+g_[r]
        if a==0 and x[0]==1: o[r]=[dq[prs[c][0]]+dq[prs[c][1]]+g_[r] for c in range(4)]        # middle strip: every corner is the start of one of the two differences or its middle
    return o
PHI=corner_phi()
EL=[]
for q in range(R_):
    M=np.zeros((n,nc)); M[:,0]=0; r=reps[q]; M[:,0]=S[:,r]@DM; M[:,1:]=tp[:,r][:,None]*GR_.T; M[abs(M)<1e-12]=0; EL.append(M)
JX=[]
for r in reps: J=np.zeros((n,n)); J[np.ix_(SQI[r],SQI[r])]=J4; JX.append(J)
CSd=[[CS[k,q].toarray() for k in range(ns)] for q in _idx]; U=[]; EU=[]; CSU=[]; JU=[]
for q in range(R_):
    m=abs(JX[q]).sum(0)>0
    for k in range(ns): m|=abs(CSd[q][k]).sum(0)>0
    tt=np.where(inn,tp[:,reps[q]],0.); m|=abs(EL[q]).sum(1)>0; m|=abs(tt)>1e-12; u=np.where(m)[0]; U.append(u); EU.append(np.hstack([EL[q],np.diag(tt)])[u]); CSU.append([CSd[q][k][np.ix_(u,u)] for k in range(ns)]); JU.append(JX[q][np.ix_(u,u)])
del CSd
Aeq=np.block([[PS,np.zeros((len(PS),nl))],[np.zeros((len(PL_),ns)),PL_]]); B=la.null_space(Aeq); Pin=np.linalg.pinv(Aeq); x0=np.r_[S130,np.zeros(nl)]
XSd=[a.toarray() for a in XS]
def X_of(x,f): return f*sum(x[k]*XSd[k] for k in range(ns))-np.diag(x[ns:][LKi])
def sym(T):
    A=np.zeros((n,n))
    for p,s,_,_ in GX: A[np.ix_(p,p)]+=T*(s[:,None]*s[None,:])
    return A/len(GX)
def symY(Y):
    A=np.zeros_like(Y)
    for p,s,pc,sr in GX: A[np.ix_(pc,p)]+=(Y*s[None,:])*sr[:,None]
    return A/len(GX)
def sq(Y): e,V=la.eigh(Y); e=np.maximum(e,1e-9*e[-1]); r=np.sqrt(e); return (V*r)@V.T,(V/r)@V.T
def absS(A): e,V=la.eigh(A,driver='evd'); return (V*abs(e))@V.T
def absK(K): e,V=la.eigh(K.T@K,driver='evd'); s=np.sqrt(np.maximum(e,0)); t=np.where(s>1e-7*s[-1],1/np.maximum(s,1e-300),0.); return (V*s)@V.T,K@((V*t)@V.T)
# lending
I0=np.where(blk==0)[0]; loc={LK[l]:i for i,l in enumerate(I0)}; b0=len(I0); refl=np.zeros(b0,int); rs=np.ones(b0)
for i,l in enumerate(I0):
    x,a=LK[l]; y=(3-x[0],)+tuple(x[1:])
    if a==0: y=(y[0]-1,)+y[1:]; rs[i]=-1
    refl[i]=AT[y,a]
def b4():
    gens=[]
    for j in range(4):
        p=np.zeros(b0,int); s=np.ones(b0)
        for (x,a),i in loc.items():
            y=list(x); y[j]=-y[j]
            if a==j: y[j]-=1; s[i]=-1
            p[i]=loc[tuple(y),a]
        gens.append((p,s))
    for i_ in range(3):
        t_=lambda t:{i_:i_+1,i_+1:i_}.get(t,t); p=np.zeros(b0,int)
        for (x,a),i in loc.items(): y=list(x); y[i_],y[i_+1]=y[i_+1],y[i_]; p[i]=loc[tuple(y),t_(a)]
        gens.append((p,np.ones(b0)))
    H=[(np.arange(b0),np.ones(b0))]; seen={tuple(H[0][0])+tuple(H[0][1])}; q=0
    while q<len(H):
        p,s=H[q]; q+=1
        for a,c in gens:
            k=(a[p],s*c[p]); t=tuple(k[0])+tuple(k[1])
            if t not in seen: seen.add(t); H.append(k)
    return H
G384=b4(); G48=[(p,s) for p,s in G384 if all(LK[I0[p[loc[((c,0,0,0),0)]]]][0][0]==c and LK[I0[p[loc[((c,0,0,0),0)]]]][1]==0 for c in (-1,0))]
def av(Q,H):
    A=np.zeros((b0,b0))
    for p,s in H: A[np.ix_(p,p)]+=Q*(s[:,None]*s[None,:])
    return A/len(H)
def projQ(Q): Q=(Q+Q.T)/2; return av(Q,G48)-av(Q,G384)
def Qt(Q): A=np.zeros((n,n)); A[np.ix_(I0,I0)]+=Q; A[np.ix_(refl,refl)]+=Q*(rs[:,None]*rs[None,:]); return A
def gQ(M): return M[np.ix_(I0,I0)]+M[np.ix_(refl,refl)]*(rs[:,None]*rs[None,:])
def tr2(r,x,f,Y,d,T):
    gs=np.zeros(ns); gY=np.zeros((Y.shape[0],n))
    for q in range(R_):
        u=U[q]; k=len(u); B_=EU[q]@Y; B_[:,u]+=(f*sum(x[c]*CSU[q][c] for c in range(ns))+x[kr[q]]*JU[q])/2; r1=r[:,u]; r2=r@B_.T; w=d*cnt[q]
        if 2*k<n: Qo,Ro=np.linalg.qr(np.hstack([r1,r2])); a,pf=absK(Ro[:,:k]@Ro[:,k:].T-Ro[:,k:]@Ro[:,:k].T); T+=w*((Qo@a)@Qo.T); rq=r@Qo; PU=(rq[u]@pf)@rq.T
        else: K=r1@r2.T; a,pf=absK(K-K.T); T+=w*a; PU=r[u]@pf@r
        gY+=w*2*EU[q].T@PU; Puu=PU[:,u]
        for c in range(ns): gs[c]+=w*f*np.sum(CSU[q][c]*Puu)
        gs[kr[q]]+=w*np.sum(JU[q]*Puu)
    return gs,gY
def pair3(r,ri):
    """whitened first-order pair insertion loss, sum over plaquettes, before mu*delta"""
    T=np.zeros((n,n))
    for q in range(R_):
        a,b,N,K=[r@P3d[k][q]@r for k in range(4)]; A=absS((a+b)/2)+absS((a-b)/2); Bn=absK(N)[0]; Kh=K/2; C=absS((Kh+Kh.T)/2)+absK((Kh-Kh.T)/2)[0]; e,V=la.eigh(A@A+Bn@Bn+C@C); e=np.sqrt(np.maximum(e,1e-14*e[-1])); Ti=(V/e)@V.T; T+=cnt[q]*.5*((V*e)@V.T+A@Ti@A+Bn@Ti@Bn+C@Ti@C)
    return T
P3d=[P3[k][_idx] for k in ('M1','M2','N0','K')]
# path data for the mean row and Taylor terms
words=[(W['cancelled'](w),wg,ar) for w,wg,ar in W['paths']()]
MEb=np.zeros(n); MEn=np.zeros(n); wl=[]
for w,wg,ar in words:
    l=np.array([a for a,_ in w]); D_=dl[l].sum(); np.add.at(MEb,l,wg/46656*.5*D_*D_); np.add.at(MEn,l,wg/46656*min(ar,1.01*D_)); wl.append((l,wg/46656))
RHO=.1
import os
def mu_bar(d):
    """bound of the multiplier: Review 131, or with MU=sharp the one of SHARPER-MULTIPLIER.md"""
    if os.environ.get('MU')!='sharp': return (54*d+72*d*d)/(1-7225*d*d/72)
    D=1.01*d; e=19.5740740741*D*D; x=1-e; q=2*e/(2*x-e); return (54*d+99*d*D+24*d*D*D)/(1-(2*e+(1-x+e)*q+q*q/2))
class Charges:
    def __init__(s,inv,rr):
        d=s.d=1/inv; s.rr=rr; s.D=1.01*d; s.mu=mu_bar(d)*float(os.environ.get('MUX','1000'))/1000; s.f=1-d*d/2-rr; s.E=Elink(d); s.kap={40:.89,41:.89,39:.91,38:.93,37:.95,36:.97,35:1.,34:1.02,33:1.05,32:1.07}.get(inv,.86 if inv>=42 else 1.13); s.m=RHO*rr/(rr-RHO)*24*d*d*s.kap**2
        dq=dl[SQI]; Eq=s.E[SQI]; s.co=np.zeros((P,4)); s.adj=np.zeros((P,4))
        for i in range(4):
            j,k=(i+1)%4,(i-1)%4; s.co[:,i]=.25*(dq[:,i]**2+2*(.5*dq[:,i]+dq[:,j])**2+2*(.5*dq[:,i]+dq[:,k])**2)*s.D**2+.5*(Eq[:,j]+Eq[:,k]); s.adj[:,i]=d*s.D*(dq[:,i]+dq[:,j]+PHI[:,i])+d*d
        s.be=np.zeros((n,n))
        for l,wg in wl: np.add.at(s.be,(l[:,None],l[None,:]),wg*s.E[l].sum())
        s.be+=float(abs(mean)@s.E)*0; s.mB=float(abs(mean)@s.E)
        V0=1-2556288/46656/2*d*d; s.me=MEb*s.D**2+s.E@abs(DM)+(20/3)*d/V0*d*MEn
        # b - a - (theta_x+theta_y) x a.  sigma = |Im S_v| <= (l1 d + strips d D)/r0 ; rho=|2 Im R|
        pv=PV*d*d; sg=(L1x*d+STx*d*s.D); sn=sg*(1+1.01*pv); h=dl*s.D; ub=DB*d/.996; inv=1+ub**2/7.9
        lin=STR*d*s.D+(sg*1.01*pv).sum(1)+sn.sum(1)*h**2/8+.26*h*(sn**2).sum(1)+h/2*(ub+h)
        rho=((L1*d+STR*d*s.D)*1.0+(sg*1.01*pv).sum(1)+.26*h*(sn**2).sum(1)+h/2*np.minimum(ub+h,sn.sum(1)))*inv; lin=lin+rho*ub**2/7.9
        s.ee=np.where(inn,.5*rho**2+rho**3/7+lin,0.); s.ze=np.where(inn,L1*d+s.ee,0.); s.info=(s.ee[inn].mean()/d**2,s.ee.max()/d**2)
    def loss(s,C,x,Y,Qf):
        """second-order and return charges as a matrix, with gradients"""
        v=np.sqrt(np.diag(C)); sh_=x[KEY]; dia=np.zeros(n); L=np.zeros((n,n)); parts={}
        u=np.sqrt(np.maximum(np.einsum('i,pij,j->p',SGN,C[SQI[:,:,None],SQI[:,None,:]],SGN),1e-12)); vq=v[SQI]; cl=np.sum(s.co*vq,1)*s.f; w=sh_*cl/u; Rw=np.zeros((P,n)); np.put_along_axis(Rw,SQI,SGN[None,:].repeat(P,0),1); L+=(Rw.T*w)@Rw; np.add.at(dia,SQI,(sh_*s.f*u)[:,None]*s.co/vq); parts['curl']=2*np.sum(sh_*cl*u)
        vn=np.roll(vq,-1,1); m=sh_[:,None]*s.adj/2; np.add.at(dia,SQI,m*vn/vq); np.add.at(dia,np.roll(SQI,-1,1),m*vq/vn); vo=np.roll(vq,-2,1); m2=(sh_*s.d**2)[:,None]*np.ones((1,4))*.5; np.add.at(dia,SQI,2*m2*vo/vq); parts['Wilson pair']=np.sum(sh_[:,None]*s.adj*vq*vn)+np.sum(2*m2*vq*vo)
        gs=np.bincount(KEY,2*cl*u+np.sum(s.adj*vq*vn,1)+s.d**2*np.sum(vq*vo,1),minlength=ns)
        t=s.mu*((s.D**2/2*(BT@v)+s.be@v)/v); dia+=t; L+=s.mu*(2942/81*s.D**2+s.mB)*EW; parts['pair rest']=t@v**2+s.mu*(2942/81*s.D**2+s.mB)*np.sum(EW*C)
        y0=np.sqrt(max(Y[0]@C@Y[0],1e-12)); a0=s.me@v; L+=np.outer(Y[0],Y[0])*a0/y0; dia+=y0*s.me/v; gY=np.zeros_like(Y); gY[0]=2*a0/y0*(C@Y[0]); parts['mean row']=2*a0*y0
        De=GR_.T@Y[1:]; DC=De@C; dy=np.sqrt(np.maximum(np.einsum('ij,ij->i',DC,De),1e-14)); L+=(De.T*(s.ee*v/dy))@De; dia+=s.ee*dy/v; gY[1:]=GR_@((2*s.ee*v/dy)[:,None]*DC); parts['block rows']=2*np.sum(s.ee*v*dy)
        QC=Qf@C; qa=np.sqrt(np.maximum(np.einsum('ij,ij->i',QC,Qf),1e-14)); L+=(Qf.T*(s.ee*v/qa))@Qf; dia+=s.ee*qa/v; zz=s.ze; dia+=zz*(abs(Qf)@(zz*v))/v; gq=(2*s.ee*v/qa)[:,None]*QC; gq=(gq+gq.T)/2+np.sign(Qf)*np.outer(zz*v,zz*v); parts['lending']=2*np.sum(s.ee*v*qa)+(zz*v)@abs(Qf)@(zz*v)
        dia+=np.where(inn,s.m/8,0.); parts['return']=s.m/8*np.sum(np.diag(C)[inn]); fc=s.d+2*s.d**2; dia+=fc*nt; parts['corner squares']=fc*(nt@v**2)
        return L+np.diag(dia),gs,gY,gq,parts
def optimise(ch,its,st,lr=.01,lrY=.4,lrQ=.1,eta=.08,mix=.01,log=40,every=4,keep_from=0):
    x,Y,Q,H,w=[st[k].copy() for k in ('x','Y','Q','H','w')]; R=np.linalg.inv(w@w); Rb=R[np.ix_(I0,I0)]; g2=np.zeros(B.shape[1]); gY2=gq2=0; cols=[]; data=[]; T0=time.time(); LP=None; d=ch.d
    for it in range(its):
        ev,V=la.eigh(H); D=(V*np.exp(-(ev-ev[0])))@V.T; D/=np.trace(D); D=(1-mix)*D+mix/n*np.eye(n); C=w@D@w; C=(C+C.T)/2; r,ri=sq(C); T=np.zeros((n,n)); Qf=Qt(Q); gs,gE=tr2(r,x,ch.f,np.vstack([Y,Qf]),d,T)
        if LP is None or it%every==0: Mw=ch.mu*absK(r@PM@r)[0]; Pw=ch.mu*d*pair3(r,ri); LP=ri@(Mw+Pw)@ri
        L2,g1,g2Y,g2Q,parts=ch.loss(C,x,Y,Qf); X=X_of(x,ch.f)+Qf; LY=LAM.T@Y; Gm=X+LY+LY.T-sym(ri@T@ri+LP+L2); Gm=(Gm+Gm.T)/2; tr=np.trace(C)
        if it>=keep_from: cols.append(Gm.astype(np.float32)); data.append((x.copy(),Y.astype(np.float32),Q.astype(np.float32),C.astype(np.float32)))
        H=H+eta*(w@Gm@w); G_=symY(2*LAM@C-gE[:nc]-g2Y); K=G_@R; gY2+=np.sum(G_*K); Y=Y+lrY*K/np.sqrt(gY2+1e-12)
        q_=projQ(gQ(C-(gE[nc:]+gE[nc:].T)/2-g2Q)); K=projQ(Rb@q_@Rb); gq2+=np.sum(q_*K); Q=Q+lrQ*K/np.sqrt(gq2+1e-12)
        gr=np.r_[ch.f*np.array([np.sum(XSd[k]*C) for k in range(ns)])-gs-g1,-np.bincount(LKi,np.diag(C),minlength=nl)]; gz=B.T@gr; g2+=gz**2; x=x+B@(lr*gz/np.sqrt(g2+1e-12))
        for _ in range(20): x[:ns]=np.maximum(x[:ns],0); x=x-Pin@(Aeq@(x-x0))
        if log and ((it+1)%log==0 or it==0): print("     ",it+1,"worst case",round(float(np.sum(C*Gm)/tr),4),"| form",round(float(np.sum(X*C)/tr),3),"plaquettes",round(np.trace(T)/tr,4),"multiplier",round(np.trace(Mw)/tr,4),"pair",round(np.trace(Pw)/tr,4),{k:round(float(q/tr),4) for k,q in parts.items()},round(time.time()-T0),flush=True)
    return cols,dict(x=x,Y=Y,Q=Q,H=H,w=w),data
def combine(cols,rounds=90):
    A_=[]
    for _ in range(rounds):
        r=linprog(np.r_[np.zeros(len(cols)),-1],A_ub=np.array(A_) if A_ else None,b_ub=np.zeros(len(A_)) if A_ else None,A_eq=[[1.]*len(cols)+[0.]],b_eq=[1.],bounds=[(0,1)]*len(cols)+[(-9,9)],method='highs'); M=sum(a*c for a,c in zip(r.x,cols) if a>1e-12); e,V=la.eigh(M.astype(float))
        if e[0]>r.x[-1]-3e-4: break
        for j in range(8): v=V[:,j].astype(np.float32); A_.append([-float(v@(c@v)) for c in cols]+[1.])
    return e[0],r.x[:-1]
if __name__=="__main__":
    RHO=float(sys.argv[7]) if len(sys.argv)>7 else .1; inv=int(sys.argv[1]); rr=float(sys.argv[2]); src=sys.argv[3]; its=int(sys.argv[4]); dst=sys.argv[5]; ch=Charges(inv,rr); st=pickle.load(open(src,'rb')); st['H']=st['H']*float(sys.argv[6] if len(sys.argv)>6 else .4); t0=time.time()
    if its==1: optimise(ch,1,st); sys.exit()
    cols,st,data=optimise(ch,its,st,keep_from=its//4); b,wt=combine(cols[::2]); st['b']=b; pickle.dump(st,open(dst,'wb')); print("1/%d rho=%.2f r=%.3f"%(inv,RHO,rr),"margin with every proved charge",round(float(b),4),round(time.time()-t0),flush=True)
