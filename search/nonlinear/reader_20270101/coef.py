"""second reader: coefficients of one class from the witness alone.  Floating point (double); nothing taken from response.c but the layout of the witness file.
usage: coef.py WITNESS TYPE(i|c|s|f|k) OUT.npz [cutmode]"""
import numpy as np, itertools as it, sys, time
from math import factorial
t0=time.time()
raw=np.fromfile(sys.argv[1],dtype=np.int64); ty=sys.argv[2]
V,nf=int(raw[0]),int(raw[1]); nn=raw[2:6].astype(int); off=raw[6:10].astype(int); ps=int(raw[10]); B=int(raw[11]); D=int(raw[12])
w=(raw[16:16+4*V]/2.0**32).reshape(*nn,4); lam=raw[16+4*V:16+4*V+nf]/2.0**32; fa=raw[16+4*V+nf:].reshape(nf,6)
base=np.array(np.unravel_index(ps,nn))+off                       # coordinates of the observed link or square
xc={'i':(0,0,0,0),'c':(1,0,0,0),'f':(1,0,0,0),'s':(1,1,0,0),'k':(1,1,0,0)}[ty]; xc=np.array(xc)
link=ty in 'ic'; th=1.0/B
nb=nn//3; blo=(off+1)//3                                         # blocks of the array, centre of first block = 3*blo
assert (off==3*blo-1).all()
P=6                                                              # padding in sites (two blocks)
W=np.pad(w,[(P,P)]*4+[(0,0)]); N=np.array(W.shape[:4]); org=off-P
co=[np.arange(N[a])+org[a] for a in range(4)]
grid=np.meshgrid(*co,indexing='ij',sparse=True)
cr=lambda v:(np.asarray(v)+1)%3-1
def e4(a): z=np.zeros(4,int); z[a]=1; return z
# ---- classes
def lclass(a):
    t=4*(cr(grid[a])==1).astype(int)
    for j in range(4):
        if j!=a: t=t+(cr(grid[j])!=0)
    return np.broadcast_to(t,N)
LC=np.stack([lclass(a) for a in range(4)],-1).astype(np.int8)
def sclass(a,b):
    t=3*((cr(grid[a])==1).astype(int)+(cr(grid[b])==1))
    for j in range(4):
        if j not in (a,b): t=t+(cr(grid[j])!=0)
    return np.broadcast_to(t,N).astype(np.int8)
# ---- bound h of the frame logarithms (my own derivation: chord <= mean number of squares swept / length of the means)
def hh(a):
    d=[np.abs(grid[j]-xc[j]).astype(float) for j in range(4)]; d[a]=np.maximum(d[a],np.abs(grid[a]+1-xc[a]))
    t=sum(d[j] for j in range(4) if j!=a); A2=0
    for j in range(4):
        for k in range(j): A2=A2+d[j]*d[k]
    return np.broadcast_to(1.001*0.5*t*th/(1-(A2*th)**2/2),N)
H=np.stack([hh(a) for a in range(4)],-1)
# ---- words of one face, built from the centre outwards
def words():
    for z in it.product((-1,0,1),repeat=4):
        ax=[a for a in range(4) if z[a]]; pe=list(it.permutations(ax))
        for p in pe:
            for q in pe:
                st=[(a,z[a]) for a in p]+[(0,1)]*3+[(a,-z[a]) for a in q[::-1]]; x=np.zeros(4,int); out=[]
                for a,s in st:
                    lo=x.copy(); lo[a]-=(s<0); x[a]+=s; l=(tuple(int(v) for v in lo),a)
                    if out and out[-1]==(l,-s): out.pop()
                    else: out.append((l,s))
                yield 1/(81*len(pe)**2),out
WD=list(words()); idx={}
for _,p in WD:
    for l,s in p: idx.setdefault(l,len(idx))
na=len(idx); el=[None]*na
for l,i in idx.items(): el[i]=l
G0=np.zeros(na); MM=np.zeros(na); KS=np.zeros((na,na)); P2=np.zeros((na,na)); ecl=np.zeros(na,int)
for i,(x,a) in enumerate(el): ecl[i]=4*(cr(x[a])==1)+sum(cr(x[j])!=0 for j in range(4) if j!=a)
P3=np.zeros((na,8,8))
for wt,p in WD:
    ids=[idx[l] for l,_ in p]; sg=np.array([s for _,s in p]); cn=np.bincount(ecl[ids],minlength=8)
    for i,(k,s) in enumerate(zip(ids,sg)):
        G0[k]+=wt*s; MM[k]+=wt; P3[k]+=wt*np.outer(cn,cn)
        for j,(m,t) in enumerate(zip(ids,sg)):
            P2[k,m]+=wt
            if j<i: KS[k,m]+=wt*s*t
            elif j>i: KS[k,m]-=wt*s*t
K=KS-np.outer(G0,G0)
print('act links',na,'E|P|',MM.sum(),'time',round(time.time()-t0,1))
cross=[i for i,(x,a) in enumerate(el) if a==0 and x[0]==1]; assert len(cross)==27 and abs(G0[cross].sum()-1)<1e-12
def sw(k,mu): return mu if k==0 else (0 if k==mu else k)
EL={mu:[(np.array([x[sw(k,mu)] for k in range(4)]),sw(a,mu)) for x,a in el] for mu in range(4)}   # link positions for a face in direction mu, source centre 0
# ---- block arrays: lambda padded by 2 blocks
NB=nb+4; Lm=np.zeros((4,*NB))
for f in range(nf): c=fa[f,:4]-blo+2; Lm[(int(fa[f,4]),*c)]=lam[f]
full=np.zeros((4,*NB),bool)
for f in range(nf): c=fa[f,:4]-blo+2; full[(int(fa[f,4]),*c)]=True
def blk(A,pos,a=None):
    """values of a site array at site 3*b+pos for all blocks b of the original array (blo..)"""
    st=[int(3*blo[j]+pos[j]-org[j]) for j in range(4)]; s=tuple(slice(st[j],st[j]+3*nb[j],3) for j in range(4))
    return A[s] if a is None else A[s+(a,)]
def lb(mu,q):
    """lambda of the face with source block b-q"""
    return Lm[mu][tuple(slice(2-q[j],2-q[j]+nb[j]) for j in range(4))]
PL=[(a,b) for a in range(4) for b in range(a+1,4)]; SN=np.array([1,1,-1,-1.])
def sh(A,v):
    """A at x+v, zero outside"""
    return np.roll(A,tuple(-int(t) for t in v),axis=(0,1,2,3))    # the padding is zero (w) or irrelevant
FL={}; ELK={}
for a,b in PL:
    ea,eb=e4(a),e4(b); q=[W[...,a],sh(W[...,b],ea),sh(W[...,a],eb),W[...,b]]; FL[a,b]=q[0]+q[1]-q[2]-q[3]
res_tot={}
# ---- residual of (2); lambda_v by my own solve of the grounded block
LV=np.zeros(tuple(N))
e=np.zeros_like(W); pb=tuple(base-org)
if link: e[pb+(0,)]=1
else:
    e[pb+(0,)]+=1; e[tuple(np.array(pb)+e4(0))+(1,)]+=1; e[tuple(np.array(pb)+e4(1))+(0,)]-=1; e[pb+(1,)]-=1
S81=list(it.product((-1,0,1),repeat=4)); at={z:i for i,z in enumerate(S81)}; LP=np.zeros((81,81))
BL=[(z,a) for z in S81 for a in range(4) if z[a]<1]; Bm=np.zeros((216,81))
for l,(z,a) in enumerate(BL): y=list(z); y[a]+=1; Bm[l,at[z]]=1; Bm[l,at[tuple(y)]]=-1
keep=[i for i in range(81) if S81[i]!=(0,0,0,0)]; GRN=np.zeros((81,81)); GRN[np.ix_(keep,keep)]=np.linalg.inv((Bm.T@Bm)[np.ix_(keep,keep)])
if link:
    for end,s in ((base,1.),(base+e4(0),-1.)):
        o=cr(end); c=end-o
        if (o==0).all(): continue
        g=GRN[:,at[tuple(o)]]*s
        for z,i in at.items(): LV[tuple(c+np.array(z)-org)]+=g[i]
internal=LC<4
dLV=np.stack([LV-sh(LV,e4(a)) for a in range(4)],-1)*internal
CC=np.zeros_like(W)
for (a,b),F in FL.items():
    CC[...,a]+=F; CC[...,b]+=sh(F,-e4(a)); CC[...,a]-=sh(F,-e4(b)); CC[...,b]-=F
GT=np.zeros_like(W)
def addto(A,pos,a,val):
    st=[int(3*blo[j]+pos[j]-org[j]) for j in range(4)]; s=tuple(slice(st[j],st[j]+3*nb[j],3) for j in range(4)); A[s+(a,)]+=val
for mu in range(4):
    L0=lb(mu,(0,0,0,0))
    for i,(x,a) in enumerate(EL[mu]): addto(GT,x,a,G0[i]*L0)
RES=CC-e+dLV-GT
cls=lambda A:np.array([A[LC==c].sum() for c in range(8)])
RS=cls(np.abs(RES)); print('residual',RS.sum(),'|w|',np.abs(W).sum(),'|lam|',np.abs(lam).sum(),'time',round(time.time()-t0,1))
# ---- squares: cut, second order, curvature
EST_M=np.array([30,30,36,45,50,80,110,140.]); EST_N=np.array([50,48,50,65,68,74,85,88,92.])
Asec=np.zeros(8); Acur=np.zeros(8); CUT={}
for a,b in PL:
    ea,eb=e4(a),e4(b)
    wq=np.stack([W[...,a],sh(W[...,b],ea),sh(W[...,a],eb),W[...,b]]); m=(wq!=0).any(0); ix=np.nonzero(m); wq=wq[:,m]
    hq=np.stack([H[...,a],sh(H[...,b],ea),sh(H[...,a],eb),H[...,b]])[:,m]; cq=np.stack([LC[...,a],sh(LC[...,b],ea),sh(LC[...,a],eb),LC[...,b]])[:,m].astype(int)
    F=np.abs((SN[:,None]*wq).sum(0)); aw=np.abs(wq); sc=sclass(a,b)[m].astype(int); best=np.full(F.shape,np.inf); bc=np.zeros(F.shape,int); bt=np.zeros((4,)+F.shape); bcu=np.zeros((4,)+F.shape)
    for cut in range(4):
        o=[(i+cut)%4 for i in range(4)]; ac=0; pos=[0]*4; cu=[0]*4
        for i in range(4): pos[o[i]]=ac+hq[o[i]]; ac=ac+2*hq[o[i]]
        for i in range(4): cu[o[i]]=np.abs(sum((1 if j>i else -1)*SN[o[j]]*wq[o[j]] for j in range(4) if j!=i))
        for r in range(4):
            k=[np.abs(pos[i]-pos[r]) for i in range(4)]; a1=sum(k[i]*aw[i] for i in range(4)); a2=sum(k[i]**2/2*aw[i] for i in range(4)); km=np.maximum.reduce(k); sw_=aw.sum(0)
            crit=sum(F*k[i]*EST_M[cq[i]] for i in range(4))+a1*EST_N[sc]+th*sum(cu[i]*EST_M[cq[i]] for i in range(4))
            t=np.stack([(F*k[i]**2/2+a2+k[i]*a1+th*th/2*(F+sw_)+2*th*km*sw_)*(1+3*km) for i in range(4)])
            z=crit<best*(1-1e-12); best=np.where(z,crit,best); bc=np.where(z,cut,bc); bt=np.where(z,t,bt); bcu=np.where(z,np.stack(cu),bcu)
    for i in range(4): Asec+=np.bincount(cq[i],bt[i],8); Acur+=np.bincount(cq[i],th*bcu[i],8)
    C=np.full(tuple(N),-1,np.int8); C[ix]=bc; CUT[a,b]=C
print('second',Asec.sum(),'curvature',Acur.sum(),'time',round(time.time()-t0,1))
# ---- first order with signs, link type by link type
Afir=np.zeros(8)
posn=lambda m,i,cut:(2. if (m-cut)%4<(i-cut)%4 else 1. if m==i else 0.)
for o in S81:
    for a in range(4):
        o_=np.array(o); cl=int(4*(cr(o[a])==1)+sum(cr(o[j])!=0 for j in range(4) if j!=a))
        part={}; rowsK=[]; Ls=[]
        def col(x,ax):
            return part.setdefault((tuple(int(v) for v in x),ax),len(part))
        for mu in range(4):
            for q in (np.zeros(4,int),e4(mu)):
                y=tuple(int(v) for v in (o_+3*q))
                hit=[i for i,(x,ax) in enumerate(EL[mu]) if ax==a and tuple(int(v) for v in x)==y]
                if not hit: continue
                L=lb(mu,q)
                if not L.any(): continue
                rowsK.append((np.array([col(x-3*q,ax) for x,ax in EL[mu]]),K[hit[0]])); Ls.append(L.reshape(-1))
        sq=[]
        for b in range(4):
            if b==a: continue
            for s_ in (0,1):
                x0=o_-s_*e4(b); A_,B_=min(a,b),max(a,b); four=[(x0,A_),(x0+e4(A_),B_),(x0+e4(B_),A_),(x0,B_)]
                qi=[i for i,(x,ax) in enumerate(four) if ax==a and (x==o_).all()][0]
                C=blk(CUT[A_,B_],x0).reshape(-1)
                if (C<0).all(): continue
                sq.append((qi,[col(x,ax) for x,ax in four],C,[blk(W,x,ax).reshape(-1) for x,ax in four]))
        if not part: continue
        nbl=int(np.prod(nb)); act=np.zeros(nbl,bool)
        for L in Ls: act|=L!=0
        for s in sq: act|=s[2]>=0
        act=np.nonzero(act)[0]
        KK=np.zeros((len(rowsK),len(part)))
        for r,(ci,kv) in enumerate(rowsK): KK[r,ci]+=kv
        acc=-(np.stack([L[act] for L in Ls],1)@KK) if Ls else np.zeros((len(act),len(part)))
        for qi,cols,C,wv in sq:
            C=C[act]; wv=[x[act] for x in wv]; F=sum(SN[i]*wv[i] for i in range(4))
            for m in range(4):
                v=np.zeros(len(act))
                for cut in range(4):
                    z=C==cut
                    if z.any(): v=np.where(z,SN[qi]*SN[m]*(posn(m,qi,cut)*F-sum(SN[i]*posn(m,i,cut)*wv[i] for i in range(4))),v)
                acc[:,cols[m]]+=v
        tot=0.
        np.abs(acc,out=acc)
        for (x,ax),ci in part.items(): tot+=float(acc[:,ci]@blk(H,np.array(x),ax).reshape(-1)[act])
        Afir[cl]+=tot
print('first',Afir.sum(),'time',round(time.time()-t0,1))
# ---- faces: t, second order of the means, violation, multiplier, sums for the lift
D_=1.01*th; e_=1057/54*D_**2; MU=(54*th+99*th*D_+24*th*D_**2)/(1-3*e_)
aW=np.abs(W); fc=[(int(fa[f,4]),fa[f,:4].astype(int)) for f in range(nf)]
def facevals(A):
    """A (site array with 4 directions) on the act links of all faces: [nf,na]"""
    out=np.empty((nf,na)); 
    for mu in range(4):
        s=np.nonzero(fa[:,4]==mu)[0]; c=3*fa[s,:4]
        for i,(x,a) in enumerate(EL[mu]): p=c+x-org; out[s,i]=A[p[:,0],p[:,1],p[:,2],p[:,3],a]
    return out
Hf=facevals(H); Wf=facevals(W)
best=np.zeros(nf)
for _,p in WD: best=np.maximum(best,Hf[:,[idx[l] for l,_ in p]].sum(1))
t_=2*best; kap=t_+t_**2; anyf=(Wf!=0).any(1)|(lam!=0)
Amean=np.zeros(8); np.add.at(Amean,ecl,(np.abs(lam)*t_**2)@np.ones(nf)*MM) if False else None
Amean=np.bincount(ecl,MM*float(np.abs(lam)@t_**2),8)
v0=np.abs(Wf@G0); v1=(np.abs(Wf@K)*Hf).sum(1); v2=t_**2*(np.abs(Wf)@MM); vf=1.01*(v0+v1+v2); VS=vf.sum()
print('v: flat',v0.sum(),'first',v1.sum(),'second',v2.sum(),'VS',VS,'mu',MU)
# ---- block condition
Ablk=np.zeros(8); SS=np.zeros(tuple(N)); inb=np.ones(tuple(N),bool)
for a in range(4):
    lo,hi=3*(blo[a]+1)-1,3*(blo[a]+nb[a]-2)+1; inb&=np.broadcast_to((grid[a]>=lo)&(grid[a]<=hi),tuple(N))
ofs=[np.broadcast_to(cr(grid[a]),tuple(N)) for a in range(4)]; shell=sum(np.abs(x) for x in ofs)
for k in range(1,5):
    T=np.zeros(tuple(N))
    for a in range(4):
        T=np.maximum(T,np.where((ofs[a]==1),sh(SS,-e4(a))+sh(H[...,a],-e4(a)),0)); T=np.maximum(T,np.where((ofs[a]==-1),sh(SS,e4(a))+H[...,a],0))
    SS=np.where((shell==k)&inb,T,SS)
om=np.zeros(tuple(N)); KB=np.abs(GRN@Bm.T); q_=(KB.sum(1)*2*250/249*1.5*th).max()
viol=np.zeros_like(W); dv=np.zeros(tuple(N))
for a in range(4):
    kb=2*np.maximum(SS+H[...,a],sh(SS,e4(a)))+H[...,a]; z=internal[...,a]&inb; viol[...,a]=np.where(z,np.abs(W[...,a])*kb,0); Ablk+=np.bincount(LC[...,a][z],(np.abs(dLV[...,a])*kb)[z],8)
    wi=np.where(z,W[...,a],0); dv+=wi-sh(wi,-e4(a))
dv[(shell==0)]=0; dc=np.abs(dv).max()*GRN.sum(1).max()
vb=np.stack([blk(viol,np.array(z),a) for z,a in BL],-1); nz=vb.any(-1); ab=vb@KB.T+dc*(np.arange(81)!=40); ob=(ab+ab.max(-1,keepdims=True)*q_/(1-q_))*(np.arange(81)!=40)*nz[...,None]
for z,i in at.items():
    st=[int(3*blo[j]+z[j]-org[j]) for j in range(4)]; om[tuple(slice(st[j],st[j]+3*nb[j],3) for j in range(4))]=ob[...,i]
aw2=np.stack([aW[...,a]+om+sh(om,e4(a)) for a in range(4)],-1)
for f in range(nf):
    mu,c=fc[f]
    if vf[f]>0:
        for i in cross: x,a=EL[mu][i]; aw2[tuple(3*c+x-org)+(a,)]+=vf[f]
print('dc',dc,'q',q_,'|w| repaired',aw2.sum(),'time',round(time.time()-t0,1))
Abs2=facevals(aw2)
Y1=Abs2@P2; Ys=np.abs(Wf@KS.T)+(Abs2-np.abs(Wf))@np.abs(KS).T
E1=np.bincount(ecl,Y1.sum(0),8); E1s=np.bincount(ecl,Ys.sum(0),8); E1k=np.bincount(ecl,kap@Y1,8); Amul=MU*(np.bincount(ecl,np.abs(Wf@KS.T).sum(0),8)+E1k)
MW=(Abs2@MM).sum(); TR=np.einsum('i,icd->cd',Abs2.sum(0),P3); miss=Abs2[~anyf].sum()
print('faces without coefficient but with repairs:',miss)
# ---- cubic sums over squares, my own choice of the cut: smallest expectation with constants from the draft's table
sg=np.array([44,40,43,47,74,98,125,150.]); spp=118.
T1=np.zeros((8,8)); T2=np.zeros((8,9)); SW=np.zeros(9); SF=np.zeros(9); SFmax=np.zeros(9)
for a,b in PL:
    ea,eb=e4(a),e4(b); g=lambda A:np.stack([A[...,a],sh(A[...,b],ea),sh(A[...,a],eb),A[...,b]])
    w2=g(aw2); m=(w2!=0).any(0); w2=w2[:,m]; wq=g(W)[:,m]; hq=g(H)[:,m]; cq=g(LC)[:,m].astype(int); sc=sclass(a,b)[m].astype(int)
    F=np.abs((SN[:,None]*wq).sum(0))+(w2-np.abs(wq)).sum(0); best=np.full(F.shape,np.inf); bo=np.zeros(F.shape,int); bq=np.zeros(F.shape); qmx=np.zeros(F.shape)
    for cut in range(4):
        o=[(i+cut)%4 for i in range(4)]; ac=0; pos=[0]*4
        for i in range(4): pos[o[i]]=ac+hq[o[i]]; ac=ac+2*hq[o[i]]
        qm_=np.minimum.reduce([sum(np.abs(wq[i])*np.abs(pos[i]-pos[r]) for i in range(4)) for r in range(4)]); qmx=np.maximum(qmx,qm_)
        ct=(F+qm_)*(sg[cq[o[0]]]*sg[cq[o[1]]]+sg[cq[o[2]]]*sg[cq[o[3]]])+spp*(w2[o[0]]*sg[cq[o[1]]]+w2[o[1]]*sg[cq[o[0]]]+w2[o[2]]*sg[cq[o[3]]]+w2[o[3]]*sg[cq[o[2]]])
        z=ct<best; best=np.where(z,ct,best); bo=np.where(z,cut,bo); bq=np.where(z,qm_,bq)
    FT=F+bq; SW+=np.bincount(sc,w2.sum(0),9); SF+=np.bincount(sc,FT,9); SFmax+=np.bincount(sc,F+qmx,9)
    for cut in range(4):
        z=bo==cut; o=[(i+cut)%4 for i in range(4)]
        for p,q in ((o[0],o[1]),(o[2],o[3])):
            np.add.at(T1,(np.minimum(cq[p],cq[q])[z],np.maximum(cq[p],cq[q])[z]),FT[z]); np.add.at(T2,(cq[q][z],sc[z]),w2[p][z]); np.add.at(T2,(cq[p][z],sc[z]),w2[q][z])
Aobs=np.zeros(8)
if not link:
    L=[(0,0),(0,1),(1,0),(0,1)]; x0=base-org; lk=[(x0,0),(x0+e4(0),1),(x0+e4(1),0),(x0,1)]; hq=np.array([H[tuple(x)+(a,)] for x,a in lk]); cq=[int(LC[tuple(x)+(a,)]) for x,a in lk]; mx=np.zeros(4)
    for cut in range(4):
        o=[(i+cut)%4 for i in range(4)]; ac=0; pos=np.zeros(4)
        for i in range(4): pos[o[i]]=ac+hq[o[i]]; ac+=2*hq[o[i]]
        r=min(range(4),key=lambda r:sum(abs(pos[i]-pos[r])*EST_M[cq[i]] for i in range(4))); mx=np.maximum(mx,np.abs(pos-pos[r]))
    for i in range(4): Aobs[cq[i]]+=mx[i]
A=Afir+Asec+Acur+Amean+Amul+Ablk+RS+Aobs
W8=cls(aw2)
np.savez(sys.argv[3],A=A,Afir=Afir,Asec=Asec,Acur=Acur,Amean=Amean,Amul=Amul,Ablk=Ablk,RS=RS,Aobs=Aobs,VS=VS,MW=MW,MU=MU,TMAX=kap[anyf].max(),LAM=np.abs(lam).sum(),LAMk=np.abs(lam)@kap,W=W8,E1=E1,E1s=E1s,E1k=E1k,T1=T1,T2=T2,SW=SW,SF=SF,SFmax=SFmax,TR=TR)
print('done',round(time.time()-t0,1))
