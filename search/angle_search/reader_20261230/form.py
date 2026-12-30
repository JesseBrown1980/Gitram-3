# Allowances of the note (own code), table reader (own code), certified matrix G and the exact window form X
from win import *
z_=np.load("/home/claude/readers/r134/work/strips.npz"); S_,COST,TH,CS=z_["s"],z_["c"],z_["th"],z_["cs"]; SIDX=SI
INN=~CR
class Allow:
    def __init__(o,delta,r,rho,kappa,mubar=None):
        o.d=d=delta; o.D=D=1.01*d; o.r=r; o.rho=rho; o.kappa=kappa
        kr=site_rad(); kind=lambda x:(min(abs(x[0]-1),abs(x[0]-2)),sum(1 for t in x[1:] if t))
        kv=np.array([kr[kind(x)] for x in SITE]); 
        o.E=np.zeros(N)
        for l,(x,a) in enumerate(LINK):
            if CR[l]: k,j=(kv[XX[l]]+kv[YY[l]])/2,24
            else:
                near=XX[l] if abs(x[a]-(1.5 if a==0 else 0))<abs(add(x,a)[a]-(1.5 if a==0 else 0)) else YY[l]; k,j=kv[near],6
            o.E[l]=COST[l]*D*d+1.01*dev[l]*(k+1.01**2*dev[l]**2/j)*d**3
        # corner bound: corner after ring link i (between i and i+1)
        o.phi=np.zeros((P,4))
        for p,(x,a,b) in enumerate(SQ):
            dv=dev[RING[p]]; two=np.array([dv[i]+dv[(i+1)%4] for i in range(4)])
            if MIDSQ[p]: o.phi[p]=two+G2[p]; continue
            cs=[add(x,a),add(add(x,a),b),add(x,b),x]; f=[abs(c[0]-1.5)+sum(map(abs,c[1:])) for c in cs]; i=int(np.argmin(f))
            o.phi[p]=two; m=min(two[(i+1)%4],two[(i+3)%4]); o.phi[p,i]=o.phi[p,(i+2)%4]=m
        dr=dev[RING]; n,q=np.roll(dr,-1,1),np.roll(dr,1,1); Er=o.E[RING]
        o.ci=(2*dr**2+(dr+2*n)**2+(dr+2*q)**2)*D*D/8+.5*(np.roll(Er,-1,1)+np.roll(Er,1,1))
        o.pc=d*D*(dr+n+o.phi)+d*d              # neighbours i,i+1
        # block frame
        spread=[0,0,.5,19/6,67/6]; nz=np.array([sum(1 for t,c in zip(x,cen(x)) if t!=c) for x in SITE])
        sh=np.array(spread)[nz]*d*d*250/998; o.short=sh
        sig0=abs(TH).sum(1)*d+CS*D*d; o.sig=sig0*(1+1.01*sh); o.sig0=sig0
        o.ee=np.zeros(N); o.ze=np.zeros(N); o.T=TH[XX]+TH[YY]; o.T[CR]=0; o.first=abs(o.T).sum(1)*d; o.rhoR=np.zeros(N)
        for l,(x,a) in enumerate(LINK):
            if CR[l]: continue
            i,j=XX[l],YY[l]; h=dev[l]*D; c=cen(x); ub=.5*sum(1 for k in range(4) if k!=a and x[k]!=c[k])*d*250/249
            lin=(CS[i]+CS[j])*D*d+sum(sig0[k]*1.01*sh[k] for k in (i,j))+(o.sig[i]+o.sig[j])*h*h/8+.26*h*(o.sig[i]**2+o.sig[j]**2)+.5*h*(ub+h)
            rh=(o.first[l]+lin)*(1+ub*ub*10/79); o.rhoR[l]=rh; lin+=rh*ub*ub*10/79
            o.ee[l]=lin+rh*rh/2+rh**3/7; o.ze[l]=o.first[l]+o.ee[l]
        o.mu=(54*d+72*d*d)/(1-7225*d*d/72) if mubar is None else mubar
        o.m=rho*r/(r-rho)*24*d*d*kappa**2; o.f=1-r-d*d/2; o.face=d+2*d*d
        o.v=20/3*d/(1-.5*d*d*2556288/46656)
        # path vectors
        o.mean=np.zeros(N); o.tay=np.zeros(N); o.z0=np.zeros(N); sab=np.zeros((N,N)); o.sq=np.zeros((N,N))
        for ls,sg,w,ar in W.pack:
            Dp=dev[ls].sum(1); n=ls.shape[1]
            for i in range(n):
                np.add.at(o.mean,ls[:,i],w*sg[:,i]); np.add.at(o.tay,ls[:,i],w*Dp**2); np.add.at(o.z0,ls[:,i],w*np.minimum(ar*d,Dp*D))
                for j in range(n):
                    np.add.at(o.sq,(ls[:,i],ls[:,j]),w*sg[:,i]*sg[:,j])
                    if i!=j: np.add.at(sab,(ls[:,i],ls[:,j]),w*sg[:,i]*sg[:,j]*(1 if j<i else -1))
        o.shift=sab                                # Z = sum mean a + sum shift[i,l] h_l x a_i
        o.a_mean=.5*D*D*o.tay+abs(sab)@o.E+o.v*o.z0
        o.a_lin=.5*D*D*o.tay+abs(sab)@o.E
        o.loose=(abs(o.mean)*o.E).sum()
    def quart(o,amp):
        q=np.zeros(N); t=np.zeros(N)
        for ls,sg,w,ar in W.pack:
            Dp=dev[ls].sum(1); Ep=o.E[ls].sum(1); A=amp[ls].sum(1)
            for i in range(ls.shape[1]): np.add.at(q,ls[:,i],w*Dp**2*A); np.add.at(t,ls[:,i],w*Ep*A)
        return q,t
# ---------------------------------------------------------------- symmetries and table
def perm_of(f,axis):
    p=np.zeros(N,int); s=np.zeros(N,int)
    for l,(x,a) in enumerate(LINK):
        u,v=f(x),f(add(x,a)); b=axis(a)
        if v==add(u,b): p[l],s[l]=LI[u,b],1
        else: p[l],s[l]=LI[v,b],-1
    return p,s
def swp(x,i,j): y=list(x); y[i],y[j]=y[j],y[i]; return tuple(y)
GENS=[perm_of(lambda x,j=j: x[:j]+(-x[j],)+x[j+1:],lambda a:a) for j in (1,2,3)]+[perm_of(lambda x,i=i,j=j: swp(x,i,j),lambda a,i=i,j=j:{i:j,j:i}.get(a,a)) for i,j in ((1,2),(2,3))]+[perm_of(lambda x:(3-x[0],)+x[1:],lambda a:a)]
def closure(gens,n):
    e=(tuple(range(n)),(1,)*n); seen={e}; todo=[e]
    for p,s in todo:
        for q,t in gens:
            c=(tuple(int(q[i]) for i in p),tuple(int(a*t[i]) for a,i in zip(s,p)))
            if c not in seen: seen.add(c); todo.append(c)
    return [(np.array(p),np.array(s)) for p,s in todo]
GRP=closure(GENS,N); assert len(GRP)==96
def fill(rows,cols,acts,vals,left=None):
    """one number per signed orbit, first unfilled entry in reading order"""
    m=np.full((rows,cols),np.nan); sym=left is None; vals=iter(vals); L=acts if sym else left
    Lp=np.array([p for p,_ in L]); Ls=np.array([s for _,s in L]); Rp=np.array([p for p,_ in acts]); Rs=np.array([s for _,s in acts]); used=0
    for i in range(rows):
        for j in range(i if sym else 0,cols):
            if not np.isnan(m[i,j]): continue
            a,b,c=Lp[:,i],Rp[:,j],Ls[:,i]*Rs[:,j]
            if sym: a,b=np.minimum(a,b),np.maximum(a,b)
            k=a*cols+b; o=np.argsort(k,kind="stable"); kk=k[o]; cc=c[o]
            bad=np.any((kk[1:]==kk[:-1])&(cc[1:]!=cc[:-1]))
            v=0. if bad else next(vals); used+=not bad
            m[a,b]=v*c
            if sym: m[b,a]=v*c
    assert next(vals,None) is None or True
    return m,used
DIG={c:k for k,c in enumerate("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz+-")}
def unpack(t):
    a=np.array([DIG[c] for c in t]).reshape(-1,3); return (a[:,0]*4096+a[:,1]*64+a[:,2]-131072).astype(float)
def key(x,axes):
    c=[2*x[j]+(1 if j in axes else 0) for j in range(4)]; return abs(c[0]-3),tuple(sorted(abs(t) for t in c[1:]))
# square action
RKEY={frozenset(r):k for k,r in enumerate(RING.tolist())}
SQACT=[np.array([RKEY[frozenset(p[r].tolist())] for r in RING]) for p,_ in GRP]
class Table:
    def __init__(o,path):
        t=dict(l.rstrip("\n").split("|",1) for l in open(path) if l[0]!="#"); o.t=t; nm=lambda k:[int(x) for x in t[k].split()]
        ks=sorted({key(x,(a,b)) for x,a,b in SQ}); o.sq=np.array([dict(zip(ks,nm("squares")))[key(x,(a,b))] for x,a,b in SQ])/1e6
        kl=sorted({key(x,(a,)) for x,a in LINK}); lk=lambda n:np.array([dict(zip(kl,nm(n)))[key(x,(a,))] for x,a in LINK],float)
        o.tau=lk("links")/1e6; o.amp,o.edge,o.lend=lk("amplitudes"),lk("edges"),lk("lends"); o.root=nm("mean amplitude")[0]
        o.r=Fr(*nm("reference")); o.curl=nm("curls"); o.surplus=nm("surplus")[0]/1e11
        # constraint rows: mean, then flat divergence at the 160 noncentral sites
        o.rows=np.zeros((161,N)); o.rows[0]=AL0.mean; k=1; o.site=[]
        for i,x in enumerate(SITE):
            if x==cen(x): continue
            for l in range(N):
                if CR[l]: continue
                if XX[l]==i: o.rows[k,l]=1
                if YY[l]==i: o.rows[k,l]=-1
            o.site.append(i); k+=1
        left=[]
        for p,s in GRP:
            q,u=np.zeros(161,int),np.zeros(161,int)
            im=np.zeros_like(o.rows); im[:,p]=o.rows*s
            for r in range(161):
                e=np.where(np.abs(im[r]-o.rows).max(1)<1e-9)[0]
                if len(e): q[r],u[r]=e[0],1
                else: q[r],u[r]=np.where(np.abs(im[r]+o.rows).max(1)<1e-9)[0][0],-1
            left.append((q,u))
        y,used=fill(161,N,GRP,nm("multipliers"),left); assert used==len(nm("multipliers")); o.y=y/1e6
        # lending
        blk=[l for l in range(N) if not CR[l] and LINK[l][0][0]<=1]; pos={LINK[l]:k for k,l in enumerate(blk)}; nb=len(blk); o.blk=blk
        def act(f,axis):
            p,s=np.zeros(nb,int),np.zeros(nb,int)
            for l,k in pos.items():
                x,a=l; u,v=f(x),f(add(x,a)); b=axis(a)
                if v==add(u,b): p[k],s[k]=pos[u,b],1
                else: p[k],s[k]=pos[v,b],-1
            return p,s
        g4=[act(lambda x,j=j:x[:j]+(-x[j],)+x[j+1:],lambda a:a) for j in range(4)]+[act(lambda x,i=i:swp(x,i,i+1),lambda a,i=i:{i:i+1,i+1:i}.get(a,a)) for i in range(3)]
        full=closure(g4,nb); assert len(full)==384
        e1,e2=pos[(0,0,0,0),0],pos[(-1,0,0,0),0]; small=[g for g in full if g[0][e1]==e1 and g[0][e2]==e2]
        base,used=fill(nb,nb,small,nm("lending")); assert used==len(nm("lending"))
        reps={}
        for g in full: reps.setdefault((g[0][e1],g[0][e2]),g)
        assert len(reps)==8
        def img(m,g): r=np.zeros_like(m); r[np.ix_(g[0],g[0])]=m*np.outer(g[1],g[1]); return r
        q=8*base-sum(img(base,g) for g in reps.values()); o.lendsum=abs(sum(img(q,g) for g in reps.values())).max(); q/=1e6
        full_=np.zeros((N,N)); full_[np.ix_(blk,blk)]=q
        pm,sm=perm_of(lambda x:(3-x[0],)+x[1:],lambda a:a); full_+=(lambda m:(lambda r:(r.__setitem__(np.ix_(pm,pm),m*np.outer(sm,sm)),r)[1])(np.zeros((N,N))))(full_.copy()); o.q=full_
        o.de=o.rows[1:].T@o.y[1:]
        # classes
        o.cls=np.full(P,-1); o.orb=[]
        for r in range(P):
            if o.cls[r]>=0: continue
            im={}
            for g in range(96): im.setdefault(SQACT[g][r],g)
            for k in im: o.cls[k]=len(o.orb)
            o.orb.append((r,im,[GRP[g] for g in range(96) if SQACT[g][r]==r]))
        assert len(o.orb)==15
    def split(o,name,grp):
        d=np.array([int(x) for x in o.t["scale "+name].split()],float); u=unpack(o.t[name]); r,used=fill(N,N,grp,u); assert used==len(u),(name,used,len(u))
        return np.outer(d,d)*r/1e5/1e11
AL0=Allow(1/36,.125,.1,.97)
def buildG(T,al,parts=False):
    f=al.f; flat=np.zeros((N,N)); 
    for p in range(P): flat[np.ix_(RING[p],RING[p])]+=f*T.sq[p]*np.outer(SG,SG)
    G=flat+T.q+T.de+T.de.T+np.outer(al.mean,T.y[0])+np.outer(T.y[0],al.mean)-np.diag(T.tau)
    v=T.amp; dg=np.zeros(N); low=np.zeros((N,N))
    for p in range(P):
        R=RING[p]; s=T.sq[p]; u=T.curl[T.cls[p]]; c=f*s*al.ci[p]
        low[np.ix_(R,R)]+=np.outer(SG,SG)*(c*v[R]).sum()/u; np.add.at(dg,R,c*u/v[R])
        for i in range(4):
            a,b,o=R[i],R[(i+1)%4],R[(i+2)%4]; pc=s*al.pc[p,i]/2
            dg[a]+=pc*v[b]/v[a]; dg[b]+=pc*v[a]/v[b]; dg[a]+=s*al.d**2*v[o]/v[a]
    qq,tt=al.quart(v); dg+=al.mu*(.5*al.D**2*qq+tt)/v
    low+=al.mu*(2942/81*al.D**2+al.loose)*al.sq
    dg+=al.a_mean*T.root/v; low+=(al.a_mean*v).sum()/T.root*np.outer(T.y[0],T.y[0])
    for l,(x,a) in enumerate(LINK):
        if CR[l]: dg[l]+=al.face*sum(1 for t in x[1:] if abs(t)==1)
    I=INN
    dg[I]+=al.m/8+al.ee[I]*(T.edge[I]+T.lend[I])/v[I]; dg[I]+=(al.ze*(abs(T.q)@(al.ze*v)))[I]/v[I]
    c1=np.where(I,al.ee*v/T.edge,0); c2=np.where(I,al.ee*v/T.lend,0)
    low+=T.de.T@(c1[:,None]*T.de)+T.q.T@(c2[:,None]*T.q)
    G=G-low-np.diag(dg); G0=G.copy(); T.Sp=[];T.Tp=[]
    for k,(r,im,st) in enumerate(T.orb):
        s1=T.split("plaquette %d"%k,st); s2=T.split("pair %d"%k,st); T.Sp.append(s1); T.Tp.append(s2); c=al.d*s1+s2
        for g in im.values():
            p,s=GRP[g]; m=np.zeros((N,N)); m[np.ix_(p,p)]=c*np.outer(s,s); G-=m
    T.SM=T.split("multiplier",GRP); G-=T.SM
    return (G,G0,flat,dg,low) if parts else G
# ---------------------------------------------------------------- the exact window form for a field U
def sym3(M): return .5*(M+M.T)
def blkadd(X,i,j,B): X[3*i:3*i+3,3*j:3*j+3]+=B
def exact(U,T,al,mu=None,want=False):
    """matrix (3N x 3N) of the exact left side, midpoint window velocities; mu: vector in R^3 (window frame of the target centre)"""
    V,r,Q=frame(U); h=qlog(V); half=qexp(h/2); X=np.zeros((3*N,3*N)); info={}
    # squares
    A2,Am=ad(half),ad(qc(half)); full=ad(V)
    ring=[V[RING[:,0]],V[RING[:,1]],qc(V[RING[:,2]]),qc(V[RING[:,3]])]
    hv=[half[RING[:,0]],half[RING[:,1]],qc(half[RING[:,2]]),qc(half[RING[:,3]])]
    Fs=np.zeros((P,12,12)); S2=np.zeros((P,12,12))
    for c in range(4):
        o=[(c+k)%4 for k in range(4)]; L=[ring[k] for k in o]; H=[hv[k] for k in o]
        # carry to the corner between second and third letter: first letter forward through half of itself and all of the second
        t1=ad(qc(qm(H[0],L[1]))); t2=ad(qc(H[1])); t3=ad(H[2]); t4=ad(qm(L[2],H[3]))
        w=np.zeros((P,3,12)); ts=[t1,t2,t3,t4]
        for k in range(4): w[:,:,3*o[k]:3*o[k]+3]=SG[o[k]]*ts[k]
        Fs+=np.einsum('pki,pkj->pij',w,w)/4
        if c==0:
            lp=qm(qm(L[2],L[3]),qm(L[0],L[1])); S2+=np.einsum('p,pki,pkj->pij',lp[:,0],w,w); K=skew(lp[:,1:])
            for i in range(4):
                for j in range(i+1,4):
                    Ti,Tj=np.zeros((P,3,12)),np.zeros((P,3,12)); Ti[:,:,3*o[i]:3*o[i]+3]=SG[o[i]]*ts[i]; Tj[:,:,3*o[j]:3*o[j]+3]=SG[o[j]]*ts[j]
                    M=np.einsum('pai,pab,pbj->pij',Ti,-skew(lp[:,1:]).transpose(0,2,1)*1.,Tj)      # Phi.(x x y) = x^T (skew(-Phi))... see test
                    M=np.einsum('pai,pab,pbj->pij',Ti,skew(lp[:,1:]).transpose(0,2,1),Tj)
                    S2+=(M+M.transpose(0,2,1))
    info["Fs"],info["S2"]=Fs,S2; Kp=S2-al.r*Fs if hasattr(al,'r') else S2
    idx=(3*RING[:,:,None]+np.arange(3)).reshape(P,12)
    np.add.at(X,(idx[:,:,None],idx[:,None,:]),T.sq[:,None,None]*Kp)
    # path mean: V, first variation, second variation paired with C mu
    Vm=np.zeros(4); Z=np.zeros((4,3*N)); wq=[]
    for ls,sg,w,ar in W.pack:
        n=ls.shape[1]; pre=np.zeros((len(ls),4)); pre[:,0]=1; ads=[]
        for i in range(n):
            f=np.where(sg[:,i:i+1]>0,1,-1); lh=qexp(h[ls[:,i]]*f/2); mid=qm(pre,lh); ads.append(ad(mid)*sg[:,i][:,None,None]); pre=qm(mid,lh)
        Vm+=(w[:,None]*pre).sum(0); wq.append((pre,ads))
        # x P for x = Ad(p) a : (x)(P0+Pv) = -x.Pv + x P0 + x cross Pv
        for i in range(n):
            M=np.zeros((len(ls),4,3)); M[:,0]=-np.einsum('p,pj->pj',np.ones(len(ls)),np.einsum('pa,paj->pj',pre[:,1:],ads[i]))
            M[:,1:]=pre[:,0][:,None,None]*ads[i]-np.einsum('pab,pbj->paj',skew(pre[:,1:]),ads[i])
            for j in range(3): 
                for k in range(4): np.add.at(Z[k],3*ls[:,i]+j,w*M[:,k,j])
    info["V"],info["Z"]=Vm,Z; v=Vm[1:]/Vm[0]; inv=np.linalg.inv(np.eye(3)-skew(v)); R0=Z[1:]-np.outer(inv@v,Z[0]); info["R0"]=R0; info["v"]=v
    y0=np.kron(T.y[0],np.eye(3)); X+=y0.T@R0+R0.T@y0
    C=Vm/norm(Vm); info["C"]=C
    def pairform(mu):
        q=qm(C,np.r_[0,mu]); Y=np.zeros(9*N*N)
        for (ls,sg,w,ar),(PP,ads) in zip(W.pack,wq):
            n=ls.shape[1]; q1=qm(np.broadcast_to(q,PP.shape),qc(PP)); K=skew(q1[:,1:]).transpose(0,2,1)      # x^T K y = q'.(x cross y)
            for i in range(n):
                for j in range(i,n):
                    if i==j: B=-q1[:,0][:,None,None]*np.eye(3)
                    else: B=2*np.einsum('pab,pbc,pad->pdc',K,ads[j],ads[i])-2*q1[:,0][:,None,None]*np.einsum('pab,pac->pbc',ads[i],ads[j])
                    B=B*w[:,None,None]; k=((3*ls[:,i][:,None,None]+np.arange(3)[None,:,None])*3*N+3*ls[:,j][:,None,None]+np.arange(3)[None,None,:])
                    Y+=np.bincount(k.ravel(),B.ravel(),9*N*N)
        Y=Y.reshape(3*N,3*N); return .5*(Y+Y.T)
    # block conditions and lending
    Nv=np.zeros((len(SITE),4)); 
    for c0 in ((0,0,0,0),(3,0,0,0)):
        M=base_means(V,c0)
        for i,x in enumerate(SITE):
            if cen(x)==c0: Nv[i]=M[i]
    S=Nv/norm(Nv)[:,None]; M=.5*(qm(S[XX],half)+qm(S[YY],qc(half))); Rm=norm(M); R=M/Rm[:,None]; info["N"],info["S"],info["R"],info["Mabs"]=Nv,S,R,Rm
    Rb=ad(R); Rb[CR]=0; BB=np.zeros((3*N,3*N))
    for l in range(N): BB[3*l:3*l+3,3*l:3*l+3]=Rb[l]
    K3=np.kron(T.de.T,np.eye(3))@BB; X+=K3+K3.T; X+=BB.T@np.kron(T.q,np.eye(3))@BB
    dg=-T.tau.copy(); 
    for l,(x,a) in enumerate(LINK):
        dg[l]-=al.face*sum(1 for t in x[1:] if abs(t)==1) if CR[l] else al.m/8
    X+=np.diag(np.repeat(dg,3)); info["h"],info["r"],info["V'"]=h,r,V
    if mu is not None: X-=pairform(mu)
    return X,info,pairform
