# targeted adversary: for one representative link / site / corner of each symmetry class push the exact error of one allowance to its maximum
# conditional gradient: finite-difference gradient (batched), linear maximisation over |curl A|_p <= 1, exact rescaling to the angle delta
import sys,time; sys.path.insert(0,"/home/claude/readers/r134/work")
from form import *
inv=float(sys.argv[1]); seed=int(sys.argv[2]); limit=float(sys.argv[3]); d=1/inv; al=Allow(d,.125,.1,.97); D=al.D; rng=np.random.default_rng(seed)
CURL=np.zeros((P,N)); 
for p in range(P): CURL[p,RING[p]]+=SG
PINV=np.linalg.pinv(CURL.T@CURL)
def lmo(g,it=250,rho=.3):
    g=g/(abs(g).max()+1e-300); Z=np.zeros((P,3)); u=np.zeros((P,3))
    for _ in range(it):
        A=PINV@(g/rho+CURL.T@(Z-u)); c=CURL@A; z=c+u; Z=z/np.maximum(1,norm(z))[:,None]; u=u+c-Z
    return A
PLAN={}
def means_b(U,b):
    if b not in PLAN:
        pl=[]
        for i in sorted(range(len(SITE)),key=lambda i:sum(abs(SITE[i][k]-b[k]) for k in range(4))):
            x=SITE[i]; n=[x[k]-b[k] for k in range(4)]; tot=sum(map(abs,n)); st=[]
            for a in range(4):
                if n[a]>0: y=add(x,a,-1); st.append((abs(n[a])/tot,SI[y],LI[y,a],1))
                elif n[a]<0: y=add(x,a,1); st.append((abs(n[a])/tot,SI[y],LI[x,a],-1))
            pl.append((i,st))
        PLAN[b]=pl
    M=np.zeros((U.shape[0],len(SITE),4)); Uc=qc(U)
    for i,st in PLAN[b]:
        if not st: M[:,i,0]=1; continue
        for w,j,l,s in st: M[:,i]+=w*qm(M[:,j],(U if s>0 else Uc)[:,l])
    return M
def frame_b(U):
    g=U[:,LI[B1,0]][:,None]; M=.5*means_b(U,B1)+.5*qm(np.broadcast_to(g,(len(U),len(SITE),4)),means_b(U,B2)); r=norm(M); Q=M/r[...,None]
    return qm(qm(Q[:,XX],U),qc(Q[:,YY])),r
# vectorised strip variable
sa1=np.zeros(P);sb1=np.zeros(P)
for p,(x,a,b) in enumerate(SQ): sb1[p]=1 if x[b]>=0 else -1; sa1[p]=(1 if x[0]>=(1 if MIDSQ[p] else 2) else -1) if a==0 else (1 if x[a]>=0 else -1)
def Es(V,sa,sb):
    A,B,C,E=[V[:,RING[:,k]] for k in range(4)]; c=np.array([1,-1,-1,-1.]); f=lambda q,s:np.where((s>0)[None,:,None],q,q*c)
    u=f(A,sa);up=f(C,sa); fi=np.where((sa>0)[None,:,None],B,E); se=np.where((sa>0)[None,:,None],E,B); v=f(fi,sb); w=f(se,sb); lo=np.where((sb>0)[None,:,None],u,up); hi=np.where((sb>0)[None,:,None],up,u)
    return (sa*sb)[None,:,None]*(qm(lo,v)-qm(w,hi))
def F_b(V):
    e=Es(V,sa1,sb1); e2=Es(V,np.where(MIDSQ,-sa1,sa1),sb1); return ((e+e2)/2)[...,1:]
C0,C3=(0,0,0,0),(3,0,0,0); SC=np.array([cen(x)==C0 for x in SITE])
def quantities(U,which):
    V,r=frame_b(U); h=qlog(V)
    if which=="frame": return norm(h)/np.maximum(dev*D,1e-300)*(dev>0)
    F=F_b(V)
    if which=="strips": return norm(h-np.einsum('lp,bpk->blk',S_,F))/np.where(al.E>0,al.E,np.inf)
    if which=="corner":
        ring=[V[:,RING[:,0]],V[:,RING[:,1]],qc(V[:,RING[:,2]]),qc(V[:,RING[:,3]])]; out=[]
        for i in range(4):
            L=[ring[(i+1+k)%4] for k in range(4)]; lp=qm(qm(L[0],L[1]),qm(L[2],L[3])); out.append(norm(lp[...,1:]-F)/np.where(al.phi[:,i]>0,d*D*al.phi[:,i],np.inf))
        return np.concatenate(out,1)
    if which=="curl" or which=="pair":
        half=qexp(h/2); hv=[half[:,RING[:,0]],half[:,RING[:,1]],qc(half[:,RING[:,2]]),qc(half[:,RING[:,3]])]; ring=[V[:,RING[:,0]],V[:,RING[:,1]],qc(V[:,RING[:,2]]),qc(V[:,RING[:,3]])]
        hF=np.einsum('lp,bpk->blk',S_,F); acc=[0]*4; ts={}
        for c in range(4):
            o=[(c+k)%4 for k in range(4)]; L=[ring[k] for k in o]; H=[hv[k] for k in o]
            for k,t in zip(o,(ad(qc(qm(H[0],L[1]))),ad(qc(H[1])),ad(H[2]),ad(qm(L[2],H[3])))): acc[k]=acc[k]+t/4; ts[c,k]=t
        if which=="curl":
            return np.concatenate([np.linalg.norm(acc[i]-np.eye(3)-.5*skew(SG[(i-1)%4]*hF[:,RING[:,(i-1)%4]]-SG[(i+1)%4]*hF[:,RING[:,(i+1)%4]]),2,axis=(-2,-1))/np.where(al.ci[:,i]>0,al.ci[:,i],np.inf) for i in range(4)],1)
        PB={}
        for c in range(4):
            o=[(c+k)%4 for k in range(4)]; L=[ring[k] for k in o]; lp=qm(qm(L[2],L[3]),qm(L[0],L[1])); K=np.swapaxes(skew(lp[...,1:]),-1,-2)
            for x in range(4):
                for y in range(x+1,4):
                    i,j=o[x],o[y]; B=.5*np.swapaxes(ts[c,i],-1,-2)@K@ts[c,j]*SG[i]*SG[j]
                    if i<j: PB[i,j]=PB.get((i,j),0)+B
                    else: PB[j,i]=PB.get((j,i),0)+np.swapaxes(B,-1,-2)
        KF=np.swapaxes(skew(F),-1,-2); out=[]
        for i in range(4):
            j=(i+1)%4; s=SG[i]*SG[j]; B=PB[i,j]-s*KF if i<j else PB[j,i]-s*np.swapaxes(KF,-1,-2); out.append(np.linalg.norm(B,2,axis=(-2,-1))/al.pc[:,i])
        return np.concatenate(out,1)
    a,b=means_b(V,C0),means_b(V,C3); Nv=np.where(SC[None,:,None],a,b)
    if which=="site": return norm(Nv[...,1:]-np.einsum('vp,bpk->bvk',TH,F))/np.where(CS>0,CS*d*D,np.inf)
    S=Nv/norm(Nv)[...,None]; half=qexp(h/2); M=qm(S[:,XX],half)+qm(S[:,YY],qc(half)); R=M/norm(M)[...,None]; Ad=ad(R)-np.eye(3)
    if which=="size": return np.linalg.norm(Ad,2,axis=(-2,-1))/np.where(al.ze>0,al.ze,np.inf)
    if which=="rotation": return np.linalg.norm(Ad-skew(np.einsum('lp,bpk->blk',al.T,F)),2,axis=(-2,-1))/np.where(al.ee>0,al.ee,np.inf)
def reps(perms,n):
    seen=set(); out=[]
    for i in range(n):
        if i in seen: continue
        out.append(i); seen|={int(p[i]) for p in perms}
    return out
LP=[p for p,_ in GRP]; lr=reps(LP,N); sr=reps(SQACT,P)
SP=[]
for p,s in GRP:      # site action from the links
    q=np.zeros(len(SITE),int)
    for l in range(N):
        q[XX[l]]=XX[p[l]] if s[l]>0 else YY[p[l]]; q[YY[l]]=YY[p[l]] if s[l]>0 else XX[p[l]]
    SP.append(q)
vr=reps(SP,len(SITE))
T_=[]
T_+=[("strips",l) for l in lr if al.E[l]>0]+[("rotation",l) for l in lr if al.ee[l]>0]+[("site",v) for v in vr if CS[v]>0]+[("frame",l) for l in lr if dev[l]>0]+[("size",l) for l in lr if al.ze[l]>0]
T_+=[("corner",i*P+p) for p in sr for i in range(4) if al.phi[p,i]>0]+[("curl",i*P+p) for p in sr for i in range(4) if al.ci[p,i]>0]+[("pair",i*P+p) for p in sr for i in range(4)]
print("targets",len(T_),flush=True); rng.shuffle(T_) if seed else None
best={}; t0=time.time(); done=0
pts=np.array([x for x,a in LINK],float); ax=np.array([a for x,a in LINK])
for w,i in T_:
    i=int(i)
    if time.time()-t0>limit: break
    done+=1; top=0
    for start in range(2):
        if start: A=rng.normal(size=(N,3))
        else: FF=rng.normal(size=(4,4,3)); FF-=FF.transpose(1,0,2); A=np.einsum('lb,lbk->lk',pts-np.array([1.5,0,0,0]),FF[:,ax].transpose(1,0,2))/2
        s=d*1e-6/angle(qexp(A*1e-6)).max()
        for _ in range(40): s*=d/angle(qexp(A*s)).max()
        A=A*s; v=quantities(qexp(A)[None],w)[0,i]
        for it in range(5):
            # gradient by finite differences, in chunks
            g=np.zeros(3*N); e=1e-5
            for c in range(0,3*N,300):
                k=np.arange(c,min(c+300,3*N)); B=np.repeat(A[None],len(k),0).reshape(len(k),-1); B[np.arange(len(k)),k]+=e; g[k]=(quantities(qexp(B.reshape(len(k),N,3)),w)[:,i]-v)/e
            A2=lmo(g.reshape(N,3)); s=1.
            for _ in range(40): s*=d/angle(qexp(A2*s)).max()
            A2=A2*s; v2=quantities(qexp(A2)[None],w)[0,i]
            if v2<=v*1.002:
                if v2>v: v,A=v2,A2
                break
            v,A=v2,A2
        top=max(top,v)
    if top>best.get(w,(0,))[0]: best[w]=(top,i)
    if done%5==0: print(done,"%.0fs"%(time.time()-t0),{k:round(float(x[0]),4) for k,x in best.items()},flush=True)
print("DONE targets",done,"of",len(T_),{k:(round(float(x[0]),4),x[1]) for k,x in best.items()})
