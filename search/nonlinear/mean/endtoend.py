# usage: endtoend.py name x0 x1 x2 x3 WITNESS   (witness: ./response 3000 2 name WITNESS; centre of the frames as printed)
# floating-point test (not evidence): the comparison of curved and flat response, all pieces together, on a random curved background of the 12^4 torus
import numpy as np, sys, time, itertools
import os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import words as Wd
def qm(a,b):
    r=np.empty(np.broadcast(a,b).shape); r[...,0]=a[...,0]*b[...,0]-(a[...,1:]*b[...,1:]).sum(-1); r[...,1:]=a[...,:1]*b[...,1:]+b[...,:1]*a[...,1:]+np.cross(a[...,1:],b[...,1:]); return r
cj=lambda a:a*np.array([1,-1,-1,-1.])
def ex(v): t=np.linalg.norm(v,axis=-1,keepdims=True); return np.concatenate([np.cos(t),np.sinc(t/np.pi)*v],-1)
def lg(q): s=np.linalg.norm(q[...,1:],axis=-1,keepdims=True); t=np.arctan2(s,q[...,:1]); return q[...,1:]*np.where(s>1e-12,t/np.maximum(s,1e-300),1)
def ad(q,v): return qm(qm(q,np.concatenate([np.zeros(v.shape[:-1]+(1,)),v],-1)),cj(q))[...,1:]
S=12; T=S**4; XT=np.array(np.unravel_index(np.arange(T),(S,)*4)).T; ti=lambda x:((x[...,0]%S)*S**3+(x[...,1]%S)*S**2+(x[...,2]%S)*S+x[...,3]%S)
E=[];Eidx={}
for y in itertools.product(range(-1,5),(-1,0,1),(-1,0,1),(-1,0,1)):
    for a in range(4):
        if y[a]+1>(1 if a else 4): continue
        Eidx[y,a]=len(E); E.append((y,a))
Ey=np.array([e[0] for e in E]); Ea=np.array([e[1] for e in E]); WORDS=[(w,[(Eidx[e],s) for e,s in p]) for w,p in Wd.words()]
G0=np.zeros(459); KS=np.zeros((459,459))
for w,p in WORDS:
    for e,s in p: G0[e]+=w*s
for (e,f),v in Wd.ks.items(): KS[Eidx[e],Eidx[f]]=v
K=KS-np.outer(G0,G0)
nm=sys.argv[1]; x0=np.array([int(t) for t in sys.argv[2:6]])
raw=np.fromfile(sys.argv[6],dtype=np.int64); hd=raw[:16]; V,nf=int(hd[0]),int(hd[1]); nn=hd[2:6]; off=hd[6:10]; ps=int(hd[10]); w=(raw[16:16+4*V]/2.0**32).reshape(V,4); lam=raw[16+4*V:16+4*V+nf]/2.0**32; fa=raw[16+4*V+nf:].reshape(nf,6)
st=np.array([nn[1]*nn[2]*nn[3],nn[2]*nn[3],nn[3],1]); X=np.array(np.unravel_index(np.arange(V),tuple(nn))).T+off
def flinks(c,mu,site):
    p=[mu if k==0 else (0 if k==mu else k) for k in range(4)]; Y=np.zeros((459,4),int)
    for k in range(4): Y[:,p[k]]=Ey[:,k]
    return 4*site(Y+3*np.array(c))+np.array([p[a] for a in Ea])
def run(scale,seed=3):
    rng=np.random.default_rng(seed); u=np.zeros((T,4,3))
    for _ in range(6):
        k=rng.integers(-1,2,size=4); ph=rng.uniform(0,2*np.pi); u+=(np.cos(2*np.pi*(XT@k)/S+ph)[:,None,None]*rng.normal(size=(4,3)))
    u*=scale; const=np.array([.3,.2,-.25,.4])[:,None]*np.array([0,.6,.8]); U=qm(ex(np.broadcast_to(const,(T,4,3))),ex(u)); gt=ex(rng.normal(size=(T,3))*2)
    for a in range(4): Y=XT.copy(); Y[:,a]+=1; U[:,a]=qm(qm(gt,U[:,a]),cj(gt[ti(Y)]))
    up=[ti(XT+np.eye(4,dtype=int)[a]) for a in range(4)]; ang=0
    for a in range(4):
        for b in range(a+1,4): h=qm(qm(U[:,a],U[up[a],b]),cj(qm(U[:,b],U[up[b],a]))); ang=max(ang,np.arccos(np.clip(h[:,0],-1,1)).max())
    # first derivative of the averages at U, all faces
    blocks=np.array(list(itertools.product(range(4),repeat=4))); faces=[(tuple(c),mu) for mu in range(4) for c in blocks]; FT=np.array([flinks(c,mu,ti) for c,mu in faces]); UF=U.reshape(-1,4)[FT]; n=len(faces)
    Vf=np.zeros((n,4)); 
    for wt,p in WORDS:
        q=np.tile([1.,0,0,0],(n,1))
        for e,s in p: q=qm(q,UF[:,e] if s>0 else cj(UF[:,e]))
        Vf+=wt*q
    C=Vf/np.linalg.norm(Vf,axis=1,keepdims=True); DG=np.zeros((n,459,3,3)); bas=np.concatenate([np.zeros((3,1)),np.eye(3)],1)
    for wt,p in WORDS:
        pre=[cj(C)]
        for e,s in p: pre.append(qm(pre[-1],UF[:,e] if s>0 else cj(UF[:,e])))
        tot=pre[-1]
        for i,(e,s) in enumerate(p):
            A=pre[i+1] if s>0 else pre[i]        # U e^z forward: insertion after the link; backward e^-z U^-1: before
            R=qm(cj(A),tot)
            for c in range(3): DG[:,e,:,c]+=wt*s*qm(qm(A,bas[c]),R)[:,1:]
    # a random field that obeys both conditions
    m=rng.normal(size=(T,4,3)); site=lambda x:x
    crl=np.nonzero((Ey[:,0]==1)&(Ea==0))[0]
    # block condition in block frames: B* T_U m = 0 inside blocks, frames = normalised sums over shortest paths from the centre
    cr=lambda v:((v+1)%3)-1
    o=cr(XT); cen=ti(XT-o); QB=np.zeros((T,4)); QB[:,0]=(o==0).all(1)
    for sh in range(1,5):
        sel=np.nonzero(abs(o).sum(1)==sh)[0]; acc=np.zeros((len(sel),4))
        for a in range(4):
            for sg in (1,-1):
                z=o[sel,a]==sg; s_=sel[z]; prev=XT[s_].copy(); prev[:,a]-=sg; pi=ti(prev); Uu=U[pi,a] if sg>0 else cj(U[s_,a]); acc[z]+=qm(QB[pi],Uu)/sh
        QB[sel]=acc
    QB/=np.linalg.norm(QB,axis=1,keepdims=True)
    fr=np.zeros((T,4,4)); inte=np.stack([o[:,a]<1 for a in range(4)],1)
    for a in range(4): t=qm(QB,U[:,a])+QB[up[a]]; fr[:,a]=t/np.linalg.norm(t,axis=1,keepdims=True)
    Tm=ad(fr,m)*inte[...,None]          # velocity seen from the block centre
    # repair the block condition by one common correction: m -> m + frame^-1 (B om) with (flat) B; iterate since B*T(T^-1 B om) = B*B om exactly
    def div(t): r=np.zeros((T,3)); 
    r=np.zeros((T,3))
    for a in range(4): r+=Tm[:,a]; np.add.at(r,up[a],-Tm[:,a])
    r[(o==0).all(1)]=0; om=np.zeros((T,3))
    pp=r.copy(); rr=(r*r).sum()
    def lap(om):
        q=np.zeros((T,3))
        for a in range(4): g=(om-om[up[a]])*inte[:,a,None]; q+=g; np.add.at(q,up[a],-g)
        q[(o==0).all(1)]=0; return q
    for _ in range(300):
        q=lap(pp); al=rr/(pp*q).sum(); om+=al*pp; r-=al*q; r2=(r*r).sum(); 
        if r2<1e-26: break
        pp=r+r2/rr*pp; rr=r2
    for a in range(4): m[:,a]-=ad(cj(fr[:,a]),(om-om[up[a]])*inte[:,a,None])
    # mean condition: change the 27 crossing links of each face by a common vector (per face 3x3)
    mf=m.reshape(-1,3); g=np.einsum('fecd,fed->fc',DG,mf[FT]); 
    for f in range(n): v=np.linalg.solve(DG[f,crl].sum(0),-g[f]); mf[FT[f,crl]]+=v
    print('  largest angle 1/%.0f; averages kept to %.1e'%(1/ang,abs(np.einsum('fecd,fed->fc',DG,mf[FT])).max()))
    # radial frames on the covering box
    d=X-x0; Q=np.zeros((V,4)); lev=abs(d).sum(1); Q[lev==0,0]=1; UL=U[ti(X)]; loc=lambda x:(x-off)@st
    for sh in range(1,lev.max()+1):
        sel=np.nonzero(lev==sh)[0]; acc=np.zeros((len(sel),4))
        for a in range(4):
            for sg in (1,-1):
                z=np.sign(d[sel,a])==sg; s_=sel[z]; pi=s_-sg*st[a]; Uu=UL[pi,a] if sg>0 else cj(UL[s_,a]); acc[z]+=qm(Q[pi],Uu)*(abs(d[s_,a])/sh)[:,None]
        Q[sel]=acc
    nq=np.linalg.norm(Q,axis=1); Q/=nq[:,None]
    ok=np.stack([X[:,a]+1<nn[a]+off[a] for a in range(4)],1); u_=np.zeros((V,4,3)); mt=np.zeros((V,4,3)); ml=m[ti(X)]
    hmax=-1
    for a in range(4):
        s_=np.nonzero(ok[:,a])[0]; y=s_+st[a]; u_[s_,a]=lg(qm(qm(Q[s_],UL[s_,a]),cj(Q[y]))); mt[s_,a]=ad(qm(ex(u_[s_,a]/2),Q[y]),ml[s_,a]); hh=.5*sum(abs(d[s_,j]) for j in range(4) if j!=a)*ang; near=lev[s_]<=6; hmax=max(hmax,(np.linalg.norm(u_[s_,a],axis=1)-hh*1.001/(1-.5*(12*ang)**2))[near].max())
    n3=np.array([.36,.48,.8]); L0=ps
    exact=0; first=0; curv=0; hw=0; sn=(1,1,-1,-1)
    for a in range(4):
        for b in range(a+1,4):
            s_=np.nonzero(ok[:,a]&ok[:,b])[0]; L=((s_,a),(s_+st[a],b),(s_+st[b],a),(s_,b)); W=[w[l] for l in L]; act=(abs(W[0])+abs(W[1])+abs(W[2])+abs(W[3]))>0; L=[(l[0][act],l[1]) for l in L]; W=[w[l] for l in L]; M=[mt[l] for l in L]; uu=[u_[l] for l in L]
            # exact second derivative of the square in the frames: positions along the loop from the corner s
            g=np.tile([1.,0,0,0],(len(W[0]),1)); xm=[];xw=[]
            for i in range(4):
                hlf=ex(sn[i]*uu[i]/2); g=qm(g,hlf); xm.append(sn[i]*ad(g,M[i])); xw.append(sn[i]*ad(g,W[i][:,None]*n3)); g=qm(g,hlf)
            pm,pw=sum(xm),sum(xw); h=g[:,1:]; e=(g[:,0]*(pm*pw).sum(1)); 
            for i in range(4):
                for j in range(i+1,4): e=e+(h*(np.cross(xm[i],xw[j])+np.cross(xw[i],xm[j]))).sum(1)
            exact+=e.sum(); F=sum(sn[i]*W[i] for i in range(4)); hw+=(F*(sum(sn[i]*M[i] for i in range(4))@n3)).sum()
            for q in range(4):
                for l in range(4):
                    c=(2 if l<q else 1 if l==q else 0)*F*sn[q]*sn[l]-sum(sn[q]*sn[i]*sn[l]*(2 if l<i else 1 if l==i else 0)*W[i] for i in range(4)); first+=(c*(np.cross(uu[l],M[q])@n3)).sum()
                cu=sn[q]*sum((1 if k>q else -1)*sn[k]*W[k] for k in range(4) if k!=q); curv+=(cu*(h*np.cross(M[q],n3)).sum(1)).sum()
    FL=np.array([flinks(f[:4],f[4],loc) for f in fa]); full=lam!=0; mt_=mt.reshape(-1,3); uf=u_.reshape(-1,3); Kp=0; Gp=0; vio=np.zeros(nf)
    for f in np.nonzero(full)[0]:
        l=FL[f]; Kp+=lam[f]*(np.cross(K@uf[l],mt_[l])@n3).sum(); Gp+=lam[f]*(G0@(mt_[l]@n3))
    target=mt[ps,0]@n3
    # H0 w0 = e + G^T lam + remainder : use the exact flat quantity hw instead of the residual
    print('  square part: exact %.6f flat %.6f first %.2e curvature %.2e left %.2e'%(exact,hw,first,curv,exact-hw-first-curv))
    print('  largest link log minus its bound h: %.2e (must not be positive)'%hmax); print('  averages: sum lam G(n.m) %.3e, first-order formula %.3e, left %.2e'%(Gp,-Kp,Gp+Kp)); return exact-hw-first-curv,Gp+Kp,first+curv,Kp
r=[run(s) for s in (.0016,.0008)]
print('halving the background: left-overs fall by',[round(abs(a/b),2) for a,b in zip(r[0][:2],r[1][:2])],'(4 expected); first-order terms by',[round(a/b,2) for a,b in zip(r[0][2:],r[1][2:])],'(2 expected)')
