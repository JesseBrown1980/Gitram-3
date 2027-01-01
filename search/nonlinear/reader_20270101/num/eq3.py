"""second reader, floating point: equation (3) as a whole.  For a curved background in the box of a small witness the vector c_l of the functional
   m -> n.m~(e) - D^2 L[m,w~] + sum lam_f n.Dg_f[m] - sum dlam_v n.b(m)      (the added terms vanish on Z)
is computed with automatic derivatives of group elements; sum over each class of |c_l| must be at most the coefficient A of the program at the same angle.
usage: eq3.py NAME WITNESS OUTPUT_OF_RESPONSE"""
import os,sys; os.environ['XLA_FLAGS']='--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1'
import numpy as np, jax, jax.numpy as jnp, itertools as it
jax.config.update('jax_enable_x64',True)
nm,wf,of=sys.argv[1:4]; ty=nm[0]; raw=np.fromfile(wf,dtype=np.int64); V,nf=int(raw[0]),int(raw[1]); nn=raw[2:6].astype(int); off=raw[6:10].astype(int); ps=int(raw[10]); B=int(raw[11])
w=(raw[16:16+4*V]/2.**32).reshape(V,4); lam=raw[16+4*V:16+4*V+nf]/2.**32; fa=raw[16+4*V+nf:].reshape(nf,6).astype(int)
Ath=np.zeros(8); VS=0
for r in open(of):
    p=r.split()
    if p[0]=='A': Ath[int(p[1])]=int(p[2])/2.**62
    if p[0]=='VS': VS=int(p[1])/2.**32
    if p[0]=='MU': MU=int(p[1])/2.**30
X=np.array(np.unravel_index(np.arange(V),tuple(nn))).T+off; st=np.array([nn[1]*nn[2]*nn[3],nn[2]*nn[3],nn[3],1]); ID=lambda x:((x-off)%nn)@st
E4=np.eye(4,dtype=int); up=[ID(X+E4[a]) for a in range(4)]; x0=np.array({'i':(0,0,0,0),'c':(1,0,0,0),'f':(1,0,0,0),'s':(1,1,0,0),'k':(1,1,0,0)}[ty]); cr=lambda v:(v+1)%3-1
LC=np.stack([4*(cr(X[:,a])==1)+sum((cr(X[:,j])!=0).astype(int) for j in range(4) if j!=a) for a in range(4)],1)
def qm(a,b):
    v=a[...,:1]*b[...,1:]+b[...,:1]*a[...,1:]+jnp.cross(a[...,1:],b[...,1:]); return jnp.concatenate([a[...,:1]*b[...,:1]-(a[...,1:]*b[...,1:]).sum(-1,keepdims=True),v],-1)
cj=lambda a:a*jnp.array([1,-1,-1,-1.])
def ex(v):
    t2=(v*v).sum(-1,keepdims=True); s=jnp.where(t2<1e-10,1.,t2); t=jnp.sqrt(s); return jnp.concatenate([jnp.where(t2<1e-10,1-t2/2,jnp.cos(t)),jnp.where(t2<1e-10,1-t2/6,jnp.sin(t)/t)*v],-1)
def lg(q): n_=jnp.linalg.norm(q[...,1:],axis=-1,keepdims=True); return q[...,1:]*jnp.where(n_>1e-14,jnp.arctan2(n_,q[...,:1])/jnp.maximum(n_,1e-300),1.)
Ad=lambda q,v: qm(qm(q,jnp.concatenate([jnp.zeros(v.shape[:-1]+(1,)),v],-1)),cj(q))[...,1:]
nz=lambda q:q/jnp.linalg.norm(q,axis=-1,keepdims=True)
PL=[(a,b) for a in range(4) for b in range(a+1,4)]
# which squares lie inside the array
INS=np.stack([(X[:,a]+1<off[a]+nn[a])&(X[:,b]+1<off[b]+nn[b]) for a,b in PL],1)
def plaq(U): return jnp.stack([qm(qm(U[:,a],U[up[a],b]),cj(qm(U[:,b],U[up[b],a]))) for a,b in PL],1)
Z=sorted(it.product((-1,0,1),repeat=4),key=lambda z:sum(map(abs,z))); zi={z:i for i,z in enumerate(Z)}
cen=[tuple(c) for c in it.product(*[range((off[a]+1)//3,(off[a]+1)//3+nn[a]//3) for a in range(4)])]; ci={c:i for i,c in enumerate(cen)}; cenx=3*np.array(cen)
def blockmean(U):
    M=[jnp.tile(jnp.array([1.,0,0,0]),(len(cen),1))]
    for z in Z[1:]:
        S=[a for a in range(4) if z[a]]; t=0
        for a in S:
            p=list(z); p[a]=0; x=cenx+np.array(p); q=U[ID(x),a] if z[a]>0 else cj(U[ID(x-E4[a]),a]); t=t+qm(M[zi[tuple(p)]],q)
        M.append(t/len(S))
    return jnp.stack(M)                                            # [z,centre,4]
fs=np.array([ci[tuple(f[:4])] for f in fa]); ft=np.array([ci[tuple(f[:4]+E4[f[4]])] for f in fa]); fmu=fa[:,4]
def Vf(U):
    M=blockmean(U); ZA=np.array(Z); x=cenx[fs][None]+ZA[:,None]; e=E4[fmu][None]; q=qm(qm(U[ID(x),fmu[None]],U[ID(x+e),fmu[None]]),U[ID(x+2*e),fmu[None]]); return qm(qm(M[:,fs],q),cj(M[:,ft])).mean(0)
# radial frames from x0, open box
d=X-x0; lev=abs(d).sum(1)
def frames(U):
    Q=jnp.zeros((V,4)).at[int(ID(x0[None])[0])].set(jnp.array([1.,0,0,0]))
    for k in range(1,lev.max()+1):
        s=np.nonzero(lev==k)[0]; acc=jnp.zeros((len(s),4))
        for a in range(4):
            for sg in (1,-1):
                m=np.sign(d[s,a])==sg
                if m.any(): z=s[m]; p=z-sg*st[a]; acc=acc.at[np.nonzero(m)[0]].add(qm(Q[p],U[p,a] if sg>0 else cj(U[z,a]))*(abs(d[z,a])/k)[:,None])
        Q=Q.at[s].set(acc)
    return nz(Q)
inl=np.stack([X[:,a]+1<off[a]+nn[a] for a in range(4)],1)
# lambda_v
S81=list(it.product((-1,0,1),repeat=4)); at={z:i for i,z in enumerate(S81)}; BL=[(z,a) for z in S81 for a in range(4) if z[a]<1]; Bm=np.zeros((216,81))
for l,(z,a) in enumerate(BL): y=list(z); y[a]+=1; Bm[l,at[z]]=1; Bm[l,at[tuple(y)]]=-1
kp=[i for i in range(81) if i!=40]; GR=np.zeros((81,81)); GR[np.ix_(kp,kp)]=np.linalg.inv((Bm.T@Bm)[np.ix_(kp,kp)])
LV=np.zeros(V); ob=X[ps]
if ty in 'ic':
    for e_,s in ((ob,1.),(ob+E4[0],-1.)):
        o=cr(e_)
        if o.any():
            for z,i in at.items(): LV[ID((e_-o+np.array(z))[None])[0]]+=s*GR[i,at[tuple(o)]]
dLV=np.stack([(LV-LV[up[a]])*(LC[:,a]<4) for a in range(4)],1)
cid=ID(X-cr(X))
def functional(U,n,muv,parts=False):
    Q=frames(U); u=jnp.stack([lg(qm(qm(Q,U[:,a]),cj(Q[up[a]]))) for a in range(4)],1); FR=jnp.stack([qm(ex(u[:,a]/2),Q[up[a]]) for a in range(4)],1)      # m~ = Ad(FR) m
    nb_=jnp.broadcast_to(n,(V,4,3)); wt=Ad(cj(FR),nb_)*w[...,None]; C=nz(Vf(U))
    def grad(a): 
        def lag(a): W=qm(U,ex(a)); return -(plaq(W)[...,0]*INS).sum()-(muv*qm(cj(C),Vf(W))[:,1:]).sum()
        return jax.grad(lag)(a)
    z0=jnp.zeros((V,4,3)); Hw=jax.jvp(grad,(z0,),(wt,))[1]
    g=lambda a: qm(cj(C),Vf(qm(U,ex(a))))[:,1:]
    tgt=ID(cenx[ft]); gv,vj=jax.vjp(g,z0); Lg=vj(lam[:,None]*Ad(cj(Q[tgt]),jnp.broadcast_to(n,(nf,3))))[0]; dgw=jax.jvp(g,(z0,),(wt,))[1]
    M=blockmean(U); QB=jnp.zeros((V,4))
    for i,z in enumerate(Z): QB=QB.at[ID(cenx+np.array(z))].set(nz(M[i]))
    fr=jnp.stack([nz(qm(QB,U[:,a])+QB[up[a]]) for a in range(4)],1); Lb=Ad(cj(qm(Q[cid][:,None],fr)),nb_)*dLV[...,None]
    e=jnp.zeros((V,4,3))
    if ty in 'ic': e=e.at[ps,0].set(Ad(cj(FR[ps,0]),n))
    else:
        for (x,a,s) in ((ob,0,1),(ob+E4[0],1,1),(ob+E4[1],0,-1),(ob,1,-1)): i=ID(x[None])[0]; e=e.at[i,a].add(s*Ad(cj(FR[i,a]),n))
    c=Ad(FR,e-Hw+Lg-Lb)
    return c,u,dgw,plaq(U),Q
def report(name,U,n,rng):
    global RE
    if RE is None:
        f0=np.zeros((V,4,4)); f0[...,0]=1; RE=np.asarray(functional(jnp.array(f0),jnp.array([0.,0,1.]),jnp.zeros((nf,3)))[0])[...,2]; print('residual by class',[round(float(abs(RE)[LC==k].sum()),4) for k in range(8)],'sum',abs(RE).sum(),'A',Ath.round(4),flush=True)
        global RS; RS=np.array([abs(RE)[LC==k].sum() for k in range(8)])
    p1=np.cross(n,[1.,0,0]); p1=p1 if p1@p1>.01 else np.cross(n,[0,1.,0]); p1/=np.linalg.norm(p1); p1=np.cross(p1,n)
    Q=frames(jnp.array(U)); muv=MU*np.asarray(Ad(cj(Q[ID(cenx[ft])]),jnp.broadcast_to(jnp.array(p1),(nf,3))))*(rng.choice([-1,1],size=(nf,1)) if 'waves' in name else 1)
    c,u,dgw,pq,Q=[np.asarray(t) for t in functional(jnp.array(U),jnp.array(n),jnp.array(muv))]; c=c-RE[...,None]*n
    ang=np.arctan2(np.linalg.norm(pq[...,1:],axis=-1),pq[...,0]); ang=(ang*INS).max(); cn=np.linalg.norm(c,axis=-1); cl=np.array([cn[LC==k].sum() for k in range(8)])
    D=np.abs(X-x0).astype(float); hr=0
    for a in range(4):
        q=[D[:,j].copy() for j in range(4)]; q[a]=np.maximum(q[a],abs(X[:,a]+1-x0[a])); t=sum(q[j] for j in range(4) if j!=a); A2=sum(q[j]*q[k] for j in range(4) for k in range(j)); h=1.001*t/2*ang/(1-(A2*ang)**2/2); un=np.linalg.norm(u[:,a],axis=1); m=inl[:,a]&(h>0); hr=max(hr,(un[m]/h[m]).max())
        assert un[inl[:,a]&(h==0)].max(initial=0)<1e-11
    print('%-34s angle 1/%.1f (bound for 1/%d)  without the residual, share of A - residual: %s  all %.3f | largest |u|/h %.3f | sum|Dg w~| / bound %.3f'%(name,1/ang,B,(cl/(Ath-RS)).round(3),cl.sum()/(Ath-RS).sum(),hr,np.linalg.norm(dgw,axis=1).sum()/(VS/1.01)),flush=True)
    return cl
RE=None; RS=None
if __name__=='__main__':
    rng=np.random.default_rng(11)
    def gauge(U): g=np.asarray(nz(jnp.array(rng.normal(size=(V,4))))); return np.stack([np.asarray(qm(qm(jnp.array(g),jnp.array(U[:,a])),cj(jnp.array(g[up[a]])))) for a in range(4)],1)
    def scaled(make):
        s=1.
        for _ in range(8):
            U=make(s); p=np.asarray(plaq(jnp.array(U))); a=(np.arctan2(np.linalg.norm(p[...,1:],axis=-1),p[...,0])*INS).max(); s*=(1/B)/a
        return make(s)
    n=np.array([0.,0,1.])
    flat=np.zeros((V,4,4)); flat[...,0]=1; report('flat, pure gauge',gauge(flat),n,rng) if False else None
    for sgn in ((1,1,1,1,1,1),(1,-1,1,1,-1,1)):
        F=np.zeros((4,4)); 
        for (a,b),s in zip(PL,sgn): F[a,b]=s; F[b,a]=-s
        u=np.zeros((V,4,3)); u[...,0]=.5*(X@F)                     # colour orthogonal to n
        report('abelian constant curvature '+''.join('+' if s>0 else '-' for s in sgn),gauge(scaled(lambda s:np.asarray(ex(jnp.array(s*u/B))))),n,rng)
    # colour of each plane different
    u=np.zeros((V,4,3)); col=rng.normal(size=(6,3)); col/=np.linalg.norm(col,axis=1)[:,None]
    for (a,b),c_ in zip(PL,col): u[:,b]+=.5*X[:,a:a+1]*c_; u[:,a]-=.5*X[:,b:b+1]*c_
    report('a colour for each plane',gauge(scaled(lambda s:np.asarray(ex(jnp.array(s*u/B))))),n,rng)
    for t in range(2):
        u=np.zeros((V,4,3))
        for _ in range(6): k=rng.uniform(-1,1,size=4)*(.3+.5*t); u+=np.cos(X@k+rng.uniform(0,6.3))[:,None,None]*rng.normal(size=(4,3))
        m=rng.normal(size=3); report('random waves %d'%t,gauge(scaled(lambda s:np.asarray(ex(jnp.array(s*u/B))))),m/np.linalg.norm(m),rng)
