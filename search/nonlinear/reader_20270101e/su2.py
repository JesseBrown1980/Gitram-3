# my own SU(2) code: fields W = e^b inside, e^{x+s}C across; torus of M blocks per direction (floating point)
import os; os.environ.setdefault("XLA_FLAGS","--xla_cpu_multi_thread_eigen=true")
import numpy as np, jax, jax.numpy as jnp, itertools
jax.config.update("jax_enable_x64",True)
def qm(p,q):
    a0,av=p[...,:1],p[...,1:]; b0,bv=q[...,:1],q[...,1:]
    return jnp.concatenate([a0*b0-jnp.sum(av*bv,-1,keepdims=True),a0*bv+b0*av+jnp.cross(av,bv)],-1)
conj=lambda q:q*jnp.array([1.,-1,-1,-1])
def qexp(v):
    t2=jnp.sum(v*v,-1,keepdims=True); small=t2<1e-10; t=jnp.sqrt(jnp.where(small,1.0,t2))
    return jnp.concatenate([jnp.where(small,1-t2/2+t2*t2/24,jnp.cos(t)),v*jnp.where(small,1-t2/6+t2*t2/120,jnp.sin(t)/t)],-1)
def qlog(q):
    v=q[...,1:]; n2=jnp.sum(v*v,-1,keepdims=True); small=n2<1e-24; n=jnp.sqrt(jnp.where(small,1.0,n2))
    return v*jnp.where(small,1.0,jnp.arctan2(n,q[...,:1])/n)
def Ad(q,v): # q v q*
    a,u=q[...,:1],q[...,1:]; t=2*jnp.cross(u,v); return v+a*t+jnp.cross(u,t)
class Lat:
    def __init__(s,M):
        s.M=M; L=s.L=3*M; g=np.indices((L,)*4).reshape(4,-1).T; s.x=g; s.NS=len(g)
        st=np.array([L**3,L**2,L,1]); s.up=np.stack([((g+np.eye(4,dtype=int)[a])%L)@st for a in range(4)],1)
        s.off=g%3-1; s.B=(g//3)@np.array([M**3,M**2,M,1]); s.NB=M**4
        s.cr=(s.off==1)              # link (s,a) crosses
        bg=np.indices((M,)*4).reshape(4,-1).T; sb=np.array([M**3,M**2,M,1]); s.bg=bg
        s.bup=np.stack([((bg+np.eye(4,dtype=int)[a])%M)@sb for a in range(4)],1)
        # sites of a block in order of offsets
        s.sites=np.zeros((s.NB,81),int); k=(s.off+1)@np.array([27,9,3,1]); s.sites[s.B,k]=np.arange(s.NS); s.k=k
        # shortest path recursion inside a block: order by |z|
        zs=np.array(list(itertools.product((-1,0,1),repeat=4))); s.zs=zs; s.ordr=[np.where(np.abs(zs).sum(1)==n)[0] for n in range(5)]
        # Kinv
        A=np.zeros((81,81)); pw=[27,9,3,1]; s.pw=pw
        E=[]
        for i in range(81):
            for a in range(4):
                if zs[i][a]<1: j=i+pw[a]; A[i,i]+=1;A[j,j]+=1;A[i,j]-=1;A[j,i]-=1; E.append((i,j,a))
        keep=[i for i in range(81) if i!=40]; G=np.zeros((81,81)); G[np.ix_(keep,keep)]=np.linalg.inv(A[np.ix_(keep,keep)]); s.G=jnp.array(G)
        s.planes=[(a,c) for a in range(4) for c in range(a+1,4)]
        s.lk=np.stack([sum((s.off[:,j]!=0).astype(int) for j in range(4) if j!=a)+4*s.cr[:,a] for a in range(4)],1)
        s.sk=np.stack([sum((s.off[:,j]!=0).astype(int) for j in range(4) if j not in(a,c))+3*(s.cr[:,a].astype(int)+s.cr[:,c]) for a,c in s.planes],1)
        s.face=np.stack([4*s.B+a for a in range(4)],1)
    def proj(s,b): # onto Z0
        b=jnp.asarray(b); inn=jnp.array(~s.cr)[...,None]; u=b*inn
        dv=jnp.sum(u,1)
        for a in range(4): dv=dv.at[s.up[:,a]].add(-u[:,a])
        d=dv[s.sites]; ph=jnp.einsum('ij,bjc->bic',s.G,d); p=jnp.zeros((s.NS,3)).at[s.sites].set(ph)
        gr=jnp.stack([p-p[s.up[:,a]] for a in range(4)],1)*inn
        t=jax.ops.segment_sum((b*(1-inn)).reshape(-1,3),s.face.reshape(-1),4*s.NB)/27
        return b-gr-(t[s.face])*(1-inn)
    def field(s,b,C,sh): # sh: (4NB,3)
        inn=jnp.array(~s.cr)[...,None]; one=jnp.array([1.,0,0,0])
        v=b+jnp.where(inn,0.0,sh[s.face]); q=qexp(v); c=jnp.where(inn,one,C.reshape(-1,4)[s.face]); return qm(q,c)
    def means(s,W): # mean of the shortest paths centre->x, by the last step
        M=jnp.zeros((s.NB,81,4)).at[:,40].set(jnp.array([1.,0,0,0]))
        for n in range(1,5):
            i=s.ordr[n]; z=s.zs[i]; ax=np.array([[a for a in range(4) if t[a]] for t in z]); sg=np.take_along_axis(z,ax,1); j=i[:,None]-sg*np.array(s.pw)[ax]
            low=np.where(sg>0,j,i[:,None]); U=W[s.sites[:,low],ax[None]]; U=U*jnp.where(jnp.array(sg>0)[None,...,None],jnp.ones(4),jnp.array([1.,-1,-1,-1]))
            M=M.at[:,i].set(jnp.mean(qm(M[:,j],U),2))
        return M
    def avg(s,W): # V_f, (NB,4,4)
        M=s.means(W).reshape(-1,4); site=jnp.zeros((s.NS,4)).at[s.sites.reshape(-1)].set(M); out=[]
        for a in range(4):
            u1=s.up[:,a]; u2=s.up[u1,a]; u3=s.up[u2,a]
            P=qm(qm(qm(site,W[:,a]),qm(W[u1,a],W[u2,a])),conj(site[u3])); out.append(jax.ops.segment_sum(P,s.B,s.NB)/81)
        return jnp.stack(out,1)
    def gf(s,b,C,sh): V=s.avg(s.field(b,C,sh)); return qm(V,conj(C)).reshape(-1,4)[:,1:]
    def shift(s,b,C,it=12):
        if not hasattr(s,'_st'):
            def st(b,C,sh): V=s.avg(s.field(b,C,sh)); g=qm(V,conj(C)).reshape(-1,4); return sh-g[:,1:]/g[:,:1]
            s._st=jax.jit(st)
        sh=jnp.zeros((4*s.NB,3))
        for _ in range(it): sh=s._st(b,C,sh)
        return sh
    def squares(s,W):
        return jnp.stack([qm(qm(W[:,a],W[s.up[:,a],c]),conj(qm(W[:,c],W[s.up[:,c],a]))) for a,c in s.planes],1)
    def D(s,b,C):
        out=[]
        for a,c in s.planes:
            ca,cc=jnp.array(s.cr[:,a])[:,None],jnp.array(s.cr[:,c])[:,None]; b2=b[s.up[:,a],c]; b3=b[s.up[:,c],a]
            out.append(b[:,a]+jnp.where(ca,Ad(C[s.B,a],b2),b2)-jnp.where(cc,Ad(C[s.B,c],b3),b3)-b[:,c])
        return jnp.stack(out,1)
    def F(s,C):
        cs=jnp.stack([qlog(qm(qm(C[:,a],C[s.bup[:,a],c]),conj(qm(C[:,c],C[s.bup[:,c],a])))) for a,c in s.planes],1)
        return cs[s.B]*jnp.array(s.sk>=6)[...,None], cs
    def action(s,b,C): W=s.field(b,C,s.shift(b,C)); return jnp.sum(1-s.squares(W)[...,0])
    def solve(s,C,tol=1e-13,verbose=0,b0=None):
        C=jnp.asarray(C); b=jnp.zeros((s.NS,4,3)) if b0 is None else b0
        s.setup()
        g0=None
        for it in range(40):
            g=s.proj(s.grad(b,C)); n=float(jnp.sqrt(jnp.sum(g*g))); g0=g0 or n
            if verbose: print("  it",it,"grad",n)
            if n<tol*max(g0,1e-300) or n<1e-15: break
            # CG for H v = -g
            v=jnp.zeros_like(b); r=-g; p=r; rr=jnp.sum(r*r)
            for k in range(60):
                q=s._H(p,C); al=rr/jnp.sum(p*q); v=v+al*p; r=r-al*q; rn=jnp.sum(r*r)
                if rn<1e-10*n*n: break
                p=r+(rn/rr)*p; rr=rn
            b=b+v
        return b,n
    def report(s,b,C):
        W=s.field(b,C,s.shift(b,C)); th=np.linalg.norm(np.array(qlog(s.squares(W))),axis=-1); F,cs=s.F(C); de=float(jnp.max(jnp.linalg.norm(cs,axis=-1)))
        Db=s.D(b,C); r=lambda A,k,ks:np.array([np.max(np.asarray(A)[ks==i]) for i in k])
        return dict(delta=de,theta=r(th,range(9),s.sk)/de,Db=r(jnp.linalg.norm(Db,axis=-1),range(9),s.sk)/de,DbF=r(jnp.linalg.norm(Db+F,axis=-1),range(6,9),s.sk)/de,
            links=r(jnp.linalg.norm(b,axis=-1),range(8),s.lk)/de,avgerr=float(jnp.max(jnp.abs(qm(s.avg(W),conj(C))[...,1:]))))

    def setup(s):
        if hasattr(s,'_H'): return
        def act(b,C,sh): q=s.squares(s.field(b,C,sh)); return 0.5*jnp.sum((q-jnp.array([1.,0,0,0]))**2)
        s._act=jax.jit(act)
        def gr(b,C,sh):
            Sb,Ss=jax.grad(act,(0,2))(b,C,sh)
            J=jnp.stack([jax.jvp(lambda t:s.gf(b,C,t),(sh,),(jnp.tile(jnp.eye(3)[k],(sh.shape[0],1)),))[1] for k in range(3)],-1) # J[f,i,k]
            lam=jnp.linalg.solve(jnp.swapaxes(J,1,2),Ss[...,None])[...,0]
            return Sb-jax.vjp(lambda t:s.gf(t,C,sh),b)[1](lam)[0]
        s._gr=jax.jit(gr)
        s._H=jax.jit(lambda v,C:s.proj(jax.grad(lambda u:0.5*jnp.sum(s.D(u,C)**2))(v)))
    def grad(s,b,C): s.setup(); return s._gr(b,C,s.shift(b,C))
