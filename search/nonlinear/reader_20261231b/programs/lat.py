"""own lattice code, side 6 (coarse side 2) or 12, SU(2) as unit quaternions; blocks = centre (multiples of 3) +- 1.  Floating point."""
import os
os.environ.setdefault('XLA_FLAGS','--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1')
import numpy as np, itertools as it, jax, jax.numpy as jnp
import scipy.linalg as sl, scipy.sparse as sp, scipy.sparse.linalg as sla
jax.config.update('jax_enable_x64',True)
def qm(p,q):
    a,b,c,d=(p[...,i] for i in range(4)); e,f,g,h=(q[...,i] for i in range(4))
    return jnp.stack([a*e-b*f-c*g-d*h,a*f+b*e+c*h-d*g,a*g-b*h+c*e+d*f,a*h+b*g-c*f+d*e],-1)
def qc(p): return p*jnp.array([1.,-1,-1,-1])
def nrm(p): return p/jnp.sqrt(jnp.sum(p*p,-1,keepdims=True))
def qexp(a):
    t2=jnp.sum(a*a,-1,keepdims=True); small=t2<1e-8; s=jnp.where(small,1.,t2); t=jnp.sqrt(s)
    return jnp.concatenate([jnp.where(small,1-t2/2+t2*t2/24,jnp.cos(t)),jnp.where(small,1-t2/6+t2*t2/120,jnp.sin(t)/t)*a],-1)
def im(p): return p[...,1:]
def Rm(q):
    """3x3 matrix of Ad(q)"""
    q=np.asarray(q); w,x,y,z=(q[...,i] for i in range(4))
    return np.stack([np.stack([1-2*(y*y+z*z),2*(x*y-w*z),2*(x*z+w*y)],-1),np.stack([2*(x*y+w*z),1-2*(x*x+z*z),2*(y*z-w*x)],-1),np.stack([2*(x*z-w*y),2*(y*z+w*x),1-2*(x*x+y*y)],-1)],-2)
class Lat:
    def __init__(s,N):
        s.N=N; s.sites=list(it.product(range(N),repeat=4)); s.id={x:i for i,x in enumerate(s.sites)}; s.V=len(s.sites); s.E=4*s.V
        X=np.array(s.sites); s.X=X
        def sh(d): return np.array([s.id[tuple(v)] for v in (X+np.array(d))%N])
        e=np.eye(4,dtype=int); s.f=[sh(e[a]) for a in range(4)]; s.b=[sh(-e[a]) for a in range(4)]
        s.centres=np.array([i for i,x in enumerate(s.sites) if all(t%3==0 for t in x)]); s.nc=len(s.centres)
        # offset tables: site index of centre + z
        s.Z=list(it.product((-1,0,1),repeat=4)); s.zi={z:k for k,z in enumerate(s.Z)}
        s.at=np.stack([sh(z)[s.centres] for z in s.Z])       # [z,centre]
        s.fc=np.stack([sh(3*e[a])[s.centres] for a in range(4)]); inv={c:k for k,c in enumerate(s.centres)}; s.cn=np.array([[inv[i] for i in r] for r in s.fc])   # [axis,centre] neighbour centre index
        s.off=(X+1)%3-1                                       # position in the block
        s.block=np.array([inv[s.id[tuple((x-o)%N)]] for x,o in zip(X,s.off)])
        s.internal=np.stack([s.off[:,a]<1 for a in range(4)],1).reshape(-1)     # link (x,a) flattened 4x+a
        s.order=sorted(s.Z,key=lambda z:sum(map(abs,z)))
        s.sh=lambda d:sh(d); s.tables(); s.pa,s.pb=map(np.array,zip(*it.combinations(range(4),2))); s.f1=np.stack([s.f[a] for a in s.pa],1); s.f2=np.stack([s.f[b] for b in s.pb],1)
    def plaq(s,U):
        return qm(qm(U[:,s.pa],U[s.f1,s.pb]),qc(qm(U[:,s.pb],U[s.f2,s.pa])))
    def S(s,U): return jnp.sum(1-s.plaq(U)[...,0])
    def link(s,U,x,a,sg):
        return U[x,a] if sg>0 else qc(U[s.b[a][x],a])
    def tables(s):
        """vectorised path recursion: per shell the (parent, link site, axis, sign, child) lists, sites in shell order"""
        s.pos={z:k for k,z in enumerate(s.order)}; s.lev=[]
        for k in range(1,5):
            zs=[z for z in s.order if sum(map(abs,z))==k]; par,xs,ax,sg=[],[],[],[]
            for z in zs:
                supp=[a for a in range(4) if z[a]]
                for a in (supp*12)[:12]:                       # 12 = common multiple of 1..4: every predecessor with equal weight
                    w=list(z); w[a]=0; w=tuple(w); x=s.at[s.zi[w]]; par.append(s.pos[w]); ax.append(a); sg.append(z[a])
                    xs.append(x if z[a]>0 else s.b[a][x])
            s.lev.append((np.array(par),np.array(xs),np.array(ax)[:,None],np.array(sg)[:,None,None],len(zs)))
        s.ato=np.stack([s.at[s.zi[z]] for z in s.order])       # [z in shell order, centre]
    def blockmeans(s,U):
        """M[z,centre]: mean of the shortest paths centre -> centre+z, z in shell order"""
        M=jnp.tile(jnp.array([1.,0,0,0]),(1,s.nc,1))
        for par,xs,ax,sg,n in s.lev:
            q=U[xs,ax]; q=jnp.where(jnp.array(sg)>0,q,qc(q))
            M=jnp.concatenate([M,qm(M[par],q).reshape(n,12,s.nc,4).mean(1)])
        return M
    def Vf(s,U):
        M=s.blockmeans(U); out=[]
        for a in range(4):
            x=s.ato; y=s.f[a][x]; w=s.f[a][y]
            out.append(qm(qm(M,qm(qm(U[x,a],U[y,a]),U[w,a])),qc(M[:,s.cn[a]])).mean(0))
        return jnp.stack(out,1)                               # [centre,axis,4]
    def angles(s,U): p=np.asarray(s.plaq(U)); return np.arctan2(np.linalg.norm(p[...,1:],axis=-1),p[...,0])
    def g(s,U,C): return im(qm(qc(C),s.Vf(U)))
    # ---- block frames and the slice rows
    def frames(s,U):
        M=s.blockmeans(U); Q=np.zeros((s.V,4))
        for k in range(81): Q[s.ato[k]]=np.asarray(nrm(M[k]))
        return Q
    def T(s,U):
        """rotation matrices of the block frame on internal links, [link,3,3] (zero on crossing links)"""
        Q=jnp.array(s.frames(U)); R=np.zeros((s.E,3,3))
        for a in range(4):
            q=nrm(qm(Q,U[:,a])+Q[s.f[a]]); R[4*np.arange(s.V)+a]=Rm(q)       # q^(1/2) Q_y = (Q_x U + Q_y)/|..|
        R[~s.internal]=0; return R
    def slice_rows(s,U):
        R=s.T(U); r,c,v=[],[],[]; row={x:k for k,x in enumerate(np.nonzero(np.abs(s.off).sum(1))[0])}
        for l in np.nonzero(s.internal)[0]:
            x,a=divmod(l,4); y=s.f[a][x]
            for p,sg in ((x,-1.),(y,1.)):
                if p in row:
                    for i in range(3):
                        for j in range(3): r.append(3*row[p]+i); c.append(3*l+j); v.append(sg*R[l,i,j])
        return sp.csr_matrix((v,(r,c)),shape=(3*len(row),3*s.E)), row
class Ops:
    """jitted functions of (U, C, a, ...) on the plain linear coordinate a -> U exp a; C = fixed directions of the averages"""
    def __init__(s,L):
        s.L=L; n=L.E*3; s.n=n
        up=lambda U,a: qm(U,qexp(a.reshape(L.V,4,3)))
        G=lambda U,C,a: L.g(up(U,a),C).reshape(-1)
        lag=lambda U,C,a,m:L.S(up(U,a))-jnp.dot(m,G(U,C,a))
        s.up=jax.jit(up); s.S=jax.jit(lambda U,a:L.S(up(U,a))); s.dS=jax.jit(jax.grad(lambda U,a:L.S(up(U,a)),1)); s.g=jax.jit(G); s.V=jax.jit(L.Vf)
        s.vjpg=jax.jit(lambda U,C,a,m:jax.vjp(lambda t:G(U,C,t),a)[1](m)[0])
        s.jvpg=jax.jit(lambda U,C,a,v:jax.jvp(lambda t:G(U,C,t),(a,),(v,))[1])
        s.dlag=jax.jit(jax.grad(lag,2)); s.hvp=jax.jit(lambda U,C,a,m,v:jax.jvp(lambda t:jax.grad(lag,2)(U,C,t,m),(a,),(v,))[1])
        s.curv=jax.jit(lambda U,C,a,v:jax.jvp(lambda t:jax.jvp(lambda r:G(U,C,r),(t,),(v,))[1],(a,),(v,))[1])     # D^2 g[v,v]
        s.jac=jax.jit(lambda U,C,a:jax.lax.map(lambda m:jax.vjp(lambda t:G(U,C,t),a)[1](m)[0],jnp.eye(L.nc*12)))
        def F2(U,v):
            """four-corner reference: (1/4) sum over corners |w_c|^2"""
            def loops(t):
                W=up(U,t); q=jnp.stack([W[:,L.pa],W[L.f1,L.pb],qc(W[L.f2,L.pa]),qc(W[:,L.pb])])
                r=lambda k:jnp.roll(q,-k,0)
                return qm(qm(q,r(1)),qm(r(2),r(3)))
            z=jnp.zeros(n); p,dp=jax.jvp(loops,(z,),(v,)); return jnp.sum(im(qm(qc(p),dp))**2)/4
        s.F2=jax.jit(F2); s.F2v=jax.jit(jax.grad(lambda U,v:F2(U,v)/2,1))
    def rows(s,U,C):
        """slice at U: block condition and mean condition, sparse"""
        L=s.L; B,row=L.slice_rows(U); J=np.array(s.jac(U,C,jnp.zeros(s.n))); J[abs(J)<1e-13]=0
        return sp.vstack([B,sp.csr_matrix(J)]).tocsr()
    def tau(s,U):
        """tau y as a sparse matrix (3E x 12 nc): one common midpoint velocity on the 27 crossing links of each face, in the window frame of U"""
        L=s.L; Un=np.asarray(U); N=L.N; r,c,v=[],[],[]
        def lk(x,a,sg): 
            q=Un[x,a] if sg>0 else Un[L.b[a][x],a]*np.array([1,-1,-1,-1]); return q
        for ci,c0 in enumerate(L.centres):
            for a in range(4):
                o=np.array(L.sites[c0]); e=np.eye(4,dtype=int)
                mean={}
                for base in (1,2):
                    M={(0,0,0,0):np.array([1.,0,0,0])}; b0=o+base*e[a]
                    tr=[(1 if j!=a else None) for j in range(4)]
                    rng=[range(-1,2)]*4; rng[a]=range(-1-base,5-base)
                    for d in sorted(it.product(*rng),key=lambda d:sum(map(abs,d))):
                        k=sum(map(abs,d))
                        if not k: continue
                        t=0
                        for j in range(4):
                            if d[j]:
                                sg=1 if d[j]>0 else -1; p=list(d); p[j]-=sg; p=tuple(p); x=L.id[tuple((b0+np.array(p))%N)]
                                t=t+abs(d[j])/k*qmn(M[p],lk(x,j,sg))
                        M[d]=t
                    mean[base]=M
                mid=Un[L.id[tuple((o+e[a])%N)],a]
                def P(x):                                     # frame at window offset x (from the source centre): normalised mean over both bases
                    d1=tuple(np.array(x)-e[a]); d2=tuple(np.array(x)-2*e[a]); q=mean[1][d1]+qmn(mid,mean[2][d2]); return q/np.linalg.norm(q)
                for t in it.product((-1,0,1),repeat=3):
                    x=list(t); x.insert(a,1); y=list(x); y[a]=2; sx=L.id[tuple((o+np.array(x))%N)]
                    py=P(y); h=qmn(qmn(P(x),Un[sx,a]),py*np.array([1,-1,-1,-1])); hh=h+np.array([1.,0,0,0]); hh/=np.linalg.norm(hh)      # square root
                    R=Rm(qmn(hh,py)).T                        # a = Ad(P_y^-1 e^{-h/2}) y ; base point: first base = o+e_a
                    for i in range(3):
                        for j in range(3): r.append(3*(4*sx+a)+i); c.append(12*ci+3*a+j); v.append(R[i,j])
        return sp.csr_matrix((v,(r,c)),shape=(s.n,12*L.nc))
def qmn(p,q):
    a,b=p[0],p[1:]; c,d=q[0],q[1:]; return np.concatenate([[a*c-b@d],a*d+c*b+np.cross(b,d)])
def low(op,n,k=1,shift=30.,tol=1e-7,v0=None,ncv=None):
    """lowest eigenpairs of a symmetric operator given as v -> P A P v on range(P): largest of shift*P - PAP"""
    w,x=sla.eigsh(sla.LinearOperator((n,n),matvec=op,dtype=float),k=k,which='LA',tol=tol,v0=v0,ncv=ncv,maxiter=4000); i=np.argsort(-w); return shift-w[i],x[:,i]
class Proj:
    """orthogonal projection on the kernel of the rows C (given dense or sparse)"""
    def __init__(s,C):
        s.C=sp.csr_matrix(C); s.CT=s.C.T.tocsr(); G=(s.C@s.CT).toarray(); s.ch=sl.cho_factor(G,overwrite_a=True)
    def __call__(s,v): return v-s.CT@sl.cho_solve(s.ch,s.C@v)
