"""second reader, floating point: the quadratic part of rho, (1/2) D^3F[z,z,w], for a witness carried to a real constrained stationary background and repaired into Z,
pushed over z in Z with |z_l| <= 1; against the sums of section 5 with products of lengths.  Also the gradient of log J inside the set."""
import sys; K=sys.argv[1]; sys.argv=['x',K]
src=open('/home/claude/readers31/E/work/num/leading.py').read(); exec(src.split("# second derivative on Z + 20")[0])
Cr=R.toarray(); ch=sl.cho_factor(Cr@Cr.T); del Cr; Rt=R.T.tocsr(); P_=lambda v: v-Rt@sl.cho_solve(ch,R@v)
hv1=jax.jit(lambda v:O.hvp(U,C,z0,jmu,v)); A0iT=A0i.T; taT=tau.T.tocsr()
# witness, carried and folded
raw=np.fromfile('/home/claude/readers31/E/work/num/w480_c3.bin',dtype=np.int64); Vw=int(raw[0]); nn=raw[2:6].astype(int); off=raw[6:10].astype(int); w0=(raw[16:16+4*Vw]/2.**32).reshape(Vw,4)
X=np.array(np.unravel_index(np.arange(Vw),tuple(nn))).T+off; st=np.array([nn[1]*nn[2]*nn[3],nn[2]*nn[3],nn[3],1]); fold=np.array([216,36,6,1]); loc=(X%6)@fold; Un=np.asarray(U); x0=np.array([1,0,0,0]); d=X-x0; lev=abs(d).sum(1)
cjn=lambda a:a*np.array([1,-1,-1,-1.])
Q=np.zeros((Vw,4)); Q[lev==0,0]=1
for k in range(1,lev.max()+1):
    s=np.nonzero(lev==k)[0]; acc=np.zeros((len(s),4))
    for a in range(4):
        for sg in (1,-1):
            m=np.sign(d[s,a])==sg; z=s[m]; p=z-sg*st[a]; acc[m]+=np.asarray(qm(jnp.array(Q[p]),jnp.array(Un[loc[p],a] if sg>0 else cjn(Un[loc[z],a]))))*(abs(d[z,a])/k)[:,None]
    Q[s]=acc
Q/=np.linalg.norm(Q,axis=1,keepdims=True); nv=np.array([.36,.48,.8]); wt=np.zeros((L.V,4,3))
for a in range(4):
    s=np.nonzero(w0[:,a])[0]; t=np.asarray(qm(jnp.array(Q[s]),jnp.array(Un[loc[s],a])))+Q[s+st[a]]; t/=np.linalg.norm(t,axis=1,keepdims=True)            # midpoint frame
    v=np.einsum('lji,j->li',Rm(t),nv)*w0[s,a][:,None]; np.add.at(wt[:,a],loc[s],v)
wt=wt.reshape(-1); v=-A0i@(J0@wt); w1=wt+tau@v; print('sum|v_f| %.5f'%np.linalg.norm(v.reshape(-1,3),axis=1).sum())
# D_U omega, omega = 0 at the centres
r_,c_,v_=[],[],[]; keep={x:i for i,x in enumerate(np.nonzero(np.abs(L.off).sum(1))[0])}; RU=np.transpose(Rm(Un),(0,1,3,2))
for x in range(L.V):
    for a in range(4):
        y=L.f[a][x]; l=4*x+a
        for i in range(3):
            if y in keep: r_.append(3*l+i); c_.append(3*keep[y]+i); v_.append(-1.)
            if x in keep:
                for j in range(3): r_.append(3*l+i); c_.append(3*keep[x]+j); v_.append(RU[x,a,i,j])
DU=sp.csr_matrix((v_,(r_,c_)),shape=(n,3*len(keep))); Bs=R[:-192]; om=sla.spsolve((Bs@DU).tocsc(),-Bs@w1); w=w1+DU@om
print('w in Z: %.1e'%abs(R@w).max(),' sum|w| carried %.4f repaired %.4f; H[.,D omega] = 0: %.1e against %.1e'%(np.linalg.norm(wt.reshape(-1,3),axis=1).sum(),np.linalg.norm(w.reshape(-1,3),axis=1).sum(),abs(np.asarray(hv1(jnp.array(DU@om)))).max(),abs(np.asarray(hv1(jnp.array(w1)))).max()))
glag=lambda a:O.dlag(U,C,a,jmu); jw=jnp.array(w); yw=None
d3w=jax.jit(lambda z:jax.jvp(lambda s:jax.jvp(glag,(s,),(jw,))[1],(z0,),(z,))[1]); d2=jax.jit(lambda a,b:jax.jvp(lambda s:jax.jvp(lambda r:O.g(U,C,r),(s,),(b,))[1],(z0,),(a,))[1]); vj=jax.jit(lambda q,b:jax.jvp(lambda r:O.vjpg(U,C,r,q),(z0,),(b,))[1])
Hw=np.asarray(hv1(jw)); qw=A0iT@(taT@Hw)
def M3(z):
    """the vector D^3F[z,w,.] on Z, three parts"""
    jz=jnp.array(z); a=np.asarray(d3w(jz)); Hz=np.asarray(hv1(jz)); q=A0iT@(taT@Hz)
    b=-Hz*0-np.asarray(vj(jnp.array(q),jw))-np.asarray(hv1(jnp.array(tau@(A0i@np.asarray(d2(jz,jw))))))          # H[., tau y'[z,w]] and sym.
    c=-np.asarray(vj(jnp.array(qw),jz)); return a,b,c
r={}
for t in open('/home/claude/readers31/E/work/num/r480_c3.txt'):
    p=t.split(); r[' '.join(p[:-1])]=p[-1]
u32=2.**-32; get=lambda k:int(r.get(k,0))*u32; lc=(~L.internal)*4+np.stack([(np.abs(L.off).sum(1)-np.abs(L.off[:,a])) for a in range(4)],1).reshape(-1)
plz=jax.jit(lambda v:jax.jvp(lambda a:im(qm(qc(L.plaq(U)),L.plaq(qm(U,qexp(a.reshape(L.V,4,3)))))),(z0,),(v,))[1])
rng=np.random.default_rng(5)
import importlib.util
KS=np.load('/home/claude/readers31/E/work/num/KS8.npy')
best=0
for trial in range(4):
    z=P_(rng.normal(size=n))
    for k in range(25):
        z=z/np.linalg.norm(z.reshape(-1,3),axis=1).max(); a,b,c=M3(z); val=.5*z@(a+b+c); g=P_(a+b+c)*np.sign(val); q=g.reshape(-1,3); q=q/np.maximum(np.linalg.norm(q,axis=1,keepdims=True),1e-12); z_=P_(q.reshape(-1)); z_/=np.linalg.norm(z_.reshape(-1,3),axis=1).max(); z=z_ if k<20 else .5*z+.5*z_
    z=z/np.linalg.norm(z.reshape(-1,3),axis=1).max(); a,b,c=M3(z); val=.5*z@(a+b+c); zl=np.linalg.norm(z.reshape(-1,3),axis=1); M=np.array([zl[lc==k].max() for k in range(8)]); ph=np.linalg.norm(np.asarray(plz(jnp.array(z))),axis=-1)
    sc=np.stack([3*((L.off[:,a_]==1).astype(int)+(L.off[:,b_]==1))+sum((L.off[:,j]!=0).astype(int) for j in range(4) if j not in (a_,b_)) for a_,b_ in zip(L.pa,L.pb)],1); N=np.array([ph[sc==k].max() for k in range(9)])+2/480.
    cub=sum(get('T1 %d %d'%(i,j))*M[i]*M[j] for i in range(8) for j in range(8))+sum(get('T2 %d %d'%(i,k))*M[i]*N[k] for i in range(8) for k in range(9))
    Lf=np.linalg.norm((taT@np.asarray(hv1(jnp.array(z)))).reshape(-1,3),axis=1).max(); frc=Lf*sum(get('E1s %d'%i)*M[i] for i in range(8)); lift=(get('LAM')+1.05)*.5*float(M@KS@M)
    print('pushed %d: total %.3f = squares and averages %.3f, force on the lift %.3f, lift %.3f | bounds %.1f = %.1f + %.1f + %.1f | ratios %.3f %.3f %.3f'%(trial,val,.5*z@a,.5*z@b,.5*z@c,cub+frc+lift,cub,frc,lift,abs(.5*z@a)/cub,abs(.5*z@b)/frc,abs(.5*z@c)/lift),flush=True)
# density inside the set
gr=jax.jit(jax.grad(lambda a:logJ(a)[0]))
def liftz(z):
    y=np.zeros(192)
    for _ in range(25): y=y-A0i@np.asarray(O.g(U,C,jnp.array(z+tau@y)))
    return z+tau@y
bd=1.8052+3*(1.0578930+1.0077634)*np.array([0]); M_all=float(0)
for t in range(3):
    z=P_(rng.normal(size=n)) if t else P_(gl); 
    for k in range(6):
        z=z/np.linalg.norm(z.reshape(-1,3),axis=1).max()/173; a=liftz(z); g=np.asarray(gr(jnp.array(a))); g=g+0; gZ=g-J0.T@(A0iT@(taT@g)); q=np.linalg.norm(gZ.reshape(-1,3),axis=1); 
        if k<5: z=P_((gZ.reshape(-1,3)/np.maximum(q[:,None],1e-12)).reshape(-1))
    print('gradient of log J at |z| = 1/173, pushed: largest on an internal link %.4f, crossing %.4f (bound of the draft: 1.805 + the two face factors)'%(q[L.internal].max(),q[~L.internal].max()),flush=True)
