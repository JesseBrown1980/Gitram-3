# the inequality of section 3 with the real window matrices:  D^2(S-mu.g)(W)[a,a] >= sum_windows <a~,G a~> + sum_corners F_p(a)^2  on the slice of W
import sys, time, math
from num import *
Z=np.load('G1.npz'); G=Z['G']; WL=[tuple(int(t) for t in v) for v in Z['links']]
def npm(p,q):
    a=p[...,0];b=p[...,1:];c=q[...,0];d=q[...,1:]
    return np.concatenate([(a*c-(b*d).sum(-1))[...,None],a[...,None]*d+c[...,None]*b+np.cross(b,d)],-1)
CJ=np.array([1.,-1,-1,-1])
class Win:
    def __init__(s,L):
        s.L=L; faces=[(ci,a) for ci in range(L.nc) for a in range(4)]; s.faces=faces; s.nf=len(faces)
        sites={}
        pts=[(t,)+u for t in range(-1,5) for u in it.product((-1,0,1),repeat=3)]
        def glob(y):
            out=[]
            for ci,a in faces:
                d=list(y); d[0],d[a]=d[a],d[0]; out.append(L.id[tuple((np.array(L.sites[L.centres[ci]])+d)%L.N)])
            return np.array(out)
        s.g={y:glob(y) for y in pts}; s.ax=np.array([a for _,a in faces]); s.pts=pts
        s.swap=lambda i:np.where(i==0,s.ax,np.where(s.ax==i,0,i))
        s.lid=np.stack([4*s.g[y[:4]]+s.swap(y[4]) for y in WL],1)            # [face, window link] -> global link
        cnt=np.bincount(s.lid.reshape(-1),minlength=L.E); assert (cnt[L.internal]==8).all() and (cnt[~L.internal]==1).all()
    def link(s,U,y,i,sg):
        if sg>0: return U[s.g[y],s.swap(i)]
        z=list(y); z[i]-=1; return U[s.g[tuple(z)],s.swap(i)]*CJ
    def rot(s,U):
        """[face, window link, 3,3]: a -> a~, and the largest |h|/d"""
        U=np.asarray(U); M=[]
        for b in (1,2):
            base=(b,0,0,0); m={base:np.tile(np.array([1.,0,0,0]),(s.nf,1))}
            for y in sorted(s.pts,key=lambda y:sum(abs(p-q) for p,q in zip(y,base))):
                d=[p-q for p,q in zip(y,base)]; k=sum(map(abs,d))
                if not k: continue
                t=0
                for j in range(4):
                    if d[j]:
                        sg=1 if d[j]>0 else -1; p=list(y); p[j]-=sg; t=t+abs(d[j])/k*npm(m[tuple(p)],s.link(U,tuple(p),j,sg))
                m[y]=t
            M.append(m)
        mid=s.link(U,(1,0,0,0),0,1); P={}
        for y in s.pts:
            q=M[0][y]+npm(mid,M[1][y]); P[y]=q/np.linalg.norm(q,axis=-1,keepdims=True)
        out=[];hd=0
        for l in WL:
            x,i=l[:4],l[4]; y=list(x); y[i]+=1; y=tuple(y)
            q=npm(npm(P[x],U[s.g[x],s.swap(i)]),P[y]*CJ); h=np.arctan2(np.linalg.norm(q[:,1:],axis=1),q[:,0]); d=.5*((0 if i==0 else abs(x[0]-1.5))+sum(abs(x[j]) for j in (1,2,3) if j!=i))
            hd=max(hd,(h/d).max()) if d else hd
            r=q+np.array([1.,0,0,0]); r/=np.linalg.norm(r,axis=1,keepdims=True); out.append(Rm(npm(r,P[y])))
        s.R=np.stack(out,1); s.hd=hd; return s.R
    def apply(s,v,GG):
        """sum over windows T^T G T v"""
        a=v.reshape(-1,3)[s.lid]; t=np.einsum('fnij,fnj->fni',s.R,a); t=np.einsum('nm,fmi->fni',GG,t); t=np.einsum('fnji,fnj->fni',s.R,t)
        out=np.zeros((s.L.E,3)); np.add.at(out,s.lid.reshape(-1),t.reshape(-1,3)); return out.reshape(-1)
def cornerF(f):
    L=f.L; mask=jnp.array((f.ncross==4)*1.); n=f.O.n
    def F2(U,v):
        def loops(t):
            W=qm(U,qexp(t.reshape(L.V,4,3))); q=jnp.stack([W[:,L.pa],W[L.f1,L.pb],qc(W[L.f2,L.pa]),qc(W[:,L.pb])]); r=lambda k:jnp.roll(q,-k,0)
            return qm(qm(q,r(1)),qm(r(2),r(3)))
        z=jnp.zeros(n); p,dp=jax.jvp(loops,(z,),(v,)); return jnp.sum(jnp.sum(im(qm(qc(p),dp))**2,-1)*mask)/8
    return jax.jit(jax.grad(F2,1))
def test(f,wn,cF,W,mu,name,v0=None,which='diff'):
    O=f.O; W=jnp.array(W); C=O.V(W); C=C/jnp.linalg.norm(C,axis=-1,keepdims=True); wn.rot(W); P=Proj(O.rows(W,C)); z0=jnp.zeros(O.n); m=jnp.array(mu)
    A=lambda v:np.asarray(O.hvp(W,C,z0,m,jnp.array(v))); D=lambda v:A(v)-np.asarray(cF(W,jnp.array(v)))-wn.apply(v,G)
    sh=20.
    def op(v): v=P(v); return sh*v-P(D(v))
    lam,x=low(op,O.n,1,sh,1e-3,v0,60); w=P(x[:,0]); g=w@wn.apply(w,G); c=w@np.asarray(cF(W,jnp.array(w))); a=w@A(w)
    print('%-28s angle 1/%.2f |h|/(d D) %.3f |mu| %.4f : lowest eigenvalue of D2L-sum G-F2_corner %.5f ; at that vector D2L %.4f, G %.4f, F2c %.4f'%(name,1/f.L.angles(W).max(),wn.hd/(1.01*f.L.angles(W).max()),np.linalg.norm(mu.reshape(-1,3),axis=1).max(),lam[0],a,g,c),flush=True)
    return lam[0],x[:,0]
if __name__=='__main__':
    t=time.time(); f=Field('random'); wn=Win(f.L); cF=cornerF(f); print('ready',time.time()-t,flush=True)
    rng=np.random.default_rng(5); one=np.zeros((f.L.V,4,4)); one[...,0]=1; n=f.O.n
    l0,x=test(f,wn,cF,one,np.zeros(192),'flat')
    test(f,wn,cF,f.U,f.mu0,'background')
    # a field of angle 1/72 that is not stationary, multipliers at the full allowance
    v=rng.normal(size=n); 
    def scaled(v,ang=1/72.):
        lo,hi=0,1.
        for _ in range(40):
            mid=(lo+hi)/2
            if f.L.angles(np.asarray(f.O.up(jnp.array(one),jnp.array(mid*v)))).max()>ang: hi=mid
            else: lo=mid
        return np.asarray(f.O.up(jnp.array(one),jnp.array(lo*v)))
    mu=rng.normal(size=(64,3)); mu=(mu/np.linalg.norm(mu,axis=1,keepdims=True)*.8683).reshape(-1)
    v/=np.linalg.norm(v.reshape(-1,3),axis=1).max()
    l1,x=test(f,wn,cF,scaled(v),mu,'random field, full mu',x)
    # push: field and mu alternately against the lowest vector
    W=jnp.array(scaled(v)); cur=v
    for k in range(3):
        C=f.O.V(W); C=C/jnp.linalg.norm(C,axis=-1,keepdims=True); w=jnp.array(x)
        cv=np.asarray(f.O.curv(W,C,jnp.zeros(n),w)).reshape(-1,3); mu=(cv/np.linalg.norm(cv,axis=1,keepdims=True)*.8683).reshape(-1)
        q=lambda U_: jax.jvp(lambda t:jax.jvp(lambda r:f.O.L.S(qm(U_,qexp(r.reshape(f.L.V,4,3)))),(t,),(w,))[1],(jnp.zeros(n),),(w,))[1]
        g=np.asarray(jax.grad(lambda b:q(qm(W,qexp(b.reshape(f.L.V,4,3)))))(jnp.zeros(n)))
        g=-g; gn=g/np.linalg.norm(g.reshape(-1,3),axis=1).max(); cur=.3*cur/np.linalg.norm(cur.reshape(-1,3),axis=1).max()+gn; W=jnp.array(scaled(cur)); l1,x=test(f,wn,cF,np.asarray(W),mu,'pushed %d'%k,x)
    print('time',time.time()-t)
