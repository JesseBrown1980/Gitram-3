# own SU(2) test on a torus of coarse side M (fine side 3M): pull W into the slice of U and compare with the bound
import numpy as np, itertools, math, sys
def qm(a,b):
    a0,a1,a2,a3=np.moveaxis(a,-1,0); b0,b1,b2,b3=np.moveaxis(b,-1,0)
    return np.stack([a0*b0-a1*b1-a2*b2-a3*b3,a0*b1+a1*b0+a2*b3-a3*b2,a0*b2-a1*b3+a2*b0+a3*b1,a0*b3+a1*b2-a2*b1+a3*b0],-1)
def cj(a): return a*np.array([1,-1,-1,-1.])
def ex(v):
    n=np.linalg.norm(v,axis=-1,keepdims=True); return np.concatenate([np.cos(n),np.sinc(n/np.pi)*v],-1)
def lg(q):
    v=q[...,1:]; s=np.linalg.norm(v,axis=-1,keepdims=True); t=np.arctan2(s,q[...,:1]); 
    return v*np.where(s>1e-300,t/np.where(s>1e-300,s,1),1)
def nz(q): return q/np.linalg.norm(q,axis=-1,keepdims=True)
def Ad(q,v):
    V=np.concatenate([np.zeros(v.shape[:-1]+(1,)),v],-1); return qm(qm(q,V),cj(q))[...,1:]
nrm=lambda v:np.linalg.norm(v,axis=-1)
class T:
    def __init__(s,M):
        s.M=M; s.L=3*M
        s.cs=np.array(list(itertools.product(range(M),repeat=4)))*3      # centres
        s.off=list(itertools.product((-1,0,1),repeat=4))
        s.pos=np.stack(np.meshgrid(*[np.arange(s.L)]*4,indexing='ij'),-1).reshape(-1,4)
        s.N=len(s.pos); s.nb=len(s.cs)
        s.nx=np.stack([s.idx(s.pos+np.eye(4,dtype=int)[a]) for a in range(4)],1)   # neighbour
        r=(s.pos+1)%3-1; s.rel=r; s.blk=s.cidx(s.pos-r)
        s.cent=s.idx(s.cs)
        s.isint=np.stack([r[:,a]<1 for a in range(4)],1)       # link (x,a) internal
        s.jj=np.stack([sum((r[:,i]!=0).astype(int) for i in range(4) if i!=a) for a in range(4)],1)
        s.planes=[(a,b) for a in range(4) for b in range(a+1,4)]
    def idx(s,p): p=np.mod(p,s.L); return ((p[...,0]*s.L+p[...,1])*s.L+p[...,2])*s.L+p[...,3]
    def cidx(s,p): p=np.mod(p//3,s.M); return ((p[...,0]*s.M+p[...,1])*s.M+p[...,2])*s.M+p[...,3]
    def step(s,U,x,a,sg):   # transporter of one step from site index x in direction a, sign
        if sg==1: return U[x,a],s.nx[x,a]
        y=s.idx(s.pos[x]-np.eye(4,dtype=int)[a]); return cj(U[y,a]),y
    def means(s,U,base=None,allowed=range(4),off=None):
        """M[z][c]= mean of shortest paths base->base+z (unnormalised)"""
        base=s.cent if base is None else base
        off=s.off if off is None else off
        M={}
        for z in sorted(off,key=lambda z:sum(map(abs,z))):
            k=[a for a in range(4) if z[a]]
            if not k: M[z]=np.tile(np.array([1.,0,0,0]),(len(base),1)); continue
            tot=0
            for a in k:
                w=list(z); w[a]=0; w=tuple(w); y=s.idx(s.pos[base]+np.array(w))
                st,_=s.step(U,y,a,z[a]); tot=tot+qm(M[w],st)
            M[z]=tot/len(k)
        return M
    def V(s,U,M=None):
        M=M or s.means(U); out=np.zeros((s.nb,4,4))
        for a in range(4):
            e=np.eye(4,dtype=int)[a]; tgt=s.cidx(s.cs+3*e)
            for z in s.off:
                x=s.idx(s.cs+np.array(z)); P=M[z]
                for _ in range(3): st,x=s.step(U,x,a,1); P=qm(P,st)
                out[:,a]+=qm(P,cj(M[z][tgt]))/81
        return out
    def Q(s,U,M=None):
        M=M or s.means(U); Q=np.zeros((s.N,4))
        for z in s.off: Q[s.idx(s.cs+np.array(z))]=nz(M[z])
        return Q
    def gauge(s,U,g): return np.stack([qm(qm(g,U[:,a]),cj(g[s.nx[:,a]])) for a in range(4)],1)
    def sq(s,U,corner=0):
        out=[]
        for a,b in s.planes:
            xa=s.nx[:,a]; xb=s.nx[:,b]
            out.append(qm(qm(U[:,a],U[xa,b]),qm(cj(U[xb,a]),cj(U[:,b]))))
        return np.stack(out,1)
    def maxang(s,U): return nrm(lg(s.sq(U))).max()
    def phi(s,U,a_):
        o=[]
        for a,b in s.planes:
            xa=s.nx[:,a]; xb=s.nx[:,b]
            o.append(Ad(cj(U[xa,b]),a_[:,a])+a_[xa,b]-a_[xb,a]-Ad(cj(U[xb,a]),a_[:,b]))
        return np.stack(o,1)
    def face(s,a):  # for each block and each transverse t: site index of source of the crossing link
        ts=[t for t in itertools.product((-1,0,1),repeat=3)]
        res=[]
        for t in ts:
            z=list(t); z.insert(a,1); res.append((t,s.idx(s.cs+np.array(z))))
        return res
    def winframe(s,U):
        """Ad-operator quaternion for the midpoint velocity of crossing links: a = Ad(R)^-1 y"""
        R=np.zeros((s.N,4,4))
        for a in range(4):
            e=np.eye(4,dtype=int)[a]; b1=s.idx(s.cs+e); b2=s.idx(s.cs+2*e)
            o1=[z for z in s.off if z[a] in(0,1)]; M1=s.means(U,b1,off=o1); o2=[z for z in s.off if z[a] in(0,-1)]; M2=s.means(U,b2,off=o2); mid=U[b1,a]
            for t,x in s.face(a):
                z0=list(t); z0.insert(a,0); z0=tuple(z0); zp=list(t); zp.insert(a,1); zm=list(t); zm.insert(a,-1)
                Fx=nz(M1[z0]+qm(mid,M2[tuple(zm)])); Fy=nz(M1[tuple(zp)]+qm(mid,M2[z0]))
                h=lg(qm(qm(Fx,U[x,a]),cj(Fy))); R[x,a]=qm(ex(h/2),Fy)
        return R
    def g(s,U,C): return qm(cj(C),s.V(U))[...,1:]
    def Dg(s,U,C,a_,eps=1e-5):
        E=lambda t:s.g(qm(U,ex(t*a_)),C)
        return (8*(E(eps)-E(-eps))-(E(2*eps)-E(-2*eps)))/(12*eps)
    def tau(s,R,y):   # y[nb,4,3]
        a_=np.zeros((s.N,4,3))
        for a in range(4):
            for t,x in s.face(a): a_[x,a]=Ad(cj(R[x,a]),y[:,a])
        return a_
    def Afac(s,U,C,R):
        A=np.zeros((s.nb,4,3,3))
        for i in range(3):
            y=np.zeros((s.nb,4,3)); y[...,i]=1; A[...,i]=s.Dg(U,C,s.tau(R,y))
        return A
    def match(s,U,W,C,R,it=12):
        """correct the crossing links of W so that V(W)/|V(W)|=C"""
        for _ in range(it):
            r=s.g(W,C); 
            if nrm(r).max()<1e-14: break
            # newton with flat approx of the derivative
            d=np.zeros((s.N,4,3))
            CC=C
            Qw=s.Q(W)
            for a in range(4):
                for t,x in s.face(a):
                    y_=s.nx[x,a]; d[x,a]=Ad(cj(Qw[y_]),-r[:,a])      # g read at target centre
            W=qm(W,ex(d))
        return W
    def slice(s,U,W,C,it=60):
        """returns eta, b in frames, a"""
        QU=s.Q(U); QW=s.Q(W)
        h=qm(cj(QU),QW); Wh=s.gauge(W,h)
        # frames: internal Q_x, Q_y ; crossing Q_x, C_f Q_y
        Qx=np.repeat(QU[:,None],4,1); Qy=np.stack([QU[s.nx[:,a]] for a in range(4)],1)
        cf=np.zeros((s.N,4,4)); cf[...,0]=1
        for a in range(4):
            I=~s.isint[:,a]; cf[I,a]=C[s.blk[I],a]
        CQy=qm(cf,Qy)
        fr=lambda X:qm(qm(Qx,X),cj(CQy))
        u=lg(fr(U)); w0=lg(fr(Wh)); eta=np.zeros((s.N,3))
        K=s.K()
        for n in range(it):
            ey=np.stack([eta[s.nx[:,a]] for a in range(4)],1); ey=Ad(cf,ey)
            w=qm(qm(ex(np.repeat(eta[:,None],4,1)),ex(w0)),ex(-ey))
            b=lg(qm(qm(ex(-u/2),w),ex(-u/2)))
            if n==it-1: break
            # K b
            new=np.zeros_like(eta)
            for c in range(s.nb):
                pass
            bb=b[s.blinks[0],s.blinks[1]].reshape(s.nb,216,3); d=-np.einsum('ij,bjc->bic',K,bb)
            new[s.bsites.reshape(-1)]=d.reshape(-1,3); eta=eta+new
            if nrm(new).max()<1e-16: it_=n; 
        a_=Ad(cj(qm(ex(u/2),CQy)),b)
        ge=qm(qm(cj(QU),ex(eta)),qm(QU,h))    # total gauge transformation
        return dict(u=u,w0=w0,eta=eta,b=b,a=a_,g=ge)
    def K(s):
        if hasattr(s,'_K'): return s._K
        off=s.off; oi={z:i for i,z in enumerate(off)}
        L=[(z,a) for z in off for a in range(4) if z[a]<1]
        B=np.zeros((216,81))
        for i,(z,a) in enumerate(L):
            y=list(z); y[a]+=1; B[i,oi[z]]+=1; B[i,oi[tuple(y)]]-=1
        S=[i for i in range(81) if any(off[i])]; B=B[:,S]; s.B=B; s._K=np.linalg.solve(B.T@B,B.T)
        s.blinks=(np.concatenate([[s.idx(s.cs[c]+np.array(z)) for z,a in L] for c in range(s.nb)]),np.tile([a for z,a in L],s.nb))
        s.bsites=np.array([[s.idx(s.cs[c]+np.array(off[i])) for i in S] for c in range(s.nb)])
        return s._K
def analyse(t,U,W,verbose=True):
    V=t.V(U); C=nz(V); R=t.winframe(U)
    dU=t.maxang(U); dW=t.maxang(W); res=nrm(t.g(W,C)).max()
    r=t.slice(U,W,C); Wg=t.gauge(W,r['g']); UA=qm(U,ex(r['a'])); err=nrm(Wg-UA).max()
    bb=r['b'][t.blinks[0],t.blinks[1]].reshape(t.nb,216,3); div=np.abs(np.einsum('ji,bjc->bic',t.B,bb)).max()
    A=t.Afac(U,C,R); d=t.Dg(U,C,r['a']); y=np.linalg.solve(A,d[...,None])[...,0]; z=r['a']-t.tau(R,y)
    lin=nrm(t.Dg(U,C,z)).max()
    na=nrm(r['a']); nzv=nrm(z); I=t.isint; ph=nrm(t.phi(U,z))
    k=t.jj
    out=dict(dU=dU,dW=dW,res=res,err=err,div=div,lin=lin,gc=nrm(r['g'][t.cent]-np.array([1,0,0,0])).max(),
       u_int=[nrm(r['u'])[I&(k==q)].max()/dU if dU>0 else 0 for q in range(4)],u_cr=[nrm(r['u'])[~I&(k==q)].max()/dU if dU>0 else 0 for q in range(4)],
       w_int=[nrm(r['w0'])[I&(k==q)].max()/dW for q in range(4)],w_cr=[nrm(r['w0'])[~I&(k==q)].max()/dW for q in range(4)],
       eta=nrm(r['eta']).max()/(dU+dW),z_int=nzv[I].max()/(dU+dW),z_cr=[nzv[~I&(k==q)].max()/(dU+dW) for q in range(4)],zmax=nzv.max(),y=nrm(y).max(),phi=ph.max(),A=min(np.linalg.svd(A,compute_uv=False).ravel()))
    return out,z,r
