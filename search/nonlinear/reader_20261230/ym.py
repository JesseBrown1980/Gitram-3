"""Own laboratory (referee). SU(2) as unit quaternions, any dimension d, coarse side Lc, blocks of side three with centres at sites = 0 mod 3."""
import os
os.environ.setdefault('XLA_FLAGS','--xla_cpu_multi_thread_eigen=true')
import numpy as np, jax, jax.numpy as jnp
from itertools import product
jax.config.update('jax_enable_x64',True)
def qm(a,b):
    a0,av=a[...,:1],a[...,1:]; b0,bv=b[...,:1],b[...,1:]
    return jnp.concatenate([a0*b0-jnp.sum(av*bv,-1,keepdims=True), a0*bv+b0*av+jnp.cross(av,bv)],-1)
SG=jnp.array([1.,-1,-1,-1])
def qc(a): return a*SG
def qe(v):                                   # exp of an imaginary quaternion, entire series (fine for |v|<2)
    r=jnp.sum(v*v,-1,keepdims=True); c=1.; s=1.; t=1.
    cs=jnp.ones_like(r); sn=jnp.ones_like(r); f=1.
    for k in range(1,9):
        t=t*(-r); f=f*(2*k-1)*(2*k); cs=cs+t/f; sn=sn+t/(f*(2*k+1))
    return jnp.concatenate([cs,sn*v],-1)
def nz(q): return q/jnp.sqrt(jnp.sum(q*q,-1,keepdims=True))
def imq(v): return jnp.concatenate([jnp.zeros_like(v[...,:1]),v],-1)
def rot(q,v): return qm(qm(q,imq(v)),qc(q))[...,1:]          # Ad(q) v, q unit
def angle(q): return jnp.arctan2(jnp.sqrt(jnp.sum(q[...,1:]**2,-1)),q[...,0])
def halfq(q): return nz(q+jnp.array([1.,0,0,0]))            # principal square root of a unit quaternion
def logq(q):
    n=jnp.sqrt(jnp.sum(q[...,1:]**2,-1,keepdims=True)); th=jnp.arctan2(n,q[...,:1])
    return jnp.where(n<1e-12,1.,th/jnp.where(n<1e-12,1.,n))*q[...,1:]
class Lat:
    def __init__(s,d,Lc):
        s.d=d; s.Lc=Lc; N=3*Lc; s.N=N
        s.sites=np.array(list(product(range(N),repeat=d))); s.ns=len(s.sites)
        w=np.array([N**(d-1-k) for k in range(d)]); s.idx=lambda x:(np.mod(x,N)@w)
        E=np.eye(d,dtype=int); s.E=E
        s.nb=np.stack([s.idx(s.sites+E[m]) for m in range(d)],1); s.pb=np.stack([s.idx(s.sites-E[m]) for m in range(d)],1)
        s.rel=np.mod(s.sites+1,3)-1; s.sh=abs(s.rel).sum(1); s.cent=np.mod(s.sites-s.rel,N)//3
        cw=np.array([Lc**(d-1-k) for k in range(d)]); s.block=s.cent@cw; s.nbk=Lc**d
        s.csites=np.array(list(product(range(Lc),repeat=d)))*3
        s.cnb=np.stack([np.mod(s.csites//3+E[m],Lc)@cw for m in range(d)],1)
        # shell recursion for the block means
        s.rec=[]
        for j in range(1,d+1):
            v=np.where(s.sh==j)[0]; pr=np.zeros((len(v),j),int); li=np.zeros((len(v),j),int); ax=np.zeros((len(v),j),int); up=np.zeros((len(v),j),bool)
            for a,i in enumerate(v):
                for b,m in enumerate(np.nonzero(s.rel[i])[0]):
                    sg=s.rel[i,m]; p=s.idx(s.sites[i]-sg*E[m]); pr[a,b]=p; ax[a,b]=m; up[a,b]=sg>0; li[a,b]=p if sg>0 else i
            s.rec.append((v,pr,li,ax,up))
        s.internal=s.rel<1                               # link (x,m) inside its block
        # squares
        P=[(i,m,n) for i in range(s.ns) for m in range(d) for n in range(m+1,d)]
        P=np.array(P); x,m,n=P.T; s.P=P
        s.pl=np.stack([x*d+m, s.nb[x,m]*d+n, s.nb[x,n]*d+m, x*d+n],1); s.psgn=np.array([1,1,-1,-1])
        # face data: straight path sites
        z=np.array(list(product((-1,0,1),repeat=d))); s.z=z
        s.fs=np.stack([s.idx(c+z) for c in s.csites])         # [nb,3^d]
        t=np.array(list(product((-1,0,1),repeat=d-1)))
        s.cr=np.zeros((s.nbk,d,3**(d-1)),int)                 # flat link index of the crossing links of face (x,m)
        for b,c in enumerate(s.csites):
            for m in range(d):
                y=np.zeros((len(t),d),int); y[:,[k for k in range(d) if k!=m]]=t; y[:,m]=1
                s.cr[b,m]=s.idx(c+y)*d+m
        s.t=t
        s.setup_frames()
    def setup_frames(s):
        """words of the window frame at the two ends of every crossing link: from b1=c+e and through the middle link from b2=c+2e.
        For end 0 at (1,t): b1 -> transverse words; b2 -> one step back along the axis and transverse, uniform words. Symmetric at end 1."""
        # recursion on multisets handled by explicit enumeration over (n,t): store list of predecessors
        d=s.d; s.fr=[]
        for end in (0,1):
            for base in (1,2):
                a=(1+end)-base                              # axial displacement 0 or +-1
                s.fr.append((end,base,a))
    def blockmeans(s,U):
        M=jnp.zeros((s.ns,4)).at[s.sh==0].set(jnp.array([1.,0,0,0]))
        for v,pr,li,ax,up in s.rec:
            st=U[li,ax]; st=jnp.where(up[...,None],st,qc(st))
            M=M.at[v].set(jnp.mean(qm(M[pr],st),1))
        return M
    def V(s,U,M=None):
        if M is None: M=s.blockmeans(U)
        out=[]
        for m in range(s.d):
            a=s.fs; b=s.nb[a,m]; c=s.nb[b,m]; e=s.nb[c,m]
            L=qm(qm(U[a,m],U[b,m]),U[c,m])
            out.append(jnp.mean(qm(qm(M[a],L),qc(M[e])),1))
        return jnp.stack(out,1)                             # [nblocks,d,4]
    def plaq(s,U):
        u=U.reshape(-1,4)[s.pl]
        return qm(qm(u[:,0],u[:,1]),qc(qm(u[:,3],u[:,2])))
    def S(s,U): return jnp.sum(1-s.plaq(U)[:,0])
    def frames(s,U):
        """window frames Q at the ends of the crossing links: arrays [nb,d,27,4] for end x (coordinate 1) and end y (coordinate 2)"""
        d=s.d; res=[]
        T=s.t
        for m in range(d):
            tr=[k for k in range(d) if k!=m]
            b1=s.idx(s.csites+s.E[m]); g=U[b1,m]
            both=[]
            for end in (1,2):
                tot=0
                for base in (1,2):
                    a=end-base
                    # mean of uniform words from base point to (end,t): recursion over partial displacements
                    mem={}
                    def mean(ax_done,tt):
                        key=(ax_done,tt)
                        if key in mem: return mem[key]
                        cnt=(1 if ax_done else 0)+sum(1 for k in tt if k)
                        if cnt==0: r=jnp.broadcast_to(jnp.array([1.,0,0,0]),(s.nbk,4))
                        else:
                            pos=s.csites+ (base+(a if ax_done else 0))*s.E[m]
                            off=np.zeros(d,int)
                            for q,k in enumerate(tr): off[k]=tt[q]
                            here=pos+off; r=0
                            if ax_done:
                                pv=here-a*s.E[m]; st=U[s.idx(pv),m] if a>0 else qc(U[s.idx(here),m])
                                r=r+qm(mean(False,tt),st)
                            for q,k in enumerate(tr):
                                if tt[q]:
                                    pv=here-tt[q]*s.E[k]; st=U[s.idx(pv),k] if tt[q]>0 else qc(U[s.idx(here),k])
                                    t2=tt[:q]+(0,)+tt[q+1:]; r=r+qm(mean(ax_done,t2),st)
                            r=r/cnt
                        mem[key]=r; return r
                    X=jnp.stack([mean(a!=0,tuple(int(v) for v in t)) for t in T],1)       # [nb,27,4]
                    if base==2: X=qm(g[:,None],X)
                    tot=tot+X/2
                both.append(nz(tot))
            res.append(both)
        Qx=jnp.stack([r[0] for r in res],1); Qy=jnp.stack([r[1] for r in res],1)
        return Qx,Qy
    def tau_rot(s,U):
        """rotation R (quaternions) with a_l = Ad(R) y for the variation with common midpoint velocity y in the window frame"""
        Qx,Qy=s.frames(U); u=U.reshape(-1,4)[s.cr]; h=qm(qm(Qx,u),qc(Qy))
        return qm(qc(Qy),qc(halfq(h)))
    def tau(s,R,y):
        """y [nb,d,3] -> link field"""
        a=jnp.zeros((s.ns*s.d,3)); v=rot(R,jnp.broadcast_to(y[:,:,None,:],R.shape[:-1]+(3,)))
        return a.at[s.cr.reshape(-1)].set(v.reshape(-1,3)).reshape(s.ns,s.d,3)
    def blockQ(s,U): return nz(s.blockmeans(U))
    def Trot(s,U,Q=None):
        """rotation T_e = Ad(q^{1/2} Q_y) on every link (meaningful on internal ones)"""
        if Q is None: Q=s.blockQ(U)
        y=Q[s.nb]                                           # [ns,d,4]
        return nz(y+qm(Q[:,None],U))
    def Dg_(s,U,C,b): # derivative along right velocity
        f=lambda t: qm(qc(C),s.V(qm(U,qe(t*b))))[...,1:]
        return jax.jvp(f,(0.,),(1.,))[1]
    def curlF2(s,U,b):
        """F^2: quarter sum over the four starting corners of |derivative of the loop|^2 (all corners start the word at another letter)"""
        u=U.reshape(-1,4)[s.pl]; v=b.reshape(-1,3)[s.pl]
        w=[u[:,0],u[:,1],qc(u[:,2]),qc(u[:,3])]
        dw=[qm(u[:,0],imq(v[:,0])),qm(u[:,1],imq(v[:,1])),-qm(imq(v[:,2]),qc(u[:,2])),-qm(imq(v[:,3]),qc(u[:,3]))]
        tot=0
        for c in range(4):
            A=[w[(c+i)%4] for i in range(4)]; dA=[dw[(c+i)%4] for i in range(4)]
            D=0
            for i in range(4):
                X=[A[k] if k!=i else dA[k] for k in range(4)]
                D=D+qm(qm(X[0],X[1]),qm(X[2],X[3]))
            tot=tot+jnp.sum(D*D)
        return tot/4
def maxangle(L,U): return float(jnp.max(angle(L.plaq(U))))
