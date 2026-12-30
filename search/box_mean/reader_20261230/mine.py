"""second reader: own code for the slice 2^3.  Label sets by plain listing, sums of |s|^2 from invariant tensors (no pairings, no chains)."""
import numpy as np, itertools, math
L=[(d,x) for d in range(3) for x in range(8)]          # link (d,x): x -> x+e_d
IDX={l:i for i,l in enumerate(L)}
A=[x for d,x in L]; B=[x^(1<<d) for d,x in L]
PLQ=[]                                                  # (a,b,c,d): U_a U_b U_c^+ U_d^+
PLANE=[]
for d in range(3):
    for e in range(d+1,3):
        for x in range(8):
            PLQ.append((IDX[d,x],IDX[e,x^(1<<d)],IDX[d,x^(1<<e)],IDX[e,x])); PLANE.append((d,e,x))
def twist_signs(t):
    """t = (xy,xz,yz) in {0,1}: minus on the plaquettes at the corner coordinate 0,0 of the plane"""
    s=np.ones(24)
    k={(0,1):0,(0,2):1,(1,2):2}
    for i,(d,e,x) in enumerate(PLANE):
        if t[k[d,e]] and not x>>d&1 and not x>>e&1: s[i]=-1
    return s
def ninv(ls):
    row={0:1}
    for k in ls:
        new={}
        for a,c in row.items():
            for b in range(abs(a-k),a+k+1,2): new[b]=new.get(b,0)+c
        row=new
    return row.get(0,0)
def labelsets(E):
    out=set()
    for c in itertools.combinations_with_replacement(range(24),E):
        n=[0]*24
        for i in c: n[i]+=1
        deg=[0]*8
        for i in set(c): deg[A[i]]+=n[i]; deg[B[i]]+=n[i]
        if any(g&1 for g in deg): continue
        ok=True
        for x in range(8):
            if deg[x] and not ninv([n[i] for i in range(24) if n[i] and x in (A[i],B[i])]): ok=False;break
        if ok: out.add(tuple(n))
    return out
def perms():
    out=set()
    for p in itertools.permutations(range(3)):
        for t in range(8):
            for f in range(8):
                m=[]
                for d,x in L:
                    def g(y):
                        z=0
                        for i in range(3):
                            if ((y>>i)^(f>>i))&1: z|=1<<p[i]
                        return z^t
                    a,b=g(x),g(x^(1<<d))
                    # reflected link: start is a or b; for side 2 the two links between a and b are told apart by the start
                    m.append(IDX[p[d],b if f>>d&1 else a])
                out.add(tuple(m))
    return list(out)
def orbits(E):
    left=labelsets(E); P=perms(); out=[]
    tot=len(left)
    while left:
        n=min(left); o={tuple(n[m[k]] for k in range(24)) for m in P}
        assert o<=left; left-=o; out.append((n,len(o)))
    return out,tot
# ---- representation matrices: batch (F,4) unit quaternions -> D^n (F,n+1,n+1), n = doubled spin
def su2(q):
    a=q[...,0]-1j*q[...,3]; b=-q[...,2]-1j*q[...,1]
    return np.stack([np.stack([a,b],-1),np.stack([-b.conj(),a.conj()],-1)],-2)
SY={}
def sym(n):
    if n not in SY:
        M=np.zeros((2**n,n+1))
        for s in range(2**n): M[s,bin(s).count('1')]=1
        SY[n]=M/np.sqrt(M.sum(0))
    return SY[n]
def D(q,n):
    u=su2(q); r=u
    for _ in range(n-1):
        r=np.einsum('fab,fcd->facbd',r,u).reshape(len(u),r.shape[1]*2,r.shape[2]*2)
    S=sym(n); return np.einsum('ai,fab,bj->fij',S,r,S)
def eps(n):
    e=np.array([[0,1],[-1,0]],float); r=e
    for _ in range(n-1): r=np.kron(r,e)
    return sym(n).T@r@sym(n)
INVT={}
def invariants(ls):
    """orthonormal basis of the invariants in the tensor product of the spins ls/2, from the Casimir"""
    ls=tuple(ls)
    if ls not in INVT:
        dims=[k+1 for k in ls]; N=int(np.prod(dims)); C=np.zeros((N,N),complex)
        for ax in range(3):
            J=np.zeros((N,N),complex)
            for i,k in enumerate(ls):
                sg=[np.array([[0,1],[1,0]],complex)/2,np.array([[0,-1j],[1j,0]])/2,np.array([[1,0],[0,-1]],complex)/2][ax]
                T=np.zeros((2**k,2**k),complex)
                for j in range(k): T+=np.kron(np.kron(np.eye(2**j),sg),np.eye(2**(k-j-1)))
                T=sym(k).T@T@sym(k)
                J+=np.kron(np.kron(np.eye(int(np.prod(dims[:i]))),T),np.eye(int(np.prod(dims[i+1:]))))
            C+=J@J
        w,v=np.linalg.eigh(C); v=v[:,w<1e-8]
        assert v.shape[1]==ninv(ls)
        INVT[ls]=v.T.reshape([-1]+dims)
    return INVT[ls]
def amps(n,U,DD=None):
    """all states s(U) of the label set n: array (states, F); U (F,24,4)"""
    use=[i for i in range(24) if n[i]]
    letters='abcdefghijklmnopqrstuvwxyz'
    lab={}; ops=[]; subs=[]
    for j,i in enumerate(use):
        T=(DD(i,n[i]) if DD else D(U[:,i],n[i]))@eps(n[i])*math.sqrt(n[i]+1)
        ops.append(T); subs.append('Z'+letters[2*j]+letters[2*j+1]); lab[i]=(letters[2*j],letters[2*j+1])
    out=''; k=0
    for x in range(8):
        inc=[i for i in use if x in (A[i],B[i])]
        if inc:
            v=invariants([n[i] for i in inc]).conj()
            o='STUVWXYQ'[k]; k+=1; out+=o
            ops.append(v); subs.append(o+''.join(lab[i][0] if A[i]==x else lab[i][1] for i in inc))
    r=np.einsum(','.join(subs)+'->'+out+'Z',*ops,optimize='greedy')
    return r.reshape(-1,r.shape[-1])
def rho(n,U,DD=None): return (abs(amps(n,U,DD))**2).sum(0)
def qmul(a,b):
    a0,a1,a2,a3=[a[...,i] for i in range(4)]; b0,b1,b2,b3=[b[...,i] for i in range(4)]
    return np.stack([a0*b0-a1*b1-a2*b2-a3*b3,a0*b1+a1*b0+a2*b3-a3*b2,a0*b2-a1*b3+a2*b0+a3*b1,a0*b3+a1*b2-a2*b1+a3*b0],-1)
def conj(a): return a*np.array([1,-1,-1,-1.])
def haar(rng,shape):
    v=rng.normal(size=tuple(shape)+(4,)); return v/np.linalg.norm(v,axis=-1,keepdims=True)
# staples: plaquette value 1/2 Tr(U_l * S) summed with signs
ST=[[] for _ in range(24)]
for p,(a,b,c,d) in enumerate(PLQ):
    # Tr(Ua Ub Uc+ Ud+)
    ST[a].append((p,[(b,0),(c,1),(d,1)],0))         # U_a * (Ub Uc+ Ud+)
    ST[b].append((p,[(c,1),(d,1),(a,0)],0))
    ST[c].append((p,[(d,1),(a,0),(b,0)],1))         # Uc+ * (Ud+ Ua Ub) ; trace of conj = same: Uc * conj(...)
    ST[d].append((p,[(a,0),(b,0),(c,1)],1))
def staple(U,l,sg):
    s=0
    for p,ls,inv in ST[l]:
        m=None
        for i,c in ls:
            q=conj(U[:,i]) if c else U[:,i]
            m=q if m is None else qmul(m,q)
        if inv: m=conj(m)
        s=s+sg[p]*m
    return s
def plaq(U):
    out=[]
    for a,b,c,d in PLQ: out.append(qmul(qmul(U[:,a],U[:,b]),qmul(conj(U[:,c]),conj(U[:,d])))[:,0])
    return np.stack(out,1)
def heat(rng,k):
    """samples of t in [-1,1] with density sqrt(1-t^2) exp(k t), vector k >= 0 (Kennedy-Pendleton / direct)"""
    F=len(k); t=np.empty(F); todo=np.arange(F)
    while len(todo):
        kk=np.maximum(k[todo],1e-12); m=len(todo)
        small=kk<1.5
        # small: uniform on S^3 with rejection exp(k(t-1))
        v=rng.normal(size=(m,4)); ts=v[:,0]/np.linalg.norm(v,axis=1); acs=rng.random(m)<np.exp(kk*(ts-1))
        r1,r2,r3=-np.log(1-rng.random(m)),-np.log(1-rng.random(m)),rng.random(m)
        dl=(r1*np.cos(2*np.pi*r3)**2+r2)/kk; ack=(rng.random(m)**2<=1-dl/2)&(dl<=2)
        ac=np.where(small,acs,ack); val=np.where(small,ts,1-dl)
        t[todo[ac]]=val[ac]; todo=todo[~ac]
    return t
def sweep(rng,U,beta,sg):
    """one heat bath sweep for the weight exp(beta sum sg 1/2 Tr U_p)"""
    F=len(U)
    for l in range(24):
        S=staple(U,l,sg); k=np.linalg.norm(S,axis=1); z=k<1e-12; V=S/np.where(z,1,k)[:,None]; V[z]=[1,0,0,0]     # zero staple: Haar
        t=heat(rng,beta*k); w=rng.normal(size=(F,3)); w/=np.linalg.norm(w,axis=1,keepdims=True)
        q=np.concatenate([t[:,None],np.sqrt(np.maximum(0,1-t*t))[:,None]*w],1)
        U[:,l]=qmul(q,conj(V))
    return U
