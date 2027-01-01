# local bounds of section 7 on random small curved SU(2) backgrounds. floating point; own code
import numpy as np, itertools as it, sys
from math import *
rng=np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 0)
GAUGE=False; TARGET=True
G0=lambda x,a: np.array([1,0,0,0.])
AX=range(4)
def mv(x,a,k=1): y=list(x); y[a]+=k; return tuple(y)
def qm(p,q):
    a,b=p[...,0],q[...,0]; u,v=p[...,1:],q[...,1:]
    return np.concatenate([(a*b-(u*v).sum(-1))[...,None],a[...,None]*v+b[...,None]*u+np.cross(u,v)],-1)
def qc(p): return p*np.array([1,-1,-1,-1.])
def qe(v):
    n=np.sqrt((v*v).sum(-1)); s=np.where(n>1e-9,np.sin(n)/np.where(n>1e-9,n,1),1-n*n/6)
    return np.concatenate([np.cos(n)[...,None],s[...,None]*v],-1)
def ql(q):
    v=q[...,1:]; n=np.sqrt((v*v).sum(-1)); t=np.arctan2(n,q[...,0]); return np.where(n>1e-14,t/np.where(n>1e-14,n,1),1)[...,None]*v
def Ad(q,v): return qm(qm(q,np.concatenate([np.zeros(v.shape[:-1]+(1,)),v],-1)),qc(q))[...,1:]
# domain: blocks (i,j,0,0), i,j in {0,1}
ran=[range(-1,5),range(-1,5),range(-1,2),range(-1,2)]
SITE=list(it.product(*ran)); SS=set(SITE)
LK=[(x,a) for x in SITE for a in AX if mv(x,a) in SS]; I={l:i for i,l in enumerate(LK)}
def block(x): return tuple((t+1)//3 for t in x)
def iscr(l): return block(l[0])!=block(mv(*l))
def paths(a0,base):
    """reduced paths of the face in direction a0 from block base: list (weight, [(link, sign)])"""
    o=tuple(3*t for t in base); out={}
    for z in it.product((-1,0,1),repeat=4):
        nz=[a for a in AX if z[a]]; orders=list(it.permutations(nz)); W=1/(81*len(orders)**2)
        for le in orders:
            for ri in orders:
                x=o;w=[]
                for a,s in [(a,z[a]) for a in le]+[(a0,1)]*3+[(a,-z[a]) for a in reversed(ri)]:
                    y=mv(x,a,s); l=(min(x,y),a)
                    if w and w[-1]==(I[l],-s): w.pop()
                    else: w.append((I[l],s))
                    x=y
                k=tuple(w); out[k]=out.get(k,0)+W
    return out
class Face:
    def __init__(s,a0,base,U):
        s.a=a0; s.base=base; P=paths(a0,base); n=len(P); s.w=np.array(list(P.values())); s.len=np.array([len(p) for p in P])
        m=max(s.len); s.idx=np.full((n,m),len(LK)); s.sg=np.ones((n,m))
        for i,p in enumerate(P):
            for j,(l,t) in enumerate(p): s.idx[i,j]=l; s.sg[i,j]=t
        s.inc=np.zeros((n,len(LK)+1)); 
        for j in range(m): np.add.at(s.inc,(np.arange(n),s.idx[:,j]),1)
        s.inc=s.inc[:,:-1]
        s.cr=np.array([I[(x,a0)] for x in SITE if (x,a0) in I and block(x)==base and block(mv(x,a0))!=base])
        s.C=None; V=s.V(U); s.C=V/np.linalg.norm(V)
        s.m=s.w@s.inc; s.n=(s.w*s.len)@s.inc
        s.tau=s.frames(U)
    def V(s,W):
        W=np.vstack([W,[[1,0,0,0.]]]); q=W[s.idx]; q=np.where((s.sg>0)[...,None],q,qc(q))
        r=q[:,0]
        for j in range(1,q.shape[1]): r=qm(r,q[:,j])
        return s.w@r
    def g(s,W): return qm(qc(s.C),s.V(W))[1:]
    def frames(s,U):
        o=tuple(3*t for t in s.base); b1=mv(o,s.a); b2=mv(b1,s.a)
        def mean(b,x):
            steps=[]; 
            for a in AX: steps+= [(a,1 if x[a]>b[a] else -1)]*abs(x[a]-b[a])
            tot=np.zeros(4);c=0
            for p in set(it.permutations(steps)):
                y=b;r=np.array([1,0,0,0.])
                for a,t in p:
                    z=mv(y,a,t); u=U[I[(min(y,z),a)]]; r=qm(r,u if t>0 else qc(u)); y=z
                tot+=r;c+=1
            return tot/c
        M=U[I[(b1,s.a)]]; Q={}
        def fr(x):
            v=(mean(b1,x)+qm(M,mean(b2,x))); return v/np.linalg.norm(v)
        T=[]
        for i in s.cr:
            x,a=LK[i]; Qx,Qy=fr(x),fr(mv(x,a)); h=ql(qm(qm(Qx,U[i]),qc(Qy)))
            T.append(qm(qc(Qy),qe(-h/2)))      # a = Ad(Qy^-1 e^{-h/2}) y
        return np.array(T)
def plaq(W,x,a,b):
    return qm(qm(W[I[(x,a)]],W[I[(mv(x,a),b)]]),qc(qm(W[I[(x,b)]],W[I[(mv(x,b),a)]])))
PL=[(x,a,b) for x in SITE for a in AX for b in range(a+1,4) if mv(mv(x,a),b) in SS]
def angles(W): return np.array([np.linalg.norm(ql(plaq(W,*p))) for p in PL])
B=360
def background():
    A=rng.normal(size=(len(LK),3))*0.3
    # smooth part: constant curvature
    F=rng.normal(size=(4,4,3)); F=F-F.transpose(1,0,2)
    for i,(x,a) in enumerate(LK): A[i]+= 0.5*sum(x[b]*F[b,a] for b in AX)*rng.choice([1,1])
    s=1e-3
    for _ in range(30):
        U=qe(s*A); m=angles(U).max(); s*=(1/B)/m
    U=qe(s*A)
    g={x:qe(rng.normal(size=3)*2) if GAUGE else np.array([1,0,0,0.]) for x in SITE}
    for i,(x,a) in enumerate(LK): U[i]=qm(qm(g[x],U[i]),qc(g[mv(x,a)]))
    return U
U=background(); print("max angle * 360",angles(U).max()*360)
faces=[Face(0,(0,0,0,0),U),Face(0,(0,1,0,0),U),Face(1,(0,0,0,0),U),Face(1,(1,0,0,0),U)]
CR=np.array([iscr(l) for l in LK]); 
D=1.01/B;e=1057/54*D*D;xx=1-e;q_=2*e/(2*xx-e);Lam=2*e+(1-xx+e)*q_+q_*q_/2
R=1/820;nu2=5321/81;Y=0
for _ in range(99): X=R+Y;al=1-Lam-635/81*X;Y=nu2*R*R/2/al
thc=1/B+4*R+2*X*X+4*Y;thf=1/B+4*R+2*X*X+5*D*Y
def jac(f,n=3,h=1e-6):
    return np.array([(f(np.eye(n)[i]*h)-f(-np.eye(n)[i]*h))/(2*h) for i in range(n)]).T
def expU(a): return qm(U,qe(a))
def dg(F,w,h=1e-5):
    return (F.g(expU(h*w))-F.g(expU(-h*w)))/(2*h)
def put(F,v):
    a=np.zeros((len(LK),3)); a[F.cr]=Ad(F.tau,np.broadcast_to(v,(27,3))); return a
for F in faces:
    F.A0=jac(lambda v:F.g(expU(put(F,v)))); F.A0i=np.linalg.inv(F.A0)
print("||A0^-1|| vs 1/(1-Lam)",[np.linalg.norm(F.A0i,2) for F in faces],1/(1-Lam))
def toZ(eta):
    """eta: internal velocities and x_f (projected here to Dg=0) -> w"""
    w=eta.copy()
    for F in faces:
        wi=eta.copy(); wi[CR]=0; c=-F.A0i@dg(F,wi); w+=put(F,c); F.c=c
    return w
def proj(eta):
    out=eta.copy()
    for F in faces:
        x=np.zeros_like(eta); x[F.cr]=eta[F.cr]
        out-=put(F,F.A0i@dg(F,x))
    return out
def lift(z):
    a=z.copy(); ys=[]
    for F in faces:
        y=np.zeros(3)
        for _ in range(12):
            r=F.g(expU(z+put(F,y))); y=y-F.A0i@r
            if np.abs(r).max()<1e-16: break
        a+=put(F,y); ys.append(y)
    return a,ys
def logdens(F,a):
    W=expU(a); A=jac(lambda v:F.g(expU(a+put(F,v))),h=3e-4); return 3*log(np.linalg.norm(F.V(W)))-log(abs(np.linalg.det(A)))
def lens(eta): return np.sqrt((eta**2).sum(-1))
def Lvec(le):
    """bounds |w_l| and |a'_l| and y'"""
    w=le.copy();out=le.copy()
    cs=[]
    for F in faces:
        m=F.m.copy();m[F.cr]=0; cs.append(m@le/(1-Lam)); w[F.cr]+=cs[-1]
    for F,c in zip(faces,cs):
        y=X/al*(F.n@w); out[F.cr]+=c+y
    return w,out
r0=1-2*1057/54*(1.01*1.01/72)**2
ia=1/al;coef=3*(ia*(1+ia)+ia*ia)+3*((1+ia)/r0+1/r0**2)
corner=(1,1,0,0); cs=(corner,0,1)
fsq=[((1,0,-1,0),0,2),((1,0,0,0),0,2),((1,-1,0,0),0,1)]      # two links cross face 0 of block 0
worst={}
def rec(k,v,b):
    t=abs(v)/b; worst[k]=max(worst.get(k,0),t)
def direction(kind):
    if TARGET:
        e=np.zeros((len(LK),3)); n=rng.normal(size=3)
        a,b=corner,None
        L=[((1,1,0,0),0,1),((2,1,0,0),1,1),((1,2,0,0),0,-1),((1,1,0,0),1,-1)]
        if kind%2: L=[((1,0,0,0),0,1),((2,0,0,0),2,1),((1,0,1,0),0,-1),((1,0,0,0),2,-1)]
        for x,a,s_ in L: e[I[(x,a)]]=s_*Ad(G0(x,a),n)
        return e
    if kind==0: e=rng.normal(size=(len(LK),3))
    elif kind==1:
        e=np.zeros((len(LK),3)); F=faces[rng.integers(4)]; p=rng.integers(len(F.w)); k=F.idx[p][F.idx[p]<len(LK)]; e[k]=rng.normal(size=(len(k),3))
    elif kind==2:
        e=np.zeros((len(LK),3)); F=faces[rng.integers(4)]; n=rng.normal(size=3); e+=n*F.m[:,None]*rng.choice([-1,1]) ; 
    else:
        # internal links carried by covariantly constant direction along paths of one face
        e=rng.normal(size=3)*np.ones((len(LK),3))
    return e
trials=int(sys.argv[2]) if len(sys.argv)>2 else 12
mu=0.01
posg={}
for i,l in enumerate(LK):
    b=np.array(block(l[0]),float)
    if CR[i]: b[l[1]]+=0.5
    posg[i]=b
posA=np.array([posg[i] for i in range(len(LK))])
for t in range(trials):
    z=proj(rng.normal(size=(len(LK),3)) if t%2 else direction(3)+0.2*rng.normal(size=(len(LK),3))); z=toZ(z); z*=R/lens(z).max()
    e1=proj(direction(t%4)); e2=proj(direction((t//4)%4)); 
    if t%3==0: e2=e1
    n1,n2=lens(e1).max(),lens(e2).max(); e1/=n1;e2/=n2
    w1,w2=toZ(e1),toZ(e2)
    # mixed second derivatives
    def second(d1,d2,h=3e-4):
        v={}
        for s1 in (1,-1):
            for s2 in (1,-1):
                a,ys=lift(z+h*(s1*d1+s2*d2)); W=expU(a)
                v[s1,s2]=np.concatenate([[1-plaq(W,*cs)[0]],[1-plaq(W,*p)[0] for p in fsq],[logdens(faces[0],a)],ys[0]])
        m=(v[1,1]-v[1,-1]-v[-1,1]+v[-1,-1])/(4*h*h); first=(v[1,1]+v[1,-1]-v[-1,1]-v[-1,-1])/(4*h)
        return m,first
    m,fi=second(w1,w2)
    l1,l2=lens(e1),lens(e2); W1,A1=Lvec(l1);W2,A2=Lvec(l2)
    rec("|w|<=|x|+|c|",1,1) if False else None
    worst["w"]=max(worst.get("w",0),(lens(w1)/np.maximum(W1,1e-300))[CR|(l1>0)].max())
    F0=faces[0]
    q2=[F.w@((F.inc@A1)*(F.inc@A2)) for F in faces]
    rec("y'",np.linalg.norm(fi[-3:]),X/al*(F0.n@W1))
    rec("y''",np.linalg.norm(m[-3:]),ia*q2[0])
    def four(x,a,b): return [I[(x,a)],I[(mv(x,a),b)],I[(mv(x,b),a)],I[(x,b)]]
    Bc=A1[four(*cs)].sum()*A2[four(*cs)].sum()+sin(thc)*ia*sum(q2)
    rec("corner",m[0],Bc)
    Bf=[A1[four(*p)].sum()*A2[four(*p)].sum()+2*sin(thf)*ia*q2[0] for p in fsq]
    for j in range(3): rec("face sq",m[1+j],Bf[j])
    if e2 is e1 or t%3==0: rec("density (quadratic)",m[4],coef*q2[0])
    worst["density value"]=max(worst.get("density value",0),abs(m[4]))
    # angles
    a,_=lift(z); ang=np.linalg.norm(ql(plaq(expU(a),*cs))); rec("corner angle",ang,thc); rec("|a|",lens(a).max(),X)
    # weighted difference for the corner and face squares
    dvec=np.array([1,1,0,0.]); ph=mu*posA@dvec*40   # exaggerated slope 0.4 to see the effect
    sig=0.4
    ph-=ph[four(*cs)].mean()
    def groups(e,ph): return e*np.exp(ph)[:,None]
    mm,_=second(toZ(groups(e1,ph)),toZ(groups(e1,-ph))); m0,_=second(w1,w1)
    Bq=A1[four(*cs)].sum()**2+sin(thc)*ia*sum(F.w@((F.inc@A1)**2) for F in faces)
    rec("weighted corner (slope 0.4)",mm[0]-m0[0],2*sinh(sig)**2*Bq)
    for j,p in enumerate(fsq):
        Bq=A1[four(*p)].sum()**2+2*sin(thf)*ia*(F0.w@((F0.inc@A1)**2)); rec("weighted face sq (slope 0.4)",mm[1+j]-m0[1+j],2*sinh(sig/2)**2*Bq)
for k,v in worst.items(): print("%-32s %.4f"%(k,v))
