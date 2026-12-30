# Own test: the exact return constant  sup |w|/|b|, B*b=0, G*(b-Gw)=0  on one 3^4 block for SU(2) fields with largest plaquette angle exactly delta.
# Adversarial search: conditional gradient (LP over the plaquette polytope, linearised), then exact nonlinear evaluation.
import numpy as np, sys, itertools, time
from scipy.optimize import linprog
from scipy.sparse import csr_matrix, kron, vstack, hstack
import scipy.linalg as sl
rng=np.random.default_rng(int(sys.argv[2]) if len(sys.argv)>2 else 1)
delta=1/float(sys.argv[1]) if len(sys.argv)>1 else 1/36
def qm(p,q):
    a,b,c,d=np.moveaxis(p,-1,0); e,f,g,h=np.moveaxis(q,-1,0)
    return np.stack([a*e-b*f-c*g-d*h,a*f+b*e+c*h-d*g,a*g-b*h+c*e+d*f,a*h+b*g-c*f+d*e],-1)
def qc(p): return p*np.array([1,-1,-1,-1.])
def qexp(v):
    t=np.linalg.norm(v,axis=-1,keepdims=True); return np.concatenate([np.cos(t),v*np.sinc(t/np.pi)],-1)
def ad(q):
    w,x,y,z=np.moveaxis(q,-1,0)
    return np.stack([np.stack([1-2*(y*y+z*z),2*(x*y-w*z),2*(x*z+w*y)],-1),np.stack([2*(x*y+w*z),1-2*(x*x+z*z),2*(y*z-w*x)],-1),np.stack([2*(x*z-w*y),2*(y*z+w*x),1-2*(x*x+y*y)],-1)],-2)
S=list(itertools.product((-1,0,1),repeat=4)); SI={s:i for i,s in enumerate(S)}
def mv(x,a,k=1): y=list(x); y[a]+=k; return tuple(y)
L=[(x,a) for x in S for a in range(4) if x[a]<1]; LI={l:i for i,l in enumerate(L)}
PL=[(x,a,b) for x in S for a in range(4) for b in range(a+1,4) if x[a]<1 and x[b]<1]
RING=np.array([[LI[x,a],LI[mv(x,a),b],LI[mv(x,b),a],LI[x,b]] for x,a,b in PL])
c0=SI[0,0,0,0]; free=[i for i in range(81) if i!=c0]; pos={v:k for k,v in enumerate(free)}
nl=len(L); X=np.array([SI[l[0]] for l in L]); Y=np.array([SI[mv(*l)] for l in L])
B=np.zeros((nl,80))
for k in range(nl):
    if X[k]!=c0: B[k,pos[X[k]]]+=1
    if Y[k]!=c0: B[k,pos[Y[k]]]-=1
BtB=B.T@B; ev=np.linalg.eigvalsh(BtB); 
B3=np.kron(B,np.eye(3)); Pi=B3@np.linalg.solve(B3.T@B3,B3.T); N3=np.eye(3*nl)-Pi
order=sorted(range(81),key=lambda i:sum(map(abs,S[i])))
def means(U):
    """mean over shortest paths from the centre, recursion on the last letter"""
    M=np.zeros((81,4)); 
    for i in order:
        x=S[i]; ax=[a for a in range(4) if x[a]]
        if not ax: M[i]=[1,0,0,0]; continue
        for a in ax:
            if x[a]>0: y=mv(x,a,-1); M[i]+=qm(M[SI[y]],U[LI[y,a]])
            else: y=mv(x,a,1); M[i]+=qm(M[SI[y]],qc(U[LI[x,a]]))
        M[i]/=len(ax)
    return M
def plaq(U): return qm(qm(U[RING[:,0]],U[RING[:,1]]),qc(qm(U[RING[:,3]],U[RING[:,2]])))
def angle(U): 
    p=plaq(U); return np.arctan2(np.linalg.norm(p[:,1:],axis=1),p[:,0])
def field(A,d):
    """scale A so that the largest angle is d"""
    s=d/max(1e-300,angle(qexp(A*1e-6)).max()/1e-6)
    for _ in range(30): s*=d/angle(qexp(A*s)).max()
    return qexp(A*s)
def gradient(U):
    M=means(U); r=np.linalg.norm(M,axis=1); Q=M/r[:,None]
    q=qm(qm(Q[X],U),qc(Q[Y])); h=q+np.array([1,0,0,0.]); h/=np.linalg.norm(h,axis=1,keepdims=True)
    R=ad(h); G=np.zeros((3*nl,240))
    for k in range(nl):
        if X[k]!=c0: j=pos[X[k]]; G[3*k:3*k+3,3*j:3*j+3]+=R[k].T
        if Y[k]!=c0: j=pos[Y[k]]; G[3*k:3*k+3,3*j:3*j+3]-=R[k]
    return G,r.min(),q
def kappa(U):
    G,r,q=gradient(U); K=np.linalg.solve(G.T@G,G.T@N3); u,s,vt=np.linalg.svd(K,full_matrices=False)
    return s[0],u[:,0],vt[0],G,r,q
# linear map A -> eta_e = A_e + nu_x - nu_y
NU=np.zeros((81,nl))
for i in order:
    x=S[i]; ax=[a for a in range(4) if x[a]]
    for a in ax:
        y=mv(x,a,-1 if x[a]>0 else 1); NU[i]+=NU[SI[y]]
        NU[i][LI[(y,a) if x[a]>0 else (x,a)]]+=1 if x[a]>0 else -1
    if ax: NU[i]/=len(ax)
ETA=np.eye(nl)+NU[X]-NU[Y]
CURL=np.zeros((len(PL),nl))
for p,r in enumerate(RING): CURL[p,r]+=[1,1,-1,-1]
f=np.linalg.eigh(BtB)[1][:,0]; f*=np.sign(f.sum())
# self test: first order of q
A=rng.normal(size=(nl,3))*1e-6; _,_,q=gradient(qexp(A)); print("self test of the linear map",abs(q[:,1:]-ETA@A).max()/1e-6)
dirs=[]
for i in range(26):   # directions on the sphere for the inner polyhedral cone
    z=1-(2*i+1)/26; ph=i*np.pi*(3-5**.5); dirs.append([np.sqrt(1-z*z)*np.cos(ph),np.sqrt(1-z*z)*np.sin(ph),z])
dirs=np.array(dirs); dirs=np.vstack([dirs,-dirs])
AU=csr_matrix(np.kron(CURL,np.ones((1,1)))); 
CON=vstack([hstack([csr_matrix(CURL)*d[0],csr_matrix(CURL)*d[1],csr_matrix(CURL)*d[2]]) for d in dirs]).tocsr()
def lp(g):
    """maximise g.A with |curl A|<=1 in every direction of the list; tree gauge: axial links of a maximal tree are zero"""
    tree=[k for k,(x,a) in enumerate(L) if all(x[b]==0 for b in range(a+1,4))]
    fixed=set(tree); bounds=[(0,0) if (k%nl) in fixed else (None,None) for k in range(3*nl)]
    r=linprog(-g.T.reshape(-1),A_ub=CON,b_ub=np.ones(CON.shape[0]),bounds=bounds,method="highs")
    return r.x.reshape(3,nl).T
def grad(U,w,b):
    W=np.zeros((81,3)); W[free]=np.linalg.solve(BtB,w.reshape(80,3)); b=b.reshape(nl,3)
    c=-np.cross(W[X]+W[Y],b)          # derivative with respect to eta_e
    return ETA.T@c
print("lambda",ev[0],"next",ev[1],"delta 1/",1/delta)
best=0; t0=time.time(); limit=float(sys.argv[3]) if len(sys.argv)>3 else 400
def norms(U):
    G,r,q=gradient(U); E=G-B3; F=np.kron(f[:,None],np.eye(3)); 
    pf=np.linalg.norm(np.kron((B@f)[:,None]/np.sqrt(ev[0]),np.eye(3)).T@G@F,ord=-2)**2
    return np.linalg.norm(E,2)/delta, np.linalg.norm(E@F,2)/delta, pf, r
run=0
rec=np.zeros(3)+0; pmin=9
while time.time()-t0<limit:
    run+=1; kind=run%3
    if kind==0: A=rng.normal(size=(nl,3))
    elif kind==1:
        FF=rng.normal(size=(4,4,3)); FF-=FF.transpose(1,0,2); A=np.array([sum(FF[b,a]*x[b] for b in range(4))/2 for x,a in L])
    else: A=rng.normal(size=(nl,1))*np.array([[0,0,1.]])+1e-3*rng.normal(size=(nl,3))
    U=field(A,delta); k,w,b,*_=kappa(U); first=k; hist=[k]
    for it in range(12):
        if time.time()-t0>limit: break
        A=lp(grad(U,w,b)); U2=field(A,delta); k2,w,b,*_=kappa(U2)
        hist.append(k2)
        if k2<k*1.0005: 
            if k2>k: U=U2;k=k2
            break
        U,k=U2,k2
    n=norms(U); rec=np.maximum(rec,[n[0],n[1],0]); pmin=min(pmin,n[2])
    if k>best: best=k; np.save("kappa_best.npy",U)
    print("run",run,"kind",kind,"start %.4f"%first,"after %.4f"%k,"steps",len(hist)-1,"|E|/d %.3f |Ef|/d %.4f proj %.5f minlen %.5f"%n,"angle*36 %.6f"%(angle(U).max()/delta),flush=True)
print("BEST kappa found",best,"max |E|/delta",rec[0],"max |E f|/delta",rec[1],"min projection",pmin)
# adversary for |E(f u)| itself: maximise |E f u|
for s in range(6):
    A=rng.normal(size=(nl,3)); U=field(A,delta); u=np.array([0,0,1.]); 
    fx=np.zeros(81); fx[free]=f; v=0
    for it in range(12):
        G,_,_=gradient(U); Ef=(G-B3)@np.kron(f[:,None],np.eye(3)); uu,ss,vv=np.linalg.svd(Ef,full_matrices=False)
        if ss[0]<=v*1.0005 and it: break
        v=ss[0]; b=uu[:,0].reshape(nl,3); c=-np.cross((fx[X]+fx[Y])[:,None]*vv[0],b); U=field(lp(ETA.T@c),delta)
    print("adversary for |E(fu)|/delta: %.4f  (bound 3.06)"%(v/delta), "kappa there %.4f"%kappa(U)[0],flush=True)
