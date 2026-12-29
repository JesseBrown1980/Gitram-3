# minimal-trace S with S (x) 1_3 >= both spin sectors of the pair map, in the metric of the formula candidate; splitting method with exact projections
from spin import *
def solve(q,r,ri,its=200,keep=1e-4,a=.01,rho=None,s0=None,info=False):
    T=candidate(q,r,ri); e,U=la.eigh(T); m_=e>keep*e[-1]; U1=U[:,m_]; k=U1.shape[1]; t=e[m_]; hi=1/np.sqrt(t); X=[]
    a_,b_,N,K=[hi[:,None]*(U1.T@(r@P3d[z][q]@r)@U1)*hi[None,:] for z in range(4)]; Z0=np.zeros((k,k))
    for g in (1,-1): X.append(np.block([[g*a_,Z0,.5*K],[Z0,g*b_,N.T],[.5*K.T,N,-g*b_]]))
    s=np.eye(k) if s0 is None else s0; W=[np.zeros((3*k,3*k)) for _ in X]; w=t/t.sum(); rho=rho or 1.; I3=np.eye(3); best=None
    c=np.sqrt(w[:,None]*w[None,:])                                    # objective sum w_i s_ii ; step in the metric of the weights
    lam=np.array([1.]*k)
    for it in range(its):
        E=np.kron(I3,s); Z=[]
        for i,x in enumerate(X): ev,V=la.eigh(E-x+W[i],driver='evd'); Z.append((V*np.maximum(ev,0))@V.T)
        A=sum((Z[i]+X[i]-W[i])[j*k:(j+1)*k,j*k:(j+1)*k] for i in range(2) for j in range(3))/6; s=A-np.diag(w)/(6*rho)*k*.05; s=(s+s.T)/2; E=np.kron(I3,s)
        for i,x in enumerate(X): W[i]+=E-x-Z[i]
    viol=max(0,-min(la.eigvalsh(np.kron(I3,s)-x,subset_by_index=[0,0])[0] for x in X)); s1=s+(viol+1e-4)*np.eye(k)
    S=(U1*np.sqrt(t))@s1@(U1*np.sqrt(t)).T; rest=(U[:,~m_]*np.maximum(e[~m_],0))@U[:,~m_].T
    if info: print(q,'k',k,'value',round(float(t@np.diag(s)),6),'violation',round(viol,5),'with it',round(float(t@np.diag(s1)),6),'formula',round(float(t.sum()),6),'rest',float(np.trace(rest)))
    return S,rest,s
def certifiable(q,r,ri,its=120,keep=1e-4,a=.002,b=5.,s0=None):
    """whitened S that passes both sectors on the full space, and the state for a warm start"""
    S,rest,s=solve(q,r,ri,its,keep); T=candidate(q,r,ri); X=sectors(*[r@P3d[z][q]@r for z in range(4)],np.zeros((n,n))); M=S+a*T+b*rest; e,V=la.eigh(M); W=(V/np.sqrt(np.maximum(e,1e-14*e[-1])))@V.T
    f=max(-la.eigvalsh(np.block([[W@x[i*n:(i+1)*n,j*n:(j+1)*n]@W for j in range(3)] for i in range(3)]),subset_by_index=[0,0])[0] for x in X); return M*f*1.0005,f
