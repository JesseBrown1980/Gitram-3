# minimal-trace S with S (x) I3 >= both sector matrices (whitened), by monotone polar iterations on the dual, in the metric of the formula candidate
from spin import *
def pw(A,p): e,V=la.eigh((A+A.T)/2); return (V*np.maximum(e,1e-14*e[-1])**p)@V.T
def solve(q,r,ri,its=80,keep=2e-3,sigma=1.4,B0=None,ext=.004):
    T=candidate(q,r,ri); e,U=la.eigh(T); U=U[:,e>keep*e[-1]]; k=U.shape[1]; Tk=U.T@T@U; h=pw(Tk,.5); hi=pw(Tk,-.5); m=[hi@(U.T@(r@P3d[z][q]@r)@U)@hi for z in range(4)]; a,b,N,K=m
    def mulX(t,B):          # B: 3 blocks (3,k,m)
        z,y,x=B; return np.array([t*a@z+.5*K@x, t*b@y+N.T@x, .5*K.T@z+N@y-t*b@x])
    rng=np.random.default_rng(0); B=rng.normal(size=(2,3,k,k)) if B0 is None else B0
    def polar(G): K_=h@np.concatenate([g for s in G for g in s],1); P_=pw(K_@K_.T,-.5)@K_; P_=h@P_; return P_.reshape(k,6,-1).transpose(1,0,2).reshape(2,3,k,-1),K_
    B,_=polar(B)
    for it in range(its):
        G=np.array([mulX(t,B[s])+sigma*B[s] for s,t in enumerate((1,-1))]); B,K_=polar(G)
    L=hi@pw(K_@K_.T,.5)@hi-sigma*np.eye(k); L=(L+L.T)/2      # multiplier in relative coordinates
    dual=float(np.trace(Tk@L)); L=L+.01*np.eye(k); si=pw(np.maximum(1,1)*L,-.5)
    top=0
    for t in (1,-1): Xr=np.block([[t*a,np.zeros((k,k)),.5*K],[np.zeros((k,k)),t*b,N.T],[.5*K.T,N,-t*b]]); I3=np.kron(np.eye(3),si); top=max(top,la.eigvalsh(I3@Xr@I3,subset_by_index=[3*k-1]*2)[0])
    Sk=h@L@h*max(top,0); S=U@Sk@U.T; rest=T-U@Tk@U.T
    # complement: add a little of the formula candidate so that the truncated directions are covered; exact scale tested on the full space
    S=S*(1+ext)+.02*T+1.5*rest; X=sectors(*[r@P3d[z][q]@r for z in range(4)],np.zeros((n,n))); W=pw(S,-.5); f=max(-la.eigvalsh(np.block([[W@x[i*n:(i+1)*n,j*n:(j+1)*n]@W for j in range(3)] for i in range(3)]),subset_by_index=[0,0])[0] for x in X)
    return S*f,np.trace(S)*f,dual,np.trace(T),f,B,k
if __name__=="__main__":
    st=pickle.load(open('r10.pkl','rb')); ev,V=la.eigh(st['H']); w=st['w']; D=(V*np.exp(-(ev-ev[0])))@V.T; D/=np.trace(D); D=.99*D+.01/n*np.eye(n); C=w@D@w; r,ri=sq((C+C.T)/2)
    for q in (0,9,14):
        for its in (40,120): t0=time.time(); S,tr1,dual,tr0,f,B,k=solve(q,r,ri,its); print(q,"dim",k,"its",its,"formula",round(tr0,5),"certifiable",round(tr1,5),"cannot be below",round(dual,5),"scale",round(f,3),round(time.time()-t0,1),flush=True)
