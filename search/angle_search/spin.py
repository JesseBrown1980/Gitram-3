# exact-form test of the pair condition: (S - M1, S - M2, S + M2) sector matrices; how much must the candidate S be scaled?
import sys; from model_b import *
def sectors(M1,M2,N,K,S):
    Z0=np.zeros((n,n)); out=[]
    for t in (1,-1):
        # order z,y,x ; off z-x: K/2 , y-x: N (from 2 x^T N y -> entries +-N)
        out.append(np.block([[S-t*M1,Z0,-K/2],[Z0,S-t*M2,-N.T],[-K.T/2,-N,S+t*M2]]))
    return out
def candidate(q,r,ri):
    a,b,N,K=[r@P3d[k][q]@r for k in range(4)]; A=absS((a+b)/2)+absS((a-b)/2); Bn=absK(N)[0]; Kh=K/2; C=absS((Kh+Kh.T)/2)+absK((Kh-Kh.T)/2)[0]; e,V=la.eigh(A@A+Bn@Bn+C@C); e=np.sqrt(np.maximum(e,1e-14*e[-1])); Ti=(V/e)@V.T; T=.5*((V*e)@V.T+A@Ti@A+Bn@Ti@Bn+C@Ti@C); return T
if __name__=="__main__":
    st=pickle.load(open('r10.pkl','rb')); ev,V=la.eigh(st['H']); w=st['w']; D=(V*np.exp(-(ev-ev[0])))@V.T; D/=np.trace(D); D=.99*D+.01/n*np.eye(n); C=w@D@w; r,ri=sq((C+C.T)/2)
    for q in (0,9,14):
        T=candidate(q,r,ri); a,b,N,K=[r@P3d[k][q]@r for k in range(4)]; t0=time.time(); I=np.eye(n)
        # smallest c with c*T + tiny >= sector maxima : generalized eigenvalue of the coupling against T
        X=sectors(a,b,N,K,np.zeros((n,n))); e,U=la.eigh(T); W=(U/np.sqrt(np.maximum(e,1e-9*e[-1])))@U.T; WW=np.kron(np.eye(3),W); print(q,"needed scale",[round(-la.eigvalsh(WW@x@WW,subset_by_index=[0,0])[0],4) for x in X],round(time.time()-t0,1),flush=True)
        # alternative cheaper candidate: average of |sector coupling| over colours
        Y=[absS(x) for x in X]; S=sum(y[i*n:(i+1)*n,i*n:(i+1)*n] for y in Y for i in range(3))/6; print("   trace: formula",round(np.trace(T),5),"sector average",round(np.trace(S),5))
