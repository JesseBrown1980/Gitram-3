# single-square test of Theorem W+ (Review 130): D2S_p - F_p^2 >= -(th+2th^2) sum|a|^2 ; also corner identities
import numpy as np
def cr(u):
    x,y,z=u; return np.array([[0,-z,y],[z,0,-x],[-y,x,0.]])
def Ad(n,t): # rotation by exp(t n) in quaternion angle t -> 2t
    K=cr(n); return np.eye(3)+np.sin(2*t)*K+(1-np.cos(2*t))*K@K
for th in (1/72,.01265,1/40,.1):
    n=np.array([0,0,1.]); L=Ad(n,th)
    # loop at c0: L e^{v1}e^{v2}e^{v3}e^{v4}; velocities at cut 0. Cut k: move first k letters behind: L' = conj
    I=np.eye(3)
    H=np.zeros((12,12)); F=np.zeros((12,12))
    # D2S at cut 0
    W=np.hstack([I]*4); H+=np.cos(th)*W.T@W
    P=np.sin(th)*n
    for i in range(4):
        for j in range(i+1,4):
            # 2 P.(vi x vj) = vi^T [..] vj : P.(vi x vj)= vi.(vj x P)= -vi.(P x vj) 
            M=-cr(P); B=np.zeros((12,12)); B[3*i:3*i+3,3*j:3*j+3]=M; H+=B+B.T
    # w at the other corners: word L e1 e2 e3 e4 = e1.. moved: corner k: e_{k+1}..e4 L e1..ek -> velocities v_{k+1..4} carried through L^-1... norm of sum
    for k in range(4):
        W=np.hstack([ (I if j<k else L.T) for j in range(4)])  # rows: letters 1..k uncarried, later ones carried by L^{-1}
        F+=W.T@W/4
    e=np.linalg.eigvalsh(H-F)[0]
    print(th,'min eig',e,'bound',-(th+2*th*th),'ratio',e/-(th+2*th*th))
