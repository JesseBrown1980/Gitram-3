# closed 4x4 forms of one square, own derivation: D2S, F^2 on the components orthogonal to the axis (complex) and along it
import numpy as np
def mats(t):
    c,s=np.cos(t),np.sin(t); e=np.exp
    D=np.eye(4,dtype=complex)*c; F=np.eye(4,dtype=complex)
    for i in range(4):
        for j in range(i+1,4):
            h=j-i; D[i,j]=e(-1j*t); F[i,j]=1-h/4+h/4*e(-2j*t); D[j,i]=np.conj(D[i,j]); F[j,i]=np.conj(F[i,j])
    return D,F
# independent check of the matrices against group elements
import sys; sys.path.insert(0,"/home/claude/readers/r134/work")
from win import qm,qc,qexp
rng=np.random.default_rng(0)
for _ in range(3):
    U=qexp(rng.normal(size=(4,3))*.3); a=rng.normal(size=(4,3)); sg=[1,1,-1,-1]
    def loop(c,s):
        L=[(qm(U[k],qexp(s*a[k])) if sg[k]>0 else qc(qm(U[k],qexp(s*a[k])))) for k in range(4)]; o=[(c+k)%4 for k in range(4)]
        return qm(qm(L[o[0]],L[o[1]]),qm(L[o[2]],L[o[3]]))
    e=1e-3; f=lambda s:1-loop(0,s)[0]; d2=(-f(2*e)+16*f(e)-30*f(0)+16*f(-e)-f(-2*e))/(12*e*e)
    F2=sum(np.sum(((loop(c,-2*e)-8*loop(c,-e)+8*loop(c,e)-loop(c,2*e))/(12*e))**2) for c in range(4))/4
    pl=loop(0,0); t=np.arctan2(np.linalg.norm(pl[1:]),pl[0]); n=pl[1:]/np.linalg.norm(pl[1:])
    # velocities carried to the end of the word 0
    from win import ad
    L=[U[0],U[1],qc(U[2]),qc(U[3])]; v=[]
    for k in range(4):
        x=a[k]*1. if sg[k]>0 else -a[k]          # right velocity; for inverse letters e^{-sa}U^{-1}: insertion before the letter
        post=np.array([1.,0,0,0]); 
        for m in range(k+1 if sg[k]>0 else k,4): post=qm(post,L[m])
        v.append(ad(qc(post))@x)
    v=np.array(v); par=v@n; e1=np.cross(n,[1,0,0]); e1/=np.linalg.norm(e1); e2=np.cross(n,e1); z=v@e1+1j*(v@e2)
    D,F=mats(t); J=np.ones((4,4)); 
    print("group elements: D2S",d2, np.real(np.conj(z)@D@z)+np.cos(t)*par@J@par, "F2",F2, np.real(np.conj(z)@F@z)+par@J@par)
for inv in (40,36,34,33,30):
    t=1/inv; w=9
    for r in (0,.125,.013):
        w=9
        for th in np.linspace(1e-6,t,200):
            D,F=mats(th); w1=np.linalg.eigvalsh(D-r*F)[0]; w=min(w,w1)
        print("1/%d r=%.3f lowest eigenvalue/delta %.6f  charge/delta %.6f along the axis %.2e"%(inv,r,w/t,1+2*t,4*(np.cos(t)-r)))
