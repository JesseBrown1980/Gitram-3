# local tests on one square: largest quotient found (must be <= 1). Own quaternion code, random starts + Nelder/BFGS ascent
import numpy as np, math
from scipy.optimize import minimize
rng=np.random.default_rng(3)
def q(a):
    t=np.linalg.norm(a); return np.concatenate([[math.cos(t)],(math.sin(t)/t if t>1e-14 else 1.)*a])
def m(p,r): return np.concatenate([[p[0]*r[0]-p[1:]@r[1:]],p[0]*r[1:]+r[0]*p[1:]+np.cross(p[1:],r[1:])])
c=lambda p:p*np.array([1,-1,-1,-1.]); 
Ad=lambda p,v:m(m(p,np.concatenate([[0],v])),c(p))[1:]
ang=lambda p:math.atan2(np.linalg.norm(p[1:]),p[0])
def J(a,v,s=1):
    """J(s a) v, J=(1-exp(-ad a))/ad a, by quadrature-free series"""
    out=np.zeros(3); t=v.copy(); k=1
    for k in range(1,14):
        out=out+t/math.factorial(k); t=-s*2*np.cross(a,t)
    return out
X=0.0070859505; B=480.
def ball(v,R): n=np.linalg.norm(v); return v*(R/n if n>R else 1)
def setup(x,th=1/B):
    U=[q(3*x[3*i:3*i+3]) for i in range(3)]; a=[ball(X*x[9+3*i:12+3*i],X) for i in range(4)]
    n=x[21:24]/np.linalg.norm(x[21:24]); L=q(th*n)                       # loop at x: U1 U2 U3^-1 U4^-1 = L -> U4 = L^-1 U1 U2 U3^-1
    U1,U2,U3=U; U4=m(c(L),m(m(U1,U2),c(U3))); return [U1,U2,U3,U4],a
def loops(U):
    s=[U[0],U[1],c(U[2]),c(U[3])]; out=[]
    for k in range(4):
        p=np.array([1.,0,0,0])
        for i in range(4): p=m(p,s[(k+i)%4])
        out.append(p)
    return out                                                              # corners x, xa, xab, xb
def Phi(U,a): return Ad(c(U[1]),a[0])+a[1]-a[2]-Ad(c(U[2]),a[3])
def mv(U,a): return [m(u,q(v)) for u,v in zip(U,a)]
def f1(x):  # distance of the loop at x from its value at U, minus |Phi(a)|, over 2X^2
    U,a=setup(x); W=mv(U,a); d=2*math.asin(min(1,np.linalg.norm(loops(W)[0]-loops(U)[0])/2)); return (d-np.linalg.norm(Phi(U,a)))/(2*X*X)
def f1b(x): # the angle itself: (theta(W)-1/B-|Phi|)/(2X^2)
    U,a=setup(x); return (ang(loops(mv(U,a))[0])-1/B-np.linalg.norm(Phi(U,a)))/(2*X*X)
def f2(x):  # other corners: |Im W_c - Im U_c| - |Im W_x - Im U_x| over 4X/B
    U,a=setup(x); W=loops(mv(U,a)); V=loops(U); d=[np.linalg.norm(p[1:]-r[1:]) for p,r in zip(W,V)]; return (max(d)-d[0])/(4*X/B)
def f2c(x): # the constant as a whole for a square inside a block, with |Phi(a)| scaled to r=1/177 if larger
    U,a=setup(x); r=1/177.; n=np.linalg.norm(Phi(U,a)); s=min(1,r/n); a=[s*v for v in a]; W=loops(mv(U,a)); V=loops(U)
    return max(np.linalg.norm(p[1:]-t[1:]) for p,t in zip(W,V))/(r+2*X*X+4*X/B)
def wc(U,v,k):
    """norm of the first variation of the loop at corner k for right velocities v; exact"""
    p=loops(U)[k]; s=[U[0],U[1],c(U[2]),c(U[3])]; vel=[v[0],v[1],-Ad(U[2],v[2]),-Ad(U[3],v[3])]
    tot=np.zeros(3)
    for i in range(4):
        t=vel[(k+i)%4]
        for j in range(i+1,4): t=Ad(c(s[(k+j)%4]),t)
        tot=tot+t
    return tot
def f3(x):  # Section 6 step 3, corner k: | |w_c^W(J a')| - |w_c^U(a')| | <= X(3 near,1 far)
    U,a=setup(x[:24]); ap=[x[24+3*i:27+3*i] for i in range(4)]; W=mv(U,a); xi=[J(u,v) for u,v in zip(a,ap)]
    near={0:(0,3),1:(0,1),2:(1,2),3:(2,3)}; best=0
    for k in range(4):
        d=abs(np.linalg.norm(wc(W,xi,k))-np.linalg.norm(wc(U,ap,k))); den=X*sum((3 if i in near[k] else 1)*np.linalg.norm(ap[i]) for i in range(4)); best=max(best,d/den)
    return best
def f4(x):  # Section 6 step 1: | |w_c| - |Phi| | at U against (2/B) sum over the links on the way
    U,a=setup(x[:24]); ap=[x[24+3*i:27+3*i] for i in range(4)]; P=np.linalg.norm(Phi(U,ap)); N=[np.linalg.norm(v) for v in ap]
    way={1:N[0],3:N[3],2:min(N[0]+N[1],N[2]+N[3])}
    return max(abs(np.linalg.norm(wc(U,ap,k))-P)/(2/B*way[k]) for k in (1,2,3))
def f0(x):  # |w_x| = |Phi| exactly
    U,a=setup(x[:24]); ap=[x[24+3*i:27+3*i] for i in range(4)]; return abs(np.linalg.norm(wc(U,ap,0))-np.linalg.norm(Phi(U,ap)))
def f5(x):  # Section 6 step 4: commutator: |w_c(D omega)| / (2 theta |omega_c|), theta=1/72
    U,_=setup(x[:24],1/72.); o=[x[24+3*i:27+3*i] for i in range(4)]    # sites x,xa,xab,xb
    st=[0,1,3,0]; en=[1,2,2,3]; v=[Ad(c(U[i]),o[st[i]])-o[en[i]] for i in range(4)]
    return max(np.linalg.norm(wc(U,v,k))/(2/72*np.linalg.norm(o[k])) for k in range(4))
def climb(f,n,name,starts=24,free=False):
    best=-9
    for s in range(starts):
        x=rng.normal(size=n)
        for it in range(2):
            r=minimize(lambda y:-f(y),x,method='BFGS',options=dict(maxiter=150,gtol=1e-9)); x=r.x
        best=max(best,-r.fun)
    print('%-70s largest quotient %.6f'%(name,best),flush=True)
print('identity |w_x|=|Phi_p|: largest difference',max(f0(rng.normal(size=36)) for _ in range(200)))
climb(f1,24,'distance of a square: (dist-|Phi(a)|)/2X^2'); climb(f1b,24,'angle of a square: (angle-1/B-|Phi(a)|)/2X^2'); climb(f2,24,'other corner: extra change / (4X/B)'); climb(f2c,24,'change from any corner / (r+2X^2+4X/B)')
climb(f3,36,'section 6 step 3, factors 3,1,1,3'); climb(f4,36,'section 6 step 1, (2/B) per link'); climb(f5,36,'section 6 step 4, 2 theta |omega_c|',8)
