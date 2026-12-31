# sup over w in Z of (n.w_l)^2/D^2F[w,w] and (n.Phi_p(w))^2/D^2F[w,w] at z=0 and at points of Omega pushed by the third derivative; also |D_W omega| on a block
import sys, time, math
from num import *
kind=sys.argv[1]; T0=time.time(); f=Field(kind); L=f.L;O=f.O;Ch=f.Ch;n=O.n; rng=np.random.default_rng(7); P=Ch.P
say=lambda *a: print(*a,'  [%.0f s]'%(time.time()-T0),flush=True)
def cg(e,x0=None,tol=1e-8):
    b=P(e); x=np.zeros(n) if x0 is None else x0; r=b-P(Ch.H(x)); p=r; rr=r@r; bb=b@b
    for k in range(200):
        if rr<tol*tol*bb: break
        q=P(Ch.H(p)); a=rr/(p@q); x=x+a*p; r=r-a*q; r2=r@r; p=r+r2/rr*p; rr=r2
    return x
PROOF=dict(cross=2.562135,internal=.241700,corner=2.350111,face=1.867575,inside=1.848670)
def func(name):
    e=np.zeros(n)
    if name[0]=='link':
        x,a=name[1]; e[3*(4*L.id[tuple(t%6 for t in x)]+a)+name[2]]=1
    else:
        x,q=name[1]; r_=np.zeros(18*L.V); r_[3*(6*L.id[tuple(t%6 for t in x)]+q)+name[2]]=1; e=f.FT@r_
    return e
pl={(a,b):k for k,(a,b) in enumerate(zip(L.pa,L.pb))}
T=[('cross',('link',((1,0,0,0),0),2)),('cross',('link',((1,1,1,1),0),1)),('internal',('link',((0,1,1,1),0),0)),('internal',('link',((0,0,0,0),0),0)),('corner',('sq',((1,1,0,0),pl[0,1]),2)),('corner',('sq',((1,1,1,1),pl[0,1]),0)),('face',('sq',((1,0,0,0),pl[0,1]),1)),('face',('sq',((1,0,1,1),pl[0,1]),1)),('inside',('sq',((0,0,1,1),pl[0,1]),1))]
for typ,nm in T:
    e=func(nm); Ch.at(np.zeros(n)); w=cg(e); v0=e@w; vals=[v0]; z=np.zeros(n)
    for k in range(2):
        h=.004/np.linalg.norm(w.reshape(-1,3),axis=1).max(); g=(Ch.grad(z+h*w)-2*Ch.grad(z)+Ch.grad(z-h*w))/h**2
        z=f.lp(-g,100); Ch.at(z); w=cg(e,w); vals.append(e@w)
    say('%-9s %-34s'%(typ,nm[1:]),'z=0: %.5f pushed: '%v0,' '.join('%.5f'%v for v in vals[1:]),' proved %.4f  ratio %.3f'%(PROOF[typ],max(vals)/PROOF[typ]),'viol',np.round(f.viol(z),3))
