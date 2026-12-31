"""option A: lift, monotonicity off the fibre, curvature at the larger radii.  Side 6, floating point."""
import sys; sys.path.insert(0,'/home/claude/readers31/B/work/own')
import const as K
from th2 import *
L=Lat(6); O=Ops(L); rng=np.random.default_rng(11)
for name,R in (('T48',1/432),('T60',1/392),('T72',1/372)):
    inv,_,ci,cc=SETS[name]; q=dict(K.SET[name]); c=K.run(q)[1]; al,Xa,d=c['al'],q['Xa'],1/q['inv']; D=np.repeat(np.where(L.internal,ci,cc),3)
    f=np.load('/home/claude/readers31/B/work/own/bg_%d_random.npz'%inv); Ch=Chart(L,O,f['U'],f['C']); Ch.at(np.zeros(O.n)); t=time.time()
    yb=K.EP2*R*R/(2*al); print('==',name,'r=1/%.0f  B(r)=%.9f  A=%.9f  bound of the lift %.3e'%(1/R,R+yb,Xa,yb),'largest first-order residual |Dg(U) z|: ',end='')
    z=Ch.P(rng.normal(size=O.n)); z*=R/norms(L,z).max(); print('%.1e'%abs(Ch.J0@z).max())
    # push the residual: maximise one component of D^2 g[z,z] over |z| <= r, z in Z
    best=0
    for start in range(3):
        z=Ch.P(rng.normal(size=O.n)); z*=R/norms(L,z).max(); m=np.zeros(12*L.nc); m[3*start+start]=1
        for k in range(8):
            G=-(np.asarray(O.vjpg(Ch.U,Ch.C,jnp.array(z),jnp.array(m)))-Ch.J0.T@m); z=push(Ch,G,R)
        h=nl=np.linalg.norm(np.asarray(O.g(Ch.U,Ch.C,jnp.array(z))).reshape(-1,3),axis=1).max(); a,y=Ch.lift(z); best=max(best,h); yy=norms(L,Ch.tau@y).max()
        a2,y2=Ch.lift(z/2)
        print('   pushed residual |h(z)| %.3e = %.3f of nu2 r^2/2; lift %.3e = %.3f of its bound; |a| = 1/%.2f; at z/2 the lift falls by the factor %.3f'%(h,h/(K.EP2*R*R/2),yy,yy/yb,1/norms(L,a).max(),yy/norms(L,Ch.tau@y2).max()),flush=True)
    # monotonicity at trial points off the fibre: |v| = A - r on every face, arbitrary directions
    lo=9; angm=0; hm=0
    Kap=Ch.A0i@np.eye(12*L.nc)                                             # any fixed rotation near 1 serves; use the polar part of A0 per face
    for k in range(4):
        z=Ch.P(rng.normal(size=O.n)); z=np.sign(z)*1. if k==3 else z; z=Ch.P(z); z*=R/norms(L,z).max(); v=rng.normal(size=(4*L.nc,3)); v*=(Xa-R)/np.linalg.norm(v,axis=1,keepdims=True)
        a=z+Ch.tau@v.reshape(-1); J=np.asarray(O.jac(Ch.U,Ch.C,jnp.array(a))); A=J@Ch.tau; hm=max(hm,abs(np.asarray(O.g(Ch.U,Ch.C,jnp.array(a)))).max()); angm=max(angm,L.angles(np.asarray(O.up(Ch.U,jnp.array(a)))).max())
        off=A.copy()
        for i in range(4*L.nc):
            s=slice(3*i,3*i+3); u,sv,vt=np.linalg.svd(Ch.A0[s,s]); B=A[s,s]@(u@vt).T; lo=min(lo,np.linalg.eigvalsh((B+B.T)/2)[0]); off[s,s]=0
    print('   trial points off the fibre (|h| up to %.1e, angles up to 1/%.1f): lowest eigenvalue of the symmetric part of DG %.6f against alpha %.6f; coupling between faces %.1e'%(hm,1/angm,lo,al,abs(off).max()),flush=True)
    Ch.at(np.zeros(O.n)); q0,w,b=lowest(Ch,D,17.5/cc); ww=w; z=np.zeros(O.n)
    for k in range(2):
        h=.01/norms(L,ww).max(); G=(Ch.grad(z+h*ww)-2*Ch.grad(z)+Ch.grad(z-h*ww))/h**2; z=push(Ch,G,R); Ch.at(z); qq,ww,b=lowest(Ch,D,17.5/cc,b)
        print('   |z|=1/%.1f |a|=1/%.2f angle of W 1/%.2f (allowed 1/%d)  quotient %.4f (at z=0 %.4f)  time %.0f'%(1/norms(L,z).max(),1/norms(L,Ch.a).max(),1/L.angles(np.asarray(O.up(Ch.U,Ch.ja))).max(),q['inv'],qq,q0,time.time()-t),flush=True)
