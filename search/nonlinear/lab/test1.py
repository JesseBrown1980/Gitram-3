exec(open('steps.py').read())
from fractions import Fraction as F
d=1/36; D=1.01*d; nu,nu2=float(nu),float(nu2)
print('background angle 1/%.2f'%(1/float(angles(U).max())),'residual',float(jnp.abs(dS(zero)-vj(zero,mu0)).max()),'lowest eigenvalue of A(0), symmetric part',min(np.linalg.eigvalsh((A+A.T)/2)[0] for A in Amat.reshape(-1,3,3)),'proved 0.96858')
kinds={'random':rng.normal(size=zero.shape),'smooth':None,'aligned':None,'gradient':None}
c=np.array([1.,0,0]); kinds['aligned']=np.broadcast_to(c,zero.shape)*np.sign(rng.normal(size=zero.shape[:-1]))[...,None]
kinds['smooth']=np.broadcast_to(rng.normal(size=(4,3)),zero.shape)+.3*rng.normal(size=zero.shape)
kinds['gradient']=np.array(dS(jnp.array(.01*rng.normal(size=zero.shape))))
mbA=np.zeros((n,)*4+(4,)); nbA=np.zeros((n,)*4+(4,))
for b in range(16):
    for i,l in enumerate(Lk): mbA[tuple(lidx[b][i])]=float(mb[l]); nbA[tuple(lidx[b][i])]=float(nb[l])
cr=~interior
mc=max(float(v) for k,v in m_.items() if k[1]==0 and k[0][0]==1); ncc=max(float(v) for k,v in n_.items() if k[1]==0 and k[0][0]==1); mbA[cr]=mc; nbA[cr]=ncc
for name,k in kinds.items():
    z=Z(jnp.array(k)); z=z*X/ln(z).max(); a,y=chart(z); Xa=ln(a).max(); W=qm(U,ex(a))
    al=1-.031424419-nu*Xa; A=Aof(a); mu=np.linalg.solve(np.swapaxes(A,-1,-2),np.array(jax.vjp(lambda t: Sf(a+tau(t)),jnp.zeros((16,4,3)))[1](1.)[0])[...,None])[...,0]
    Gam=np.array(dS(a)-vj(a,jnp.array(mu))); M1=(216+4*(198*D+54*d)+1.62887*nu)/al; G=(24+1.62887*nbA+M1*mbA)*Xa
    w=Z(jnp.array(rng.normal(size=zero.shape))); w=w/jnp.linalg.norm(w)
    # y'
    dy=np.linalg.solve(A,-np.array(L(a,w))[...,None])[...,0]; ap=w+tau(jnp.array(dy)); xi=J(a,ap)
    # block condition at W
    RW,QW=frames(W); Ad=lambda v: ad(RW,v); rhs=-div(Ad(xi)); om=jnp.zeros((n,)*4+(3,))
    def Dg(o):                                                  # D_W omega with omega given in the frame of the block means
        ph=ad(qc(QW),o); return jnp.stack([ad(qc(W[...,i,:]),ph)-sh(ph,i) for i in range(4)],-2)
    for _ in range(40): om=om+inv_lap(rhs-div(Ad(Dg(om))))
    chk=float(jnp.abs(rhs-div(Ad(Dg(om)))).max()); on=ln(om); wn=ln(w); worst=0
    for b in range(16):
        o=on[tuple(idx[b].T)]; bd=Xa*Om@wn[tuple(lidx[b].T)]; worst=max(worst,(o/bd).max())
    # the identity for the second derivative
    Hg=lambda v,q: jax.jvp(lambda t: jax.grad(lambda s: S(qm(W,ex(s)))-jnp.sum(jnp.array(mu)*g(qm(W,ex(s)),C)))(t),(zero,),(q,))[1]
    HW=lambda p,q: float(jnp.sum(p*Hg(None,q)))
    eps=2e-4; Fz=lambda s: chart(z+s*w,y+s*jnp.array(dy))[0]
    f=lambda s: jax.grad(Sf)(Fz(s))
    # first derivative of F along w is dS(a(s)) . a'(s); differentiate that numerically
    def first(s):
        at=Fz(s); As=Aof(at); dys=np.linalg.solve(As,-np.array(L(at,w))[...,None])[...,0]; return float(jnp.sum(dS(at)*(w+tau(jnp.array(dys)))))
    h=2e-3; num=(8*(first(h)-first(-h))-(first(2*h)-first(-2*h)))/(12*h)
    Rt=np.array(jax.jvp(lambda t: J(t,ap),(a,),(ap,))[1]); Dl=lambda x: float(jnp.sum(jnp.array(Gam)*Jinv(a,x)))
    def Jinv(a,x):
        o=x
        for _ in range(30): o=o+(x-J(a,o))
        return o
    ident=HW(xi,xi)+Dl(jnp.array(Rt))
    Do=Dg(om); xh=xi+Do; H1=HW(xh,xh); sh_=HW(xi,xi)-H1; onx=on; sg=np.stack([onx+np.roll(onx,-1,axis=i) for i in range(4)],-1); gb=G*(1+Xa**2)
    bound=float((gb*(2*ln(xh)*sg+sg**2)).sum())
    low=(12769/1080000+8/400)*(ln(xh)[interior]**2).sum()+(1/400)*(ln(xh)[cr]**2).sum()
    print('%-9s X_a %.6f |y| %.2e (bound %.2e) |mu(W)| %.4f'%(name,Xa,ln(y).max(),nu2*Xa*X/al,ln(mu).max()),
          '| gradient/bound max %.3f'%(ln(Gam)/G).max(),'| dy/bound %.3f'%(ln(dy).max()/(Xa/al*float(np.sqrt((nbA**2).max()))*wn.max()*400)),'| omega/bound %.3f (eq %.0e)'%(worst,chk),
          '| R/bound %.3f'%(ln(Rt)/(.7*Xa*ln(ap)**2+1e-30)).max(),'\n    D2F numeric %.8f identity %.8f | H on slice %.6f certified floor %.6f | slice change %.2e bound %.2e | constraint at W %.0e'%(num,ident,H1,low,sh_,bound,float(jnp.abs(jax.jvp(lambda t: g(qm(W,ex(t)),C),(zero,),(xh,))[1]).max())),flush=True)
