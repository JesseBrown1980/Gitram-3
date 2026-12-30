from coord import *
rng=np.random.default_rng(2); L=Lat(4,2)
for f in ('random1','flux2'):
    U=jnp.array(np.load('../given/lab/bg_%s.npz'%f)['U'].reshape(-1,4,4)); K=Coord(L,U)
    for scale in (1/1100,1/20):
        z=K.Sl.P(jnp.array(rng.normal(size=(L.ns,4,3)))); z=z*scale/float(jnp.linalg.norm(z,axis=-1).max())
        w=K.Sl.P(jnp.array(rng.normal(size=(L.ns,4,3)))); w=w/float(jnp.linalg.norm(w))
        a,y=K.lift(z); a1,y1=K.first(a,w); y2=K.second(a,a1)
        direct=K.d2S(a,a1)+jnp.sum(K.gS(a)*K.tau(y2))
        W=qm(U,qe(a)); mu=K.muW(a); FW=Field(L,W,C=K.C,mu=mu)
        xi=Jm(a,a1); h=1e-4
        R=jax.jvp(lambda t: Jm(a+t*a1,a1),(0.,),(1.,))[1]
        one=jnp.sum(xi*FW.hess(xi))+jnp.sum(FW.grad()*R)
        Fz=lambda t: float(K.Sexp(K.lift(z+t*w)[0]))
        h=2e-2*min(1,1); num=(-Fz(2*h)+16*Fz(h)-30*Fz(0)+16*Fz(-h)-Fz(-2*h))/(12*h*h)
        alt=nz(L.V(W)); 
        print(f,'scale %.4g'%scale,'direct',float(direct),'identity(1)',float(one),'diff',float(one-direct),'finite difference',num,'| R term',float(jnp.sum(FW.grad()*R)),'constraint',float(abs(K.gexp(a)).max()),'C_W=C_U',float(abs(alt-K.C).max()),
          'max|R|/(.7|a||a1|^2)',float(jnp.max(jnp.linalg.norm(R,axis=-1)/(0.7*jnp.linalg.norm(a,axis=-1)*jnp.sum(a1**2,-1)))))
        # with tau_W multiplier instead: does it differ
        mu2=Field(L,W).mu; print('   |mu(W)-mu_tauW| max',float(abs(mu-mu2).max()))
