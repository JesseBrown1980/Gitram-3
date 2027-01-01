# density J_f of a face: change of log J_f per unit of the weight when b, b', x are scaled with different factors
import re
src=open('/home/claude/readers0101/H/work/t_shift.py').read(); exec(src[:src.index('def ratios')])
def logJ(b,v):
    s=shift(b,v); A=jax.jacfwd(lambda t: shift(b,t))(v); full=b[432:]+s; t2=(full**2).sum(-1); lj=2*jnp.log(sinc2(t2)).sum(); w2=(v**2).sum()
    return lj+jnp.log(jnp.abs(jnp.linalg.det(A)))
rng=np.random.default_rng(1)
def rate(z):
    f,rt=z; b=prep(f); rt=jnp.tanh(rt)[grp][:,None]; return jax.jvp(lambda t: logJ(b*(1-t*rt),v),(0.,),(1.,))[1]
g=jax.jit(jax.value_and_grad(lambda z: jnp.abs(rate(z))))
for st in range(2):
    z=(jnp.asarray(rng.normal(size=(459,3))),jnp.asarray(rng.normal(size=3)*2)); m=[0*a for a in z]; s=[0*a for a in z]; first=float(g(z)[0])
    for it in range(1,201):
        val,d=g(z); m=[.9*a+.1*b for a,b in zip(m,d)]; s=[.99*a+.01*b*b for a,b in zip(s,d)]; z=tuple(a+.05*c/(1-.9**it)/(jnp.sqrt(e/(1-.99**it))+1e-14) for a,c,e in zip(z,m,s))
    print('log J_f per unit weight: start %.2e after ascent %.2e (allowed 0.1)'%(first,float(val)),flush=True)
