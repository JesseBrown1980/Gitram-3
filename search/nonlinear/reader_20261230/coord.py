from core import *
def Jm(a,x):   # (1-e^{-ad a})/ad a x, series, ad a x = 2 a x x (cross)
    r=x; t=x
    for k in range(1,14): t=-2*jnp.cross(a,t)/(k+1); r=r+t
    return r
def Jinv(a,x): # ad a/(1-e^{-ad a}) x
    th=jnp.sqrt(jnp.sum(a*a,-1,keepdims=True)); c1=jnp.cross(a,x)
    k=jnp.where(th<1e-3,1/3+th**2/45,(1-th/jnp.tan(jnp.where(th<1e-3,1.,th)))/jnp.where(th<1e-3,1.,th)**2)
    return x+c1+k*jnp.cross(a,c1)
class Coord:
    def __init__(s,L,U):
        s.L=L; s.U=jnp.asarray(U); s.F=Field(L,U); s.Sl=Slice(s.F); s.C=s.F.C; s.R=s.F.R
        s.gexp=jax.jit(lambda a: qm(qc(s.C),L.V(qm(s.U,qe(a))))[...,1:])
        s.Sexp=jax.jit(lambda a: L.S(qm(s.U,qe(a))))
        s.gS=jax.jit(jax.grad(s.Sexp))
        s.dg=jax.jit(lambda a,b: jax.jvp(s.gexp,(a,),(b,))[1])
        s.d2g=jax.jit(lambda a,b: jax.jvp(lambda t: jax.jvp(s.gexp,(a+t*b,),(b,))[1],(0.,),(1.,))[1])
        s.d2S=jax.jit(lambda a,b: jnp.sum(b*jax.jvp(jax.grad(s.Sexp),(a,),(b,))[1]))
        s.tau=jax.jit(lambda y: L.tau(s.R,y))
        def Am(a):
            f=lambda i: s.dg(a,s.tau(jnp.zeros((L.nbk,L.d,3)).at[...,i].set(1.)))
            return jnp.stack([f(i) for i in range(3)],-1)
        s.Am=jax.jit(Am)
    def lift(s,z):
        y=jnp.zeros((s.L.nbk,s.L.d,3))
        for it in range(12):
            a=z+s.tau(y); g=s.gexp(a); 
            if float(abs(g).max())<3e-17: break
            y=y-jnp.linalg.solve(s.Am(a),g[...,None])[...,0]
        return z+s.tau(y),y
    def first(s,a,w):          # y' and a'
        A=s.Am(a); y1=-jnp.linalg.solve(A,s.dg(a,w)[...,None])[...,0]; return w+s.tau(y1),y1
    def second(s,a,a1): return -jnp.linalg.solve(s.Am(a),s.d2g(a,a1)[...,None])[...,0]
    def muW(s,a):
        r=[]; gS=s.gS(a)
        for i in range(3):
            t=s.tau(jnp.zeros((s.L.nbk,s.L.d,3)).at[...,i].set(1.)).reshape(-1,3)[s.L.cr]
            r.append(jnp.sum(gS.reshape(-1,3)[s.L.cr]*t,(2,3)))
        return jnp.linalg.solve(jnp.swapaxes(s.Am(a),-1,-2),jnp.stack(r,-1)[...,None])[...,0]
