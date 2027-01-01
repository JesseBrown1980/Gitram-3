# formula (2) for single squares and the whole proposition, by gradient ascent over all outer coordinates (b,x,v), 3 blocks per direction, rate 1/35
import numpy as np, jax, jax.numpy as jnp, sys
from su2 import *
L=Lat(3); n=L.n; r=1/35; eta=1e-11; eps=3e-9; d1=1/2800; K=.0078; eps0=eps+4.05*eta; th=.00041
rng=np.random.default_rng(7); key=jax.random.PRNGKey(11)
def setup(Y):
    d,uB,uf,up,lo=L.weights(Y,r); outB=d>0; outF=np.stack([outB&np.roll(outB,-1,axis=a) for a in range(4)],-1)
    rho=np.where(L.kind==1,0,np.where(L.kind==2,np.exp(r/2)-1,np.exp(r)-1)); return dict(d=d,uB=uB,uf=uf,up=up,good=lo>0,outB=outB,outF=outF,rho=rho)
def outer(S,f,v):        # project, keep outer groups only
    b=L.project(f); mask=jnp.where(L.cross,L.blockval(jnp.asarray(S['outF'])),L.blockval(jnp.asarray(S['outB']))[...,None]); return b*mask[...,None], v*jnp.asarray(S['outF'])[...,None]
def repaired(S,b,v,C):
    b2=L.scale(b,S['uB'],S['uf']); return b2,v
def moments(vel):        # mean and mean square of the sum of |b'| over the paths of every face (backtracking counted: slightly larger than for reduced words)
    m1=jnp.zeros((n,)*4); m2=jnp.zeros((n,)*4)
    for l in range(1,5):
        a1=a2=0.
        for a in range(4):
            lf=jnp.roll(vel[...,a],1,axis=a); p1=jnp.roll(m1,1,axis=a); p2=jnp.roll(m2,1,axis=a); q1=L.sh(m1,a); q2=L.sh(m2,a); lb=vel[...,a]
            a1=a1+jnp.where(L.t[a]==1,p1+lf,0.)+jnp.where(L.t[a]==-1,q1+lb,0.); a2=a2+jnp.where(L.t[a]==1,p2+2*lf*p1+lf**2,0.)+jnp.where(L.t[a]==-1,q2+2*lb*q1+lb**2,0.)
        m1=jnp.where(L.level==l,a1/l,m1); m2=jnp.where(L.level==l,a2/l,m2)
    E1=[];E2=[]
    for a in range(4):
        T=vel[...,a]+L.sh(vel[...,a],a)+L.sh(vel[...,a],a,2); A1,A2=m1,m2; B1,B2=L.sh(m1,a,3),L.sh(m2,a,3)
        E1.append(L.blocksum(A1+T+B1)/81); E2.append(L.blocksum(A2+T**2+B2+2*A1*T+2*A1*B1+2*T*B1)/81)
    return jnp.stack(E1,-1),jnp.stack(E2,-1)
def norms(b): return jnp.sqrt((b*b).sum(-1)+1e-60)
def rhs(S,b):            # bracket of (2)
    a=norms(b); E1,_=moments(a); ef=K/(1-K)*E1; efl=L.blockval(ef)
    sq=jnp.where(L.cross,jnp.sqrt(1.05*a**2+21*efl**2),a); vel=jnp.where(L.cross,a+efl,a); _,E2=moments(vel); s2=L.blockval(E2/(1-K))*L.cross
    Np=np.sin(th)*(L.four(vel)**2+L.four(s2)); return .75*eps0**2*(L.kind==4)+.5*Np+1.5*S['rho']**2*L.four(sq)**2
NIT=2
def parts(S,f,v,C):
    b,v=outer(S,f,v); s=L.shift(b,v,C,NIT); W,_=L.links(b,s,C); b2,v2=repaired(S,b,v,C); s2=L.shift(b2,v2,C,NIT); W2,_=L.links(b2,s2,C)
    return L.act(W),L.act(W2),b,W,W2
def adam(fun,z,steps,lr):
    g=jax.jit(jax.value_and_grad(fun)); m=jnp.zeros_like(z); q=jnp.zeros_like(z); best=-1e99; zb=z
    for it in range(1,steps+1):
        val,d=g(z)
        if val>best: best,zb=float(val),z
        m=.9*m+.1*d; q=.99*q+.01*d*d; z=z+lr*m/(1-.9**it)/(jnp.sqrt(q/(1-.99**it))+1e-30)
    return best,zb
if __name__=='__main__':
    for Y in ([(0,0,0,0)],[(0,0,0,0),(1,1,0,0)]):
        S=setup(Y); key,k1,k2=jax.random.split(key,3); C=L.coarse(k1,eps); v=jax.random.normal(k2,(3,)*4+(4,3)); v=v/nrm(v)[...,None]*eta; good=jnp.asarray(S['good']); up=jnp.asarray(S['up'])
        def normal(f):   # cap all links at the bounds of section 2
            b=L.project(f); a=norms(b); cap=jnp.where(L.cross,.0022,.00053); return b/(a/cap).max()
        def ratio(f,sel):
            s0,s1,b,_,_=parts(S,normal(f),v,C); R=(s1-(1-.5*up)*s0)/(up*rhs(S,b)); return (R*sel).sum()
        lo=S['d'].reshape(-1)[L.T].min(-1)
        for kind,name in ((1,'inside'),(2,'face'),(4,'corner')):
            for start in range(1):
                cand=np.argwhere((L.kind==kind)&(lo==1)); p=tuple(cand[rng.integers(len(cand))]); sel=np.zeros((n,)*4+(6,)); sel[p]=1; sel=jnp.asarray(sel)
                # start: big links on the square with curl near zero
                f0=np.asarray(rng.normal(size=(n,)*4+(4,3)))*.05; a,c=PL[p[4]]; x=list(p[:4]); xa=x.copy(); xa[a]=(xa[a]+1)%n; xc=x.copy(); xc[c]=(xc[c]+1)%n; e=np.array([1.,0,0])
                for (q,dd,sg) in ((x,a,1),(xa,c,1),(xc,a,1),(x,c,1)): f0[tuple(q)+(dd,)]=sg*e
                best,zb=adam(lambda f: ratio(f,sel),jnp.asarray(f0),70,.05)
                print('Y',len(Y),name,p,'start %.4f'%float(ratio(jnp.asarray(f0),sel)),'largest left side / right side of (2) after ascent: %.4f'%best,flush=True)
            # all squares at once for the last field
            s0,s1,b,_,_=parts(S,normal(zb),v,C); R=jnp.where(good,(s1-(1-.5*up)*s0)/(up*rhs(S,b)),-9); print('   largest over all good squares for this field %.4f'%float(R.max()),flush=True)
