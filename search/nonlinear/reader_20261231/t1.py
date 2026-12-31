import sys; sys.path.insert(0,'/home/claude/readers31/B/work/own')
from lat import *; import time
L=Lat(6); rng=np.random.default_rng(1); t=time.time()
U=np.asarray(qexp(jnp.array(rng.normal(size=(L.V,4,3))*.3)))
F=Field(L,U); n=3*L.E
# gauge covariance and the reduced-word mean by brute force on one face
g=np.array(nrm(jnp.array(rng.normal(size=(L.V,4))))); g[L.centres]=[1,0,0,0]; g=jnp.array(g)
U2=jnp.stack([qm(qm(g,F.U[:,a]),qc(g[L.f[a]])) for a in range(4)],1)
print('S',float(L.S(F.U)),float(L.S(U2)),'gauge: S',float(L.S(F.U)-L.S(U2)),'V',float(abs(L.Vf(F.U)-L.Vf(U2)).max()))
# brute force V for centre 0 axis 2
import const as K
def path(U,c,ax,w):
    q=np.array([1.,0,0,0]); 
    for (x,a),sg in w: pass
tot=np.zeros(4); Un=np.asarray(F.U); mul=lambda p,q:np.asarray(qm(jnp.array(p),jnp.array(q)))
def qmn(p,q):
    a,b=p[0],p[1:]; c,d=q[0],q[1:]; return np.concatenate([[a*c-b@d],a*d+c*b+np.cross(b,d)])
ax=2
def tr(x,a):
    y=list(x); y[0],y[ax]=y[ax],y[0]; return L.id[tuple(t%6 for t in y)],{0:ax,ax:0}.get(a,a)
for p,w in K.W:
    q=np.array([1.,0,0,0])
    for (x,a),sg in w:
        i,b=tr(x,a); u=Un[i,b]; q=qmn(q,u if sg>0 else u*np.array([1,-1,-1,-1]))
    tot+=p*q
k=list(L.centres).index(L.id[0,0,0,0]); print('V brute force',abs(tot-np.asarray(L.Vf(F.U))[k,ax]).max())
v=jnp.array(rng.normal(size=n)); mu=jnp.array(rng.normal(size=L.nc*12)); z=jnp.zeros(n)
h=1e-4; fd=(F.dlag(h*v,mu)-F.dlag(-h*v,mu))/(2*h); print('hvp',float(abs(fd-F.hvp(z,mu,v)).max()))
t0=time.time(); 
for _ in range(5): F.hvp(z,mu,v).block_until_ready()
print('hvp time',(time.time()-t0)/5,'total',time.time()-t)
