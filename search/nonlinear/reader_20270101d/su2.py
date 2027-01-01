# Own SU(2) lattice code (JAX, float64) for a torus of LB blocks per direction. Independent of the exploration scripts.
import jax, jax.numpy as jnp, numpy as np
from itertools import product
jax.config.update('jax_enable_x64', True)
def qm(p, q):
    a, b, c, d = jnp.moveaxis(p, -1, 0); e, f, g, h = jnp.moveaxis(q, -1, 0)
    return jnp.stack([a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g, a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e], -1)
cj = lambda p: p*jnp.array([1., -1, -1, -1])
def sinc2(t2):  # sin(t)/t as function of t^2, smooth at 0
    t2s = jnp.where(t2 < 1e-4, 1., t2); t = jnp.sqrt(t2s)
    return jnp.where(t2 < 1e-4, 1-t2/6+t2**2/120-t2**3/5040, jnp.sin(t)/t)
def cos2(t2):
    t2s = jnp.where(t2 < 1e-4, 1., t2); return jnp.where(t2 < 1e-4, 1-t2/2+t2**2/24-t2**3/720, jnp.cos(jnp.sqrt(t2s)))
def qe(v):
    t2 = (v*v).sum(-1, keepdims=True); return jnp.concatenate([cos2(t2), v*sinc2(t2)], -1)
def ql(p):  # log, |angle| <= pi
    im = p[..., 1:]; s2 = (im*im).sum(-1, keepdims=True); s2s = jnp.where(s2 < 1e-60, 1., s2); s = jnp.sqrt(s2s)
    return im*jnp.where(s2 < 1e-60, 1., jnp.arctan2(s, p[..., :1])/s)
unit = lambda p: p/jnp.sqrt((p*p).sum(-1, keepdims=True))
PL = [(a, c) for a in range(4) for c in range(a+1, 4)]
class Lat:
    def __init__(self, LB):
        self.LB = LB; n = self.n = 3*LB; g = np.indices((n,)*4); self.B = g//3; self.t = t = g % 3-1
        self.cross = np.stack([t[a] == 1 for a in range(4)], -1)
        self.level = np.abs(t).sum(0)
        self.sh = lambda f, a, k=1: jnp.roll(f, -k, axis=a)
        # projector on slice
        sites = list(product((-1, 0, 1), repeat=4)); ix = {s: i for i, s in enumerate(sites)}
        ll = [(x, a) for x in sites for a in range(4) if x[a] < 1]
        D = np.zeros((216, 81))
        for i, (x, a) in enumerate(ll):
            y = list(x); y[a] += 1; D[i, ix[x]] += 1; D[i, ix[tuple(y)]] -= 1
        self.D = D; self.proj = np.eye(216)-D@np.linalg.pinv(D); self.sites = sites; self.ll = ll
        self.gidx = np.array([[np.ravel_multi_index(tuple((3*b[j]+1+x[j]) for j in range(4))+(a,), (n,)*4+(4,)) for x, a in ll] for b in product(range(LB), repeat=4)])
        z = sites.index((0, 0, 0, 0)); self.free = [i for i in range(81) if i != z]
        self.Dg = D[:, self.free]; self.K = np.linalg.pinv(self.Dg)
        self.sidx = np.array([[np.ravel_multi_index(tuple((3*b[j]+1+x[j]) for j in range(4)), (n,)*4) for x in sites] for b in product(range(LB), repeat=4)])
        # T(p): blocks touched
        self.T = []
        for a, c in PL:
            bb = []
            for s in ((0, 0), (1, 0), (0, 1), (1, 1)):
                q = [g[j]+(s[0] if j == a else 0)+(s[1] if j == c else 0) for j in range(4)]
                bb.append(np.ravel_multi_index(tuple((q[j] % n)//3 for j in range(4)), (LB,)*4))
            self.T.append(np.stack(bb, -1))
        self.T = np.stack(self.T, -2)  # n^4,6,4
        self.kind = np.array([[len(set(r)) for r in row] for row in self.T.reshape(-1, 6, 4)]).reshape((n,)*4+(6,))
        self.owner = np.ravel_multi_index(tuple(self.B), (LB,)*4)
    def blockval(self, f):  # f[LB^4,...] to sites
        return f[tuple(self.B)]
    def project(self, b):
        f = b.reshape(-1, 3); v = f[self.gidx]; v = jnp.einsum('ij,bjc->bic', jnp.asarray(self.proj), v)
        f = f.at[self.gidx].set(v); b = f.reshape(b.shape)
        m = self.facemean(b); return b-self.cross[..., None]*self.blockval(m)
    def blocksum(self, f):  # sum over the 81 sites of each block
        LB = self.LB; s = f.shape[4:]
        return f.reshape((LB, 3, LB, 3, LB, 3, LB, 3)+s).sum((1, 3, 5, 7))
    def facemean(self, b): return self.blocksum(b*self.cross[..., None])/27   # LB^4,4,3
    def links(self, b, s, C):  # b: internal slice part and x; s[LB^4,4,3]
        full = b+self.cross[..., None]*self.blockval(s); W = qe(full)
        return jnp.where(self.cross[..., None], qm(W, self.blockval(C)), W), full
    def M(self, W):  # mean of shortest paths from the block centre
        M = jnp.where((self.level == 0)[..., None], jnp.array([1., 0, 0, 0]), 0.)
        for l in range(1, 5):
            acc = 0.
            for a in range(4):
                fwd = qm(jnp.roll(M, 1, axis=a), jnp.roll(W[..., a, :], 1, axis=a)); bwd = qm(self.sh(M, a), cj(W[..., a, :]))
                acc = acc+jnp.where((self.t[a] == 1)[..., None], fwd, 0.)+jnp.where((self.t[a] == -1)[..., None], bwd, 0.)
            M = jnp.where((self.level == l)[..., None], acc/l, M)
        return M
    def V(self, W):
        M = self.M(W); out = []
        for a in range(4):
            U = W[..., a, :]; T = qm(qm(U, self.sh(U, a)), self.sh(U, a, 2))
            out.append(self.blocksum(qm(qm(M, T), cj(self.sh(M, a, 3))))/81)
        return jnp.stack(out, -2)
    def resid(self, b, s, v, C):
        W, _ = self.links(b, s, C); return qm(qm(self.V(W), cj(C)), cj(qe(v)))[..., 1:]
    def shift(self, b, v, C, it=6):
        s = v
        for _ in range(it): s = s-self.resid(b, s, v, C)
        return s
    def plaq(self, W):
        return jnp.stack([qm(qm(W[..., a, :], self.sh(W[..., c, :], a)), cj(qm(W[..., c, :], self.sh(W[..., a, :], c)))) for a, c in PL], -2)
    def ang2(self, W):  # vector log of every square
        return ql(self.plaq(W))
    def act(self, W):  # 1-cos, accurate for small angles: 2 sin^2(theta/2)
        P = self.plaq(W); im2 = (P[..., 1:]**2).sum(-1); return jnp.where(P[..., 0] > 0, im2/(1+P[..., 0]), 1-P[..., 0])
    def dist(self, Y):
        LB = self.LB; g = np.indices((LB,)*4); d = np.full((LB,)*4, 999)
        for y in Y:
            e = sum(np.minimum((g[i]-y[i]) % LB, (y[i]-g[i]) % LB) for i in range(4)); d = np.minimum(d, e)
        return d
    def weights(self, Y, r):
        d = self.dist(Y); uB = np.exp(-r*d); df = np.stack([np.minimum(d, np.roll(d, -1, axis=a)) for a in range(4)], -1); uf = np.exp(-r*df)
        dp = d.reshape(-1)[self.T]; up = np.exp(-r*(dp.min(-1)+dp.max(-1))/2); return d, uB, uf, up, dp.min(-1)
    def scale(self, b, uB, uf):  # multiply groups by 1-u
        fac = jnp.where(self.cross, 1-self.blockval(jnp.asarray(uf)), (1-self.blockval(jnp.asarray(uB)))[..., None]); return b*fac[..., None]
    def four(self, h):  # sum of link scalars around squares
        return jnp.stack([h[..., a]+self.sh(h[..., c], a)+h[..., c]+self.sh(h[..., a], c) for a, c in PL], -1)
    def gaugefix(self, W, it=12):  # into the slice: own iteration.  returns h, b_internal
        M = self.M(W); h = unit(M)
        def trans(h):
            return jnp.stack([qm(qm(h, W[..., a, :]), cj(self.sh(h, a))) for a in range(4)], -2)
        for _ in range(it):
            X = ql(trans(h)).reshape(-1, 3)[self.gidx]          # block,216,3
            e = -jnp.einsum('ij,bjc->bic', jnp.asarray(self.K), X)   # B eta = eta_x-eta_y
            full = jnp.zeros((self.LB**4, 81, 3)).at[:, jnp.array(self.free)].set(e)
            eta = jnp.zeros((self.n**4, 3)).at[self.sidx].set(full).reshape((self.n,)*4+(3,))
            h = qm(qe(eta), h)
        return h, trans(h)
    def coarse(self, key, size):
        k1, k2 = jax.random.split(key); g = unit(jax.random.normal(k1, (self.LB,)*4+(4,))); e = jax.random.normal(k2, (self.LB,)*4+(4, 3))
        def mk(x): return jnp.stack([qm(qm(g, qe(x*e[..., a, :])), cj(jnp.roll(g, -1, axis=a))) for a in range(4)], -2)
        def top(C): return jnp.sqrt((ql(self.cplaq(C))**2).sum(-1)).max()
        return mk(size/(top(mk(size))/size))
    def cplaq(self, C):
        return jnp.stack([qm(qm(C[..., a, :], jnp.roll(C[..., c, :], -1, axis=a)), cj(qm(C[..., c, :], jnp.roll(C[..., a, :], -1, axis=c)))) for a, c in PL], -2)
nrm = lambda v: jnp.sqrt((v*v).sum(-1))
