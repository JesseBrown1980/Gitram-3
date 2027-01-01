# Section 2: start from fields W that are NOT built from the coordinates; bad blocks wild; random gauge; find (h,b,x,v) by own iteration.
import numpy as np, jax, jax.numpy as jnp
from su2 import *
L = Lat(3); n = L.n; eta = 1e-11; d1 = 1/2800; key = jax.random.PRNGKey(5)
jV = jax.jit(L.V); jp = jax.jit(L.plaq); jg = jax.jit(L.gaugefix)
# wild links allowed: links that lie only in squares owned by bad blocks
def only_bad(bad):
    own = np.zeros((n,)*4+(4,), bool)
    good_owner = ~bad[tuple(L.B)]
    for a, c in PL:
        for (dx, e) in (((0, 0), a), ((1, 0), c), ((0, 1), a), ((0, 0), c)):
            m = np.roll(np.roll(good_owner, dx[0], axis=a), dx[1], axis=c); own[..., e] |= m
    return ~own
xs = np.indices((n,)*4)
for trial in range(8):
    key, k1, k2, k3, k4, k5 = jax.random.split(key, 6)
    Y = [(0, 0, 0, 0)] if trial % 2 == 0 else [(0, 0, 0, 0), (1, 0, 0, 0), (1, 2, 1, 0)]
    bad = np.zeros((3,)*4, bool)
    for y in Y: bad[y] = True
    C = L.coarse(k1, 3e-9)
    A = np.array(jax.random.normal(k2, (n,)*4+(4, 3)))
    if trial % 4 >= 2:   # smooth, three colours, commutators of one sign
        for a in range(4):
            for col in range(3): A[..., a, col] = np.cos(2*np.pi*xs[(a+1+col) % 4]/n+a+col)
    A = jnp.asarray(A)
    wild = only_bad(bad); R = unit(jax.random.normal(k3, (n,)*4+(4, 4)))
    dd = jnp.asarray(bad.reshape(-1)[L.T[..., 0]*0+L.owner[..., None, None]][..., 0]) if False else None
    ownerbad = np.broadcast_to(bad[tuple(L.B)][..., None], (n,)*4+(6,))
    @jax.jit
    def build(lam):
        s = jnp.zeros((3,)*4+(4, 3))
        v = jax.random.normal(k5, s.shape); v = v/nrm(v)[..., None]*eta
        for _ in range(8): s = s-L.resid(lam*A, s, v, C)
        return L.links(lam*A, s, C)[0], v
    def top(W): return float(jnp.where(ownerbad, 0, nrm(ql(L.plaq(W)))).max())
    lam = 1e-4
    for _ in range(6): lam *= d1/top(build(lam)[0])
    lam *= .9999999
    W, v = build(lam); W = jnp.where(jnp.asarray(wild)[..., None], R, W)
    gs = unit(jax.random.normal(k4, (n,)*4+(4,))); gs = jnp.where((L.level == 0)[..., None], jnp.array([1., 0, 0, 0]), gs)
    W = jnp.stack([qm(qm(gs, W[..., a, :]), cj(L.sh(gs, a))) for a in range(4)], -2)
    P = nrm(ql(jp(W))); tg = float(jnp.where(ownerbad, 0, P).max()); tb = [float(P[tuple(np.array(L.B) == np.array(y).reshape(4, 1, 1, 1, 1))[0] & True].max()) if False else None for y in Y]
    badtop = [float(jnp.where((L.owner == np.ravel_multi_index(y, (3,)*4))[..., None], P, 0).max()) for y in Y]
    h, Wh = jg(W)
    full = ql(jnp.where(L.cross[..., None], qm(Wh, cj(L.blockval(C))), Wh))
    db = L.dist(Y) > 0; goodface = np.stack([db & np.roll(db, -1, axis=a) for a in range(4)], -1)
    gi = (~L.cross) & db[tuple(L.B)][..., None]; gc = L.cross & goodface[tuple(L.B)]
    f = np.asarray(full); div = np.einsum('ij,bic->bjc', L.Dg, f.reshape(-1, 3)[L.gidx])[db.reshape(-1)]
    vv = ql(qm(unit(jV(W)), cj(C))); mv = float(jnp.where(goodface, nrm(vv), 0).max())
    s = L.facemean(jnp.where(gi[..., None] | gc[..., None], full, 0)); sm = float(jnp.where(goodface, nrm(s), 0).max())
    print('trial', trial, '|Y|', len(Y), 'good squares*2800: %.7f' % (tg*2800), 'bad squares', ['%.2f' % t for t in badtop],
          '| max b inside %.6f (.00054) between %.6f (.00225) | div %.1e | |v|/eta %.4f | shift %.2e (<3.4e-5)' % (nrm(full)[gi].max(), nrm(full)[gc].max(), np.abs(div).max(), mv/eta, sm))
