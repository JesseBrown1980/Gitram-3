"""JAX implementation of the constrained augmented Hessian quadratic form (review 15).

Same conventions as bgH/common/aug (review 09-14): right exponential coordinates U exp(x),
Wilson action sum_p (1 - Re U_p), VOL14-C factorised connector means from block centres 3X,
G-chart J = S - sum_e mu_e . Im(Cbar_e V_e), C = B(U), mu = lambda/|V|, lambda = R_U^T grad S,
T_U = P - R_U L_U P on the tree-gauge space Z (block-local basis Zb).

q_full(U, z) = d^2/dt^2 J(U exp(t T_U P z)) at t = 0, with C, mu, R_U all functions of U, so
jax derivatives with respect to the background are exact.  The lattice size follows YM_MC.
Floating point, not a certificate."""
import itertools
import numpy as np
import jax
import jax.numpy as jnp
jax.config.update("jax_enable_x64", True)
from common import b, Zb, amb, NZ

NB, NS, NLK, N = b.NB, b.NS, b.NLK, b.N
NE = NB * 4
ONE = jnp.array([1.0, 0.0, 0.0, 0.0])


# ---------------------------------------------------------------- quaternions
def qmul(p, q):
    aw, ax, ay, az = p[..., 0], p[..., 1], p[..., 2], p[..., 3]
    bw, bx, by, bz = q[..., 0], q[..., 1], q[..., 2], q[..., 3]
    return jnp.stack([aw * bw - ax * bx - ay * by - az * bz,
                      aw * bx + ax * bw + ay * bz - az * by,
                      aw * by - ax * bz + ay * bw + az * bx,
                      aw * bz + ax * by - ay * bx + az * bw], -1)


def qconj(p):
    return p * jnp.array([1.0, -1.0, -1.0, -1.0])


def qexp(v):
    t2 = jnp.sum(v * v, -1)
    small = t2 < 1e-10
    safe = jnp.where(small, 1.0, t2)
    r = jnp.sqrt(safe)
    c = jnp.where(small, 1 - t2 / 2 + t2 * t2 / 24, jnp.cos(r))
    s = jnp.where(small, 1 - t2 / 6 + t2 * t2 / 120, jnp.sin(r) / r)
    return jnp.concatenate([c[..., None], s[..., None] * v], -1)


# ---------------------------------------------------------------- static index data
_pl = []
for m in range(4):
    for n in range(m + 1, 4):
        x = np.arange(NS)
        xm, xn = b.sidx(b.SITES + b.unit(m)), b.sidx(b.SITES + b.unit(n))
        _pl.append(np.stack([x * 4 + m, xm * 4 + n, xn * 4 + m, x * 4 + n], 1))
PLK = jnp.array(np.concatenate(_pl))

Xs = 3 * b.COARSE                                   # block centres, in bidx order of COARSE
EORD = np.array([b.bidx(X) for X in b.COARSE])      # block index of each row of Xs


def _word(start_rel, steps, L=4):
    """link indices (NB, L) and signs (L,) of a word started at 3X + start_rel for all blocks."""
    idx = np.zeros((len(Xs), L), int); sg = np.zeros(L)
    r = np.array(start_rel)
    for k, (m, s) in enumerate(steps):
        if s > 0:
            idx[:, k] = b.sidx(Xs + r) * 4 + m; r = r + b.unit(m)
        else:
            r = r - b.unit(m); idx[:, k] = b.sidx(Xs + r) * 4 + m
        sg[k] = s
    return idx, sg


WORDS = []
for mu in range(4):
    pre_i, pre_s, rev_i, rev_s, zid, mid_i = [], [], [], [], [], []
    nperm = np.zeros(81)
    for zi, z in enumerate(b.LOC):
        conns = sorted(set(itertools.permutations(b.path(z))))
        nperm[zi] = len(conns)
        for c in conns:
            i, s = _word((0, 0, 0, 0), list(c)); pre_i.append(i); pre_s.append(s)
            rev = [(m, -s_) for m, s_ in reversed(c)]
            i, s = _word(tuple(b.unit(mu, 3) + np.array(z)), rev); rev_i.append(i); rev_s.append(s)
            zid.append(zi)
        i, _ = _word(z, [(mu, 1)] * 3, 3); mid_i.append(i)
    WORDS.append(dict(pre_i=jnp.array(np.stack(pre_i)), pre_s=jnp.array(np.stack(pre_s)),
                      rev_i=jnp.array(np.stack(rev_i)), rev_s=jnp.array(np.stack(rev_s)),
                      zid=jnp.array(zid), nperm=jnp.array(nperm), mid_i=jnp.array(np.stack(mid_i))))

KIND = jnp.array(b.KIND)
FACES = jnp.array(b.FACES)                          # (NE, 27), e = block*4 + mu
AMB = jnp.array(amb)
ZB = jnp.array(Zb)


def _wprod(Ul, idx, sg):
    """product along words: idx (nw, NB, L), sg (nw, L) -> (nw, NB, 4)."""
    f = Ul[idx]                                      # (nw, NB, L, 4)
    s = sg[:, None, :, None]
    f = jnp.where(s > 0, f, jnp.where(s < 0, qconj(f), ONE))
    p = f[:, :, 0]
    for k in range(1, idx.shape[-1]):
        p = qmul(p, f[:, :, k])
    return p


def vmap_V(Ul):
    """VOL14-C mean V_e for every coarse link, (NE, 4), e = bidx*4 + mu."""
    out = []
    for mu in range(4):
        w = WORDS[mu]
        A = jax.ops.segment_sum(_wprod(Ul, w["pre_i"], w["pre_s"]), w["zid"], 81) / w["nperm"][:, None, None]
        Cr = jax.ops.segment_sum(_wprod(Ul, w["rev_i"], w["rev_s"]), w["zid"], 81) / w["nperm"][:, None, None]
        M = _wprod(Ul, w["mid_i"], jnp.ones((81, 3)))
        out.append(jnp.sum(qmul(qmul(A, M), Cr), 0) / 81)   # (NB rows in COARSE order, 4)
    V = jnp.stack(out, 1)                                   # (NB, 4mu, 4)
    V = V[jnp.argsort(jnp.array(EORD))]                     # rows -> block index order
    return V.reshape(NE, 4)


def action(Ul):
    a = Ul[PLK]
    p = qmul(qmul(qmul(a[:, 0], a[:, 1]), qconj(a[:, 2])), qconj(a[:, 3]))
    return jnp.sum(1 - p[:, 0])


def shift(Ul, x):
    return qmul(Ul, qexp(x))


# ---------------------------------------------------------------- Z, P, lifts
def embed(z):
    vals = jnp.einsum("ti,bci->btc", ZB, z.reshape(NB, 3, 240))
    return jnp.zeros(N).at[AMB.ravel()].set(vals.ravel()).reshape(NLK, 3)


def restrict(x):
    return jnp.einsum("ti,btc->bci", ZB, x.reshape(-1)[AMB]).ravel()


def Pproj(x):
    x = jnp.where((KIND == 1)[:, None], 0.0, x)
    fm = jnp.mean(x[FACES], 1)                               # (NE, 3)
    return x.at[FACES].add(-fm[:, None, :])


def lift(s):
    """uniform face lift: s_e (NE,3) on all 27 crossing links of e."""
    return jnp.zeros((NLK, 3)).at[FACES].set(jnp.broadcast_to(s[:, None, :], (NE, 27, 3)))


def Bn(Ul):
    V = vmap_V(Ul)
    return V / jnp.linalg.norm(V, axis=-1, keepdims=True)


def Lu(Ul, C, a):
    """right-trivialised derivative of B at U in direction a: vec(Cbar dB)."""
    dB = jax.jvp(lambda t: Bn(shift(Ul, t * a)), (0.0,), (1.0,))[1]
    return qmul(qconj(C), dB)[:, 1:]


def background(Ul):
    V = vmap_V(Ul); r = jnp.linalg.norm(V, axis=-1); C = V / r[:, None]
    gS = jax.grad(lambda x: action(shift(Ul, x)))(jnp.zeros((NLK, 3)))
    face_onehot = (KIND == 2)[:, None] * 1.0
    LR = jnp.stack([Lu(Ul, C, face_onehot * jnp.eye(3)[c][None, :]) for c in range(3)], -1)  # (NE,3,3)
    lam = jnp.linalg.solve(jnp.swapaxes(LR, 1, 2), gS[FACES].sum(1)[..., None])[..., 0]
    return C, lam / r[:, None], LR


def TPz(Ul, C, LR, z):
    x = Pproj(embed(z))
    y = Lu(Ul, C, x)
    return x - lift(jnp.linalg.solve(LR, y[..., None])[..., 0])


def J(Ul, C, mu, x):
    W = shift(Ul, x)
    G = qmul(qconj(C), vmap_V(W))[:, 1:]
    return action(W) - jnp.sum(mu * G)


def q_fixed(Ul, C, mu, LR, z):
    a = TPz(Ul, C, LR, z)
    f = lambda t: J(Ul, C, mu, t * a)
    return jax.jvp(lambda t: jax.jvp(f, (t,), (1.0,))[1], (0.0,), (1.0,))[1]


def q_full(Ul, z):
    C, mu, LR = background(Ul)
    return q_fixed(Ul, C, mu, LR, z)


background_j = jax.jit(background)
_hz = jax.jit(lambda Ul, C, mu, LR, z: 0.5 * jax.grad(lambda zz: q_fixed(Ul, C, mu, LR, zz))(z))
q_fixed_j = jax.jit(q_fixed)


class AugJ:
    """matrix-free augmented constrained Hessian on Z at a fixed background."""
    def __init__(self, U):
        self.U = jnp.array(U.reshape(NLK, 4))
        self.C, self.mu, self.LR = background_j(self.U)

    def H(self, z):
        return np.asarray(_hz(self.U, self.C, self.mu, self.LR, jnp.array(z)))

    def q(self, z):
        return float(q_fixed_j(self.U, self.C, self.mu, self.LR, jnp.array(z)))


# ---------------------------------------------------------------- first-order model at U = 1
_ID = jnp.tile(ONE, (NLK, 1))


def c_first(A, z):
    """d/ds q_full(exp(sA), z) at s = 0 (linear in A, quadratic in z)."""
    return jax.jvp(lambda s: q_full(qexp(s * A), z), (0.0,), (1.0,))[1]


W1_j = jax.jit(lambda A, z: 0.5 * jax.grad(lambda zz: c_first(A, zz))(z))      # first-order operator
gfine_j = jax.jit(lambda z: jax.grad(lambda x: q_full(qexp(x), z))(jnp.zeros((NLK, 3))))
