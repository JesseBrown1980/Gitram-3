"""Review 65d (floating point, untrusted): NONLINEAR covariant floors at constrained-stationary backgrounds (Mc = 2),
tree slice (review 16's H_ref) against the background-covariant block Coulomb slice.
By the Ward identity H_aug is the same quadratic form in both slices; only H_ref changes:
  H_ref^C(z) = |d_U^curl a_C|^2,  a_C = a + d_U omega,  omega_X = -(D_X^T D_X)^{-1} D_X^T a|inner(X)  (Dirichlet at centre).
usage: YM_MC=2 python3 nlcoul65.py <start: three|two|rand<seed>> [delta: den or num/den, default 30 (delta = 1/30)]"""
import os, sys, json, time
os.environ['YM_MC'] = '2'
import numpy as np, scipy.sparse.linalg as spla
from common import b, restrict, embed, h0inv, NZ, grad_S, shift
import jax, jax.numpy as jnp, jaug
t0 = time.time(); log = lambda *a: print(*a, f'[{time.time()-t0:.0f}s]', flush=True)
start = sys.argv[1]; dspec = sys.argv[2] if len(sys.argv) > 2 else '30'
dnum, dden = (int(t) for t in dspec.split('/')) if '/' in dspec else (1, int(dspec))
target = dnum / dden; tag = start + ('' if dspec == '30' else '_d%d_%d' % (dnum, dden))
NS, NLK, NB = b.NS, b.NLK, b.NB
# ---------------- validation at the flat field
U1 = b.identity_bg(); A1 = jaug.AugJ(U1)
z = np.random.default_rng(0).normal(size=NZ); y = A1.H(z)
log('flat check: |h0inv(H_aug(1) z) - c z| / |z| with c =', float(z @ h0inv(y) / (z @ z)), ' residual', float(np.linalg.norm(h0inv(y) - (z @ h0inv(y) / (z @ z)) * z) / np.linalg.norm(z)))
# ---------------- background (review 15 nl_eval construction)
H1 = b.Hessian(U1)
def Amap(v):
    x0 = H1.RU @ v
    return x0 - H1.TP(embed(h0inv(restrict(H1.TPt(H1.W(x0))))))
PLK = np.asarray(jaug.PLK)
NV = NB * 12
def curv(A):
    A3 = A.reshape(NLK, 3); return A3[PLK[:, 0]] + A3[PLK[:, 1]] - A3[PLK[:, 2]] - A3[PLK[:, 3]]
SPECS = {'abelian': [(0, 0, 1)], 'two': [(0, 0, 1), (2, 1, 1)], 'three': [(0, 0, 1), (2, 1, 1), (3, 2, 0)]}
if start in SPECS:
    v = np.zeros((NB, 4, 3))
    for bb in range(NB):
        X = b.COARSE[bb]
        for mu, col, ax in SPECS[start]: v[bb, mu, col] = (-1) ** X[ax]
    v = v.ravel()
else:
    v = np.random.default_rng(int(start.replace('rand', '') or 1)).normal(size=NV)
A0 = Amap(v).reshape(NS, 4, 3); s0 = target / np.linalg.norm(curv(A0), axis=1).max()
S = b.action
def minimise(U0, iters=60):
    V = b.vol14c_map(U0); Fc = lambda U: b.qlog(b.qmul(b.qconj(V), b.vol14c_map(U)))
    U = U0.copy(); hist = []
    for it in range(iters):
        H = b.Hessian(U); g = grad_S(U); lam = H.RU.T @ g
        res = np.linalg.norm(g - H.L.T @ lam) / np.linalg.norm(g); hist.append(res)
        if res < 1e-9 or (it >= 8 and res < 1e-7 and res > 0.5 * hist[-5]): break
        d = -H.TP(embed(h0inv(restrict(H.TPt(g)))))
        alpha, Sv = 1.0, S(U)
        while True:
            Ut = shift(U, alpha * d)
            for r in range(4): Ut = shift(Ut, -(H.RU @ Fc(Ut).ravel()))
            if S(Ut) < Sv or alpha < 1e-3: break
            alpha /= 2
        U = Ut
    return U, float(res), it
scale = s0 * 0.995
for rnd in range(4):
    U, res, nit = minimise(b.qexp(scale * A0)); th = float(b.plaquette_angles(U).max())
    log(f'round {rnd}: theta_max={th:.7f} resid={res:.2e} iters={nit}')
    if th <= target and (target - th) / target < 0.002: break
    scale *= (target / th) * (0.9995 if th > target else 1.0)
np.save(f'nlc_{tag}_U.npy', U)
# ---------------- operators at U
AJ = jaug.AugJ(U); Ul = AJ.U; C, mu, LR = AJ.C, AJ.mu, AJ.LR
tails = np.arange(NLK) // 4; heads = np.array([int(b.sidx(b.SITES[l // 4] + b.unit(l % 4))) for l in range(NLK)])
TL, HD = jnp.array(tails), jnp.array(heads)
def dUw(w):   # right-trivialised gauge direction: x_l = Ad(U_l^{-1}) w_tail - w_head
    q = jnp.concatenate([jnp.zeros((NLK, 1)), w[TL]], 1)
    return jaug.qmul(jaug.qmul(jaug.qconj(Ul), q), Ul)[:, 1:] - w[HD]
Un = np.asarray(Ul)
def Ad_inv(qq):   # 3x3 matrix of v -> vec(conj(q) (0,v) q)
    return np.stack([np.asarray(jaug.qmul(jaug.qmul(jaug.qconj(jnp.array(qq)), jnp.array([0.] + list(e))), jnp.array(qq)))[1:] for e in np.eye(3)], 1)
Mblk, INN, SIT = [], [], []
for X in range(NB):
    sites = [s for s in range(NS) if b.BLOCK_OF_SITE[s] == X and b.LOC_OF_SITE[s].any()]
    sid = {s: i for i, s in enumerate(sites)}
    inn = [l for l in range(NLK) if b.LINK_BLOCK[l] == X and b.KIND[l] != 2]
    D = np.zeros((3 * len(inn), 3 * len(sites)))
    for i, l in enumerate(inn):
        if tails[l] in sid: D[3*i:3*i+3, 3*sid[tails[l]]:3*sid[tails[l]]+3] += Ad_inv(Un[l])
        if heads[l] in sid: D[3*i:3*i+3, 3*sid[heads[l]]:3*sid[heads[l]]+3] -= np.eye(3)
    FP = D.T @ D
    Mblk.append(np.linalg.solve(FP, D.T)); INN.append(inn); SIT.append(sites)
    if X == 0: log('block FP lambda_min at this background:', float(np.linalg.eigvalsh(FP)[0]), '(flat 0.085218)')
MB = jnp.array(np.stack(Mblk)); IN = jnp.array(np.stack(INN)); ST = jnp.array(np.stack(SIT))
def coul(a):
    ain = a[IN].reshape(NB, -1)                                # (NB, 3*216)
    om = -jnp.einsum('bij,bj->bi', MB, ain).reshape(NB, -1, 3)  # (NB, 80, 3)
    w = jnp.zeros((NS, 3)).at[ST.reshape(-1)].set(om.reshape(-1, 3))
    return a + dUw(w)
def plaq_hol(U_):
    a = U_[jaug.PLK]; return jaug.qmul(jaug.qmul(jaug.qmul(a[:, 0], a[:, 1]), jaug.qconj(a[:, 2])), jaug.qconj(a[:, 3]))
def dcov(a):
    P, dP = jax.jvp(lambda t: plaq_hol(jaug.shift(Ul, t * a)), (0.0,), (1.0,)); return jaug.qmul(dP, jaug.qconj(P))[:, 1:]
def a_of(zz): return jaug.TPz(Ul, C, LR, zz)
qref_t = lambda zz: jnp.sum(dcov(a_of(zz)) ** 2)
qref_c = lambda zz: jnp.sum(dcov(coul(a_of(zz))) ** 2)
Hrt = jax.jit(lambda zz: 0.5 * jax.grad(qref_t)(zz)); Hrc = jax.jit(lambda zz: 0.5 * jax.grad(qref_c)(zz))
def qdir(a): f = lambda t: jaug.J(Ul, C, mu, t * a); return jax.jvp(lambda t: jax.jvp(f, (t,), (1.0,))[1], (0.0,), (1.0,))[1]
qdir_j = jax.jit(qdir)
# ---------------- checks: Coulomb condition, Ward identity
zr = jnp.array(np.random.default_rng(1).normal(size=NZ)); a = a_of(zr); ac = coul(a)
ain_c = ac[IN].reshape(NB, -1)
Dcheck = max(float(np.abs(np.linalg.solve(np.asarray(MB[0] @ MB[0].T) + 0 * np.eye(240), np.asarray(MB[0] @ ain_c[0]))).max()), 0.0)
log('Coulomb condition |M_X a_C| (must be ~0):', float(jnp.abs(jnp.einsum('bij,bj->bi', MB, ain_c)).max()))
qa, qc = float(qdir_j(a)), float(qdir_j(ac))
log(f'Ward identity: q_aug(a) = {qa:.10e}, q_aug(a_C) = {qc:.10e}, relative difference {abs(qa-qc)/abs(qa):.2e}')
log(f'H_ref: tree {float(qref_t(zr)):.6e}, Coulomb {float(qref_c(zr)):.6e}')
# ---------------- floors
def floor(Bmv, k=3, tol=1e-7, maxiter=400):
    A = spla.LinearOperator((NZ, NZ), matvec=AJ.H, matmat=lambda X: np.stack([AJ.H(x) for x in X.T], 1), dtype=float)
    B = spla.LinearOperator((NZ, NZ), matvec=lambda x: np.asarray(Bmv(jnp.array(x))), matmat=lambda X: np.stack([np.asarray(Bmv(jnp.array(x))) for x in X.T], 1), dtype=float)
    M = spla.LinearOperator((NZ, NZ), matvec=h0inv, matmat=lambda X: np.stack([h0inv(x) for x in X.T], 1), dtype=float)
    X0 = np.random.default_rng(3).normal(size=(NZ, k + 2))
    w, Y = spla.lobpcg(A, X0, B=B, M=M, largest=False, tol=tol, maxiter=maxiter)
    o = np.argsort(w); w = w[o]; r = Y[:, o[0]]
    res = float(np.linalg.norm(AJ.H(r) - w[0] * np.asarray(Bmv(jnp.array(r)))) / np.sqrt(abs(r @ np.asarray(Bmv(jnp.array(r))))))
    return [float(x) for x in w[:k]], res
ft = floor(Hrt); log('tree-slice covariant floor (review 16 quantity):', ft)
fc = floor(Hrc); log('Coulomb-slice covariant floor:', fc)
f0 = floor(lambda zz: A1.H(np.asarray(zz))); log('floor against the flat H0:', f0)
out = dict(start=start, delta=dspec, theta_max=th, resid=res, tree_floor=ft, coulomb_floor=fc, flat_floor=f0, ward_rel=abs(qa - qc) / abs(qa), seconds=round(time.time() - t0))
print(json.dumps(out)); json.dump(out, open(f'nlc_{tag}.json', 'w'))
