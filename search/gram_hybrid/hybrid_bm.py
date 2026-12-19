"""Review 63 (search side, floating point; untrusted): lower the plane budget of the Gram format before the residual search.
Plane blocks S_p = U_p U_p^* + EPS0 I (Hermitian, PSD by construction) with the exact imaginary fold F(Im S_p) = -Om_p/2
enforced by an augmented Lagrangian.  Objective: soft-max over a momentum sample of the eigenvalues of
H(k)^-1/2 sum_p Y_p(k) H(k)^-1/2, where Y_p = F(Re S_p).  Every iterate keeps Y_p -+ M_p >= 0 at all momenta exactly
once the imaginary fold is exact; the residual C H - sum Y_p is then left to gram_aa.py.
Usage: hybrid_bm.py warm.npz out.npz [outer] [inner]; env MODE (A/B from the warm file), BETA0, BETA1, NK (extra random momenta)."""
import sys, os, time, itertools, numpy as np, scipy.optimize as so
WARM, OUT = sys.argv[1], sys.argv[2]; OUTER = int(sys.argv[3]) if len(sys.argv) > 3 else 8; INNER = int(sys.argv[4]) if len(sys.argv) > 4 else 60
EPS0 = 2e-6; n = 240
HERE = os.path.dirname(os.path.abspath(__file__))
D = np.load(os.path.join(HERE, 'symbol_exact.npz')); offs = [tuple(int(t) for t in o) for o in D['offs']]; oidx = {o: i for i, o in enumerate(offs)}
H0X = D['H0X'] / 1e12; OMX = D['OMX'] / 1e12
dsc = 1 / np.sqrt(np.diag(H0X[oidx[(0, 0, 0, 0)]])); H0X = dsc[None, :, None] * H0X * dsc[None, None, :]; OMX = dsc[None, None, :, None] * OMX * dsc[None, None, None, :]
W = np.load(WARM)
if 'Su' in W.files:   # compact warm file
    PMw = W['PM']; ns = PMw.shape[1] * n; Sw = np.zeros((6, ns, ns), complex); iu = np.triu_indices(ns)
    for p in range(6): Sw[p][iu] = W['Su'][p]; Sw[p] = Sw[p] + np.triu(Sw[p], 1).conj().T
    nr = len(W['RM']) * n; Rw = np.zeros((nr, nr)); Rw[np.triu_indices(nr)] = W['Ru']; Rw = Rw + np.triu(Rw, 1).T
    WS, WR, WPM, WRM = Sw, Rw, PMw, W['RM']
else: WS, WR, WPM, WRM = W['S'], W['R'], W['PM'], W['RM']
PLANES = [(m, q) for m in range(4) for q in range(m + 1, 4)]
def unit(m): e = np.zeros(4, int); e[m] = 1; return e
if os.environ.get('EXTRA'):   # one extra axis per plane (Review 61 digits): plane monomials {0,1}^3, warm blocks embedded
    DIG = os.environ['EXTRA']; EXT = [[j for j in range(4) if j not in PLANES[p]][int(DIG[p])] for p in range(6)]
    PM = np.array([[sum((b * unit(a) for a, b in zip((m, q, EXT[p]), bits)), np.zeros(4, int)) for bits in itertools.product((0, 1), repeat=3)] for p, (m, q) in enumerate(PLANES)])
    RMn = np.array([b for b in itertools.product((0, 1), repeat=4) if sum(b) < 4])
else: PM, RMn = WPM, WRM
NS = PM.shape[1] * n
S0 = np.zeros((6, NS, NS), complex)
for p in range(6):
    idx = [next(i for i, mu in enumerate(PM[p]) if np.array_equal(mu, m0)) for m0 in WPM[p]]
    for a, ia in enumerate(idx):
        for c, ic in enumerate(idx): S0[p, ia*n:(ia+1)*n, ic*n:(ic+1)*n] = WS[p, a*n:(a+1)*n, c*n:(c+1)*n]
R0 = np.zeros((len(RMn) * n,) * 2); idx = [next(i for i, mu in enumerate(RMn) if np.array_equal(mu, m0)) for m0 in WRM]
for a, ia in enumerate(idx):
    for c, ic in enumerate(idx): R0[ia*n:(ia+1)*n, ic*n:(ic+1)*n] = WR[a*n:(a+1)*n, c*n:(c+1)*n]
# momentum sample: shifted 4^4 grid, the all-pi corner and NK random momenta
rng = np.random.default_rng(int(os.environ.get('SEED', '3')))
K = [2 * np.pi * (np.array(t) + 0.37) / 4 for t in itertools.product(range(4), repeat=4)] + [np.full(4, np.pi)]
K += [rng.uniform(0, 2 * np.pi, 4) for _ in range(int(os.environ.get('NK', '64')))]
K = np.array(K); NKt = len(K)
Hk = np.einsum('kd,dij->kij', np.exp(1j * K @ np.array(offs).T), H0X)
Li = np.linalg.inv(np.linalg.cholesky(Hk))                       # H = L L^*, whitening Li Y Li^*
slots, islots = [], []
for p in range(6):
    sr, si = {}, {}
    for a, ma in enumerate(PM[p]):
        for c, mc in enumerate(PM[p]):
            d = tuple(int(t) for t in mc - ma); sr.setdefault(d, []).append((a, c))
    slots.append(sr)
DEL = [sorted(slots[p]) for p in range(6)]                       # plane offsets (real and imaginary folds share them)
PH = [np.exp(1j * K @ np.array(DEL[p]).T) for p in range(6)]     # (NK, #offsets)
BT = [np.array([-OMX[p, oidx[d]] / 2 if d in oidx else np.zeros((n, n)) for d in DEL[p]]) for p in range(6)]
def fold(X, p):   # real matrix X (NS x NS) -> (#offsets, n, n)
    return np.array([sum(X[a*n:(a+1)*n, c*n:(c+1)*n] for a, c in slots[p][d]) for d in DEL[p]])
def unfold(G, p):  # adjoint: (#offsets, n, n) -> NS x NS
    X = np.zeros((NS, NS))
    for i, d in enumerate(DEL[p]):
        for a, c in slots[p][d]: X[a*n:(a+1)*n, c*n:(c+1)*n] = G[i]
    return X
U = []
for p in range(6):
    w, V = np.linalg.eigh(S0[p]); U.append(V * np.sqrt(np.maximum(w - EPS0, 0)))
shapes = [u.shape for u in U]
def pack(U): return np.concatenate([np.concatenate([u.real.ravel(), u.imag.ravel()]) for u in U])
def unpack(x):
    out, i = [], 0
    for s in shapes:
        m = s[0] * s[1]; out.append(x[i:i+m].reshape(s) + 1j * x[i+m:i+2*m].reshape(s)); i += 2 * m
    return out
lam = [np.zeros_like(b) for b in BT]; rho = float(os.environ.get('RHO', '1e3')); beta = float(os.environ.get('BETA0', '30'))
stats = {}
def objective(x):
    U = unpack(x); Yk = np.zeros((NKt, n, n), complex); GA, GB, cn, penal = [], [], 0.0, 0.0
    folds = []
    for p in range(6):
        S = U[p] @ U[p].conj().T; A = S.real + EPS0 * np.eye(NS); B = S.imag
        FA = fold(A, p); FB = fold(B, p); folds.append(FA)
        Yk += np.einsum('kd,dij->kij', PH[p], FA)
        c = FB - BT[p]; cn += (c ** 2).sum(); penal += (lam[p] * c).sum() + rho / 2 * (c ** 2).sum()
        GB.append(unfold(lam[p] + rho * c, p))
    Wk = Li @ Yk @ Li.conj().transpose(0, 2, 1); Wk = (Wk + Wk.conj().transpose(0, 2, 1)) / 2
    ev, V = np.linalg.eigh(Wk); top = ev.max(); e = np.exp(beta * (ev - top)); Z = e.sum()
    f = top + np.log(Z) / beta
    Gk = Li.conj().transpose(0, 2, 1) @ ((V * (e / Z)[:, None, :]) @ V.conj().transpose(0, 2, 1)) @ Li   # d f / d Y(k)
    stats.update(top=top, cn=np.sqrt(cn), f=f)
    g = []
    for p in range(6):
        GF = np.einsum('kd,kji->dij', PH[p], Gk).real          # d f / d F_d (real coefficient matrices)
        Gam = unfold(GF, p) + 1j * GB[p]
        Gam = (Gam + Gam.conj().T) / 2
        g.append(2 * Gam @ U[p])
    return f + penal, np.concatenate([np.concatenate([gg.real.ravel(), gg.imag.ravel()]) for gg in g])
x = pack(U); t0 = time.time()
f0, _ = objective(x); print(f'start: max sampled lambda {stats["top"]:.4f} (soft {stats["f"]:.4f}), imag-fold violation {stats["cn"]:.2e}, momenta {NKt}', flush=True)
TLIM = float(os.environ.get('TLIM', '1e12'))
for outer in range(OUTER):
    if time.time() - t0 > TLIM: print('time limit', flush=True); break
    r = so.minimize(objective, x, jac=True, method='L-BFGS-B', options={'maxiter': INNER, 'maxcor': int(os.environ.get('MAXCOR', '6'))})
    x = r.x; objective(x)
    U = unpack(x)
    for p in range(6):
        S = U[p] @ U[p].conj().T; lam[p] = lam[p] + rho * (fold(S.imag, p) - BT[p])
    print(f'outer {outer}: max sampled lambda {stats["top"]:.4f}, imag-fold violation {stats["cn"]:.2e}, beta {beta:.0f}, rho {rho:.0e} [{time.time()-t0:.0f}s]', flush=True)
    beta = min(beta * 1.6, float(os.environ.get('BETA1', '300'))); rho *= 2
U = unpack(x); S = np.array([U[p] @ U[p].conj().T + EPS0 * np.eye(NS) for p in range(6)])
np.savez(OUT, S=S, PM=PM, RM=RMn, R=R0, top=stats['top'])
print('saved', OUT, flush=True)
