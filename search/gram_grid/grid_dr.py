"""Review 63 budget lowering (search side, floating point; untrusted): plane Gram blocks with the exact imaginary fold,
and the budget C' H - sum_p Y_p required PSD only at the momenta of a full symmetric grid G^4.
Douglas-Rachford with Anderson acceleration between the affine set and the product of PSD cones.
Affine set: F(Im S_p) = -Om_p/2;  Q_k = C' H(k) - sum_p sum_d e^{i d.k} F_d(Re S_p) for every grid momentum k.
Exact projection: the off-span part of the residual goes to Q; per offset d the in-span part is split as
dA_slot = rho_d / (m_d + 1/K) and dQ coefficient rho_d / (K m_d + 1) (K grid points, m_d slots of offset d).
Q(-k) = conj Q(k) is kept, so every rho_d is real.  Files stay in diag coordinates.
Usage: grid_dr.py warm.npz C' G iters out.npz ; env EXTRA (one-extra-axis digits -> mode B), EPS, AAM."""
import sys, os, time, itertools, numpy as np, scipy.linalg as sla
WARM, CP, G, IT, OUT = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
EPS = float(os.environ.get('EPS', '2e-6')); AAM = int(os.environ.get('AAM', '5')); n = 240
HERE = os.path.dirname(os.path.abspath(__file__))
D = np.load(os.path.join(HERE, 'symbol_exact.npz')); offs = [tuple(int(t) for t in o) for o in D['offs']]; oidx = {o: i for i, o in enumerate(offs)}
H0X = D['H0X'] / 1e12; OMX = D['OMX'] / 1e12
dsc = 1 / np.sqrt(np.diag(H0X[oidx[(0, 0, 0, 0)]])); H0X = dsc[None, :, None] * H0X * dsc[None, None, :]; OMX = dsc[None, None, :, None] * OMX * dsc[None, None, None, :]
PLANES = [(m, q) for m in range(4) for q in range(m + 1, 4)]
def unit(m): e = np.zeros(4, int); e[m] = 1; return e
W = np.load(WARM)
if 'Su' in W.files:
    PMw = W['PM']; ns = PMw.shape[1] * n; WS = np.zeros((6, ns, ns), complex); iu = np.triu_indices(ns)
    for p in range(6): WS[p][iu] = W['Su'][p]; WS[p] = WS[p] + np.triu(WS[p], 1).conj().T
    nr = len(W['RM']) * n; WR = np.zeros((nr, nr)); WR[np.triu_indices(nr)] = W['Ru']; WR = WR + np.triu(WR, 1).T
else: WS, PMw, WR = W['S'], W['PM'], W['R']
if os.environ.get('EXTRA'):
    DIG = os.environ['EXTRA']; EXT = [[j for j in range(4) if j not in PLANES[p]][int(DIG[p])] for p in range(6)]
    PM = np.array([[sum((b * unit(a) for a, b in zip((m, q, EXT[p]), bits)), np.zeros(4, int)) for bits in itertools.product((0, 1), repeat=3)] for p, (m, q) in enumerate(PLANES)])
else: PM = PMw
NS = PM.shape[1] * n
S = np.zeros((6, NS, NS), complex)
for p in range(6):
    idx = [next(i for i, mu in enumerate(PM[p]) if np.array_equal(mu, m0)) for m0 in PMw[p]]
    for a, ia in enumerate(idx):
        for c, ic in enumerate(idx): S[p, ia*n:(ia+1)*n, ic*n:(ic+1)*n] = WS[p, a*n:(a+1)*n, c*n:(c+1)*n]
slots = [{} for _ in range(6)]
for p in range(6):
    for a, ma in enumerate(PM[p]):
        for c, mc in enumerate(PM[p]):
            slots[p].setdefault(tuple(int(t) for t in mc - ma), []).append((a, c))
DU = sorted({d for p in range(6) for d in slots[p]} | set(offs)); didx = {d: i for i, d in enumerate(DU)}
mult = {d: sum(len(slots[p].get(d, [])) for p in range(6)) for d in DU}
KG = np.array([2 * np.pi * np.array(t) / G for t in itertools.product(range(G), repeat=4)]); K = len(KG)
tl = list(itertools.product(range(G), repeat=4)); tix = {t: i for i, t in enumerate(tl)}
NEG = np.array([tix[tuple((-np.array(t)) % G)] for t in tl])
PH = np.exp(1j * KG @ np.array(DU).T)                                   # (K, #DU)
Hk = np.einsum('kd,dij->kij', PH[:, [didx[o] for o in offs]], H0X)
BT = [{d: (-OMX[p, oidx[d]] / 2 if d in oidx else np.zeros((n, n))) for d in slots[p]} for p in range(6)]
blk = lambda X, a, c: X[a*n:(a+1)*n, c*n:(c+1)*n]
def Ycoef(S):
    Fc = np.zeros((len(DU), n, n))
    for p in range(6):
        for d, sl in slots[p].items(): Fc[didx[d]] += sum(blk(S[p], a, c).real for a, c in sl)
    return Fc
def proj(S, Q):
    S = S.copy(); Q = Q.copy()
    for p in range(6):
        for d, sl in slots[p].items():
            dl = (BT[p][d] - sum(blk(S[p], a, c).imag for a, c in sl)) / len(sl)
            for a, c in sl: S[p, a*n:(a+1)*n, c*n:(c+1)*n] += 1j * dl
    r = CP * Hk - np.einsum('kd,dij->kij', PH, Ycoef(S)) - Q                # residual of the coupling
    rho = np.einsum('kd,kij->dij', PH.conj(), r).real / K                    # in-span coefficients (real by symmetry)
    r_perp = r - np.einsum('kd,dij->kij', PH, rho)
    dA = {d: rho[didx[d]] / (mult[d] + 1 / K) for d in DU if mult[d] > 0}
    qd = np.array([rho[didx[d]] / (K * mult[d] + 1) for d in DU])
    for p in range(6):
        for d, sl in slots[p].items():
            for a, c in sl: S[p, a*n:(a+1)*n, c*n:(c+1)*n] += dA[d]
    Q = Q + r_perp + np.einsum('kd,dij->kij', PH, qd)
    for p in range(6): S[p] = (S[p] + S[p].conj().T) / 2
    Q = (Q + Q.conj().transpose(0, 2, 1)) / 2; Q = (Q + Q[NEG].conj()) / 2
    return S, Q
def ppsd(X, eps):
    w, V = sla.eigh(X, driver='evr', check_finite=False); return (V * np.maximum(w, eps)) @ V.conj().T
def ppsd_batch(Q):
    w, V = np.linalg.eigh(Q); return (V * np.maximum(w, 0)[:, None, :]) @ V.conj().transpose(0, 2, 1)
pack = lambda S, Q: np.concatenate([S.view(float).ravel(), Q.view(float).ravel()])
def unpack(v):
    k = 6 * NS * NS * 2; return v[:k].view(complex).reshape(6, NS, NS).copy(), v[k:].view(complex).reshape(K, n, n).copy()
Q = CP * Hk - np.einsum('kd,dij->kij', PH, Ycoef(S)); S, Q = proj(S, Q)
Li = np.linalg.inv(np.linalg.cholesky(Hk))
def budget(S):
    Yk = np.einsum('kd,dij->kij', PH, Ycoef(S)); Yk = Li @ Yk @ Li.conj().transpose(0, 2, 1)
    return max(np.linalg.eigvalsh(Yk[i:i+64]).max() for i in range(0, K, 64))
print(f"grid {G}^4 = {K} momenta, plane dim {NS}, offsets {len(DU)}, C'={CP}; start budget max {budget(S):.4f}", flush=True)
def T(z):
    Sz, Qz = unpack(z); xS = np.array([ppsd(Sz[p], EPS) for p in range(6)]); xQ = ppsd_batch(Qz)
    aS, aQ = proj(2 * xS - Sz, 2 * xQ - Qz); return z + pack(aS, aQ) - pack(xS, xQ), (xS, xQ)
z = pack(S, Q); dF, dG = [], []; fprev = None; zplain = None; best = np.inf; t0 = time.time()
TLIM = float(os.environ.get('TLIM', '1e12'))
for it in range(1, IT + 1):
    if time.time() - t0 > TLIM: print('time limit', flush=True); break
    g, (xS, xQ) = T(z); f = g - z; fn = np.linalg.norm(f)
    if fprev is not None and fn > best * 1.02 and zplain is not None:
        z = zplain; dF, dG = [], []; fprev = None; zplain = None; continue
    best = min(best, fn)
    if fprev is not None:
        dF.append((f - fprev).astype(np.float32)); dG.append((g - gprev).astype(np.float32))
        if len(dF) > AAM: dF.pop(0); dG.pop(0)
    fprev, gprev, zplain = f, g, g
    if dF:
        Fm = np.array([[float(np.dot(a, b)) for b in dF] for a in dF]); rhs = np.array([float(np.dot(a, f)) for a in dF])
        gam = np.linalg.solve(Fm + 1e-10 * np.trace(Fm) * np.eye(len(dF)), rhs); z = g - sum(gm * dg for gm, dg in zip(gam, dG))
    else: z = g
    if it % 10 == 0 or it == IT:
        eS, eQ = proj(xS, xQ)
        ms = min(sla.eigh(eS[p], eigvals_only=True, subset_by_index=[0, 0])[0] for p in range(6)); mq = np.linalg.eigvalsh(eQ)[:, 0].min()
        print(f'it {it}: |f| {fn:.3e}  min plane eig {ms:.2e}  min grid residual eig {mq:.2e}  budget max {budget(eS):.4f} [{time.time()-t0:.0f}s]', flush=True)
        np.savez(OUT, S=eS, PM=PM, RM=W['RM'], R=WR)
        if ms >= EPS / 2 and mq >= 0: print('GRID-FEASIBLE (floating point)', flush=True); break
print('done', flush=True)
