"""Review 63: joint Gram certificate search (search side, floating point; nothing here is trusted).
Variables: six plane Hermitian Gram blocks S_p on plane monomial sets PM[p] and one real residual R on RM.
Affine constraints (exact orthogonal projection, equal split per offset):
    sum_p F(Re S_p) + F(R) = C H0  (every offset; zero off H0's support),   F(Im S_p) = -Om_p/2  (each plane).
If every block is PSD: Y_p := F(Re S_p) satisfies Y_p -+ M_p = F(S_p), F(conj S_p) >= 0 and C H0 - sum Y_p = F(R) >= 0
at every momentum, so C_h <= C by review 53's per-plane colour lemma.
Algorithm: Douglas-Rachford between the affine set and the cone {X >= EPS I}, with type-II Anderson acceleration
and a monotone safeguard.  MODE A: plane monomials {0,1}^2 (960), residual 11 monomials (2640).
MODE B: one extra axis per plane (EXTRA digits as in Review 61), plane monomials {0,1}^3 (1920), residual 15 (3600).
Usage: gram_aa.py MODE C iters [warm.npz] ; env EPS (2e-6), LAM (1.0), AAM (5), EXTRA (111011), OUT, CHECK (10)."""
import sys, os, time, itertools, numpy as np, scipy.linalg as sla
MODE, C, IT = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]); WARM = sys.argv[4] if len(sys.argv) > 4 else None
EPS = float(os.environ.get('EPS', '2e-6')); LAM = float(os.environ.get('LAM', '1.0')); AAM = int(os.environ.get('AAM', '5'))
DIG = os.environ.get('EXTRA', '111011'); OUT = os.environ.get('OUT', f'run_{MODE}_{C}'); CHECK = int(os.environ.get('CHECK', '10'))
HERE = os.path.dirname(os.path.abspath(__file__))
D53 = np.load(os.path.join(HERE, 'symbol_exact.npz'))
NL = np.load(os.path.join(HERE, 'natlift.npz')) if os.path.exists(os.path.join(HERE, 'natlift.npz')) else None
SCALE = float(os.environ.get('SCALE', '1e12'))
offs = [tuple(int(t) for t in o) for o in D53['offs']]; oidx = {o: i for i, o in enumerate(offs)}
H0X = D53['H0X'].astype(float) / SCALE; OMX = D53['OMX'].astype(float) / SCALE
n = 240; PLANES = [(m, q) for m in range(4) for q in range(m + 1, 4)]
dsc = 1 / np.sqrt(np.diag(H0X[oidx[(0, 0, 0, 0)]]))
PREC = os.environ.get('PREC', 'diag')
if PREC == 'full':
    w0, V0 = np.linalg.eigh(H0X[oidx[(0, 0, 0, 0)]]); Tm = (V0 / np.sqrt(w0)) @ V0.T
else: Tm = np.diag(dsc)
sc = lambda M: Tm @ M @ Tm.T
Mto = Tm @ np.diag(1 / dsc); Mback = np.linalg.inv(Mto)          # diag coordinates -> working coordinates and back
def blockmap(X, Mm):
    k = X.shape[0] // n; B = np.kron(np.eye(k), Mm); return B @ X @ B.T
H0X = np.array([sc(M) for M in H0X]); OMX = np.array([[sc(M) for M in P] for P in OMX])
def unit(m): e = np.zeros(4, int); e[m] = 1; return e
def mono(axes, bits): return sum((b * unit(a) for a, b in zip(axes, bits)), np.zeros(4, int))
if MODE == 'A':
    PM = [[mono((m, q), b) for b in itertools.product((0, 1), repeat=2)] for (m, q) in PLANES]
    RM = [np.zeros(4, int)] + [unit(a) for a in range(4)] + [unit(a) + unit(b) for (a, b) in PLANES]
elif MODE == 'B':
    EXTRA = [[j for j in range(4) if j not in PLANES[p]][int(DIG[p])] for p in range(6)]
    PM = [[mono((m, q, EXTRA[p]), b) for b in itertools.product((0, 1), repeat=3)] for p, (m, q) in enumerate(PLANES)]
    RM = [np.array(b) for b in itertools.product((0, 1), repeat=4) if sum(b) < 4]
else: raise SystemExit('MODE must be A or B')
NP_, NR = len(PM[0]), len(RM); NS, NRR = NP_ * n, NR * n
real_slots, imag_slots = {}, [{} for _ in range(6)]
for p in range(6):
    for a, ma in enumerate(PM[p]):
        for c, mc in enumerate(PM[p]):
            d = tuple(int(t) for t in mc - ma)
            real_slots.setdefault(d, []).append(('P', p, a, c)); imag_slots[p].setdefault(d, []).append((a, c))
for a, ma in enumerate(RM):
    for c, mc in enumerate(RM):
        real_slots.setdefault(tuple(int(t) for t in mc - ma), []).append(('R', None, a, c))
for o in offs: assert o in real_slots
for p in range(6):
    for i, o in enumerate(offs):
        if np.abs(OMX[p, i]).max() > 0: assert o in imag_slots[p], (p, o)
TR = {d: (C * H0X[oidx[d]] if d in oidx else None) for d in real_slots}
TI = [{d: (-OMX[p, oidx[d]] / 2 if d in oidx else None) for d in imag_slots[p]} for p in range(6)]
def proj_affine(S, R):
    S = S.copy(); R = R.copy()
    for d, sl in real_slots.items():
        cur = np.zeros((n, n))
        for k, p, a, c in sl: cur += (S[p, a*n:(a+1)*n, c*n:(c+1)*n].real if k == 'P' else R[a*n:(a+1)*n, c*n:(c+1)*n])
        dl = ((TR[d] if TR[d] is not None else 0) - cur) / len(sl)
        for k, p, a, c in sl:
            if k == 'P': S[p, a*n:(a+1)*n, c*n:(c+1)*n] += dl
            else: R[a*n:(a+1)*n, c*n:(c+1)*n] += dl
    for p in range(6):
        for d, sl in imag_slots[p].items():
            cur = sum(S[p, a*n:(a+1)*n, c*n:(c+1)*n].imag for a, c in sl)
            dl = ((TI[p][d] if TI[p][d] is not None else 0) - cur) / len(sl)
            for a, c in sl: S[p, a*n:(a+1)*n, c*n:(c+1)*n] += 1j * dl
    for p in range(6): S[p] = (S[p] + S[p].conj().T) / 2
    return S, (R + R.T) / 2
def ppsd(X):
    w, V = sla.eigh(X, driver='evr' if np.iscomplexobj(X) else 'evd', overwrite_a=False, check_finite=False)
    return (V * np.maximum(w, EPS)) @ V.conj().T, w[0]
def mineig(X): return sla.eigh(X, eigvals_only=True, subset_by_index=[0, 0], check_finite=False)[0]
pack = lambda S, R: np.concatenate([S.view(float).ravel(), R.ravel()])
def unpack(v):
    k = 6 * NS * NS * 2
    return v[:k].view(complex).reshape(6, NS, NS).copy(), v[k:].reshape(NRR, NRR).copy()
def embed(Sw, Rw, PMw, RMw):
    S = np.zeros((6, NS, NS), complex); R = np.zeros((NRR, NRR))
    for p in range(6):
        idx = [next(i for i, mu in enumerate(PM[p]) if np.array_equal(mu, m0)) for m0 in PMw[p]]
        for a, ia in enumerate(idx):
            for c, ic in enumerate(idx): S[p, ia*n:(ia+1)*n, ic*n:(ic+1)*n] = Sw[p, a*n:(a+1)*n, c*n:(c+1)*n]
    idx = [next(i for i, mu in enumerate(RM) if np.array_equal(mu, m0)) for m0 in RMw]
    for a, ia in enumerate(idx):
        for c, ic in enumerate(idx): R[ia*n:(ia+1)*n, ic*n:(ic+1)*n] = Rw[a*n:(a+1)*n, c*n:(c+1)*n]
    return S, R
if WARM:
    W = np.load(WARM)
    if 'Su' in W.files:   # compact format: rebuild Hermitian / symmetric blocks from upper triangles
        PMw, RMw = list(W['PM']), list(W['RM']); ns, nr = len(PMw[0]) * n, len(RMw) * n
        Sw = np.zeros((6, ns, ns), complex); iu = np.triu_indices(ns)
        for p in range(6):
            Sw[p][iu] = W['Su'][p]; Sw[p] = Sw[p] + np.triu(Sw[p], 1).conj().T
        Rw = np.zeros((nr, nr)); Rw[np.triu_indices(nr)] = W['Ru']; Rw = Rw + np.triu(Rw, 1).T
        S, R = embed(Sw, Rw, PMw, RMw)
    else: S, R = embed(W['S'], W['R'], list(W['PM']), list(W['RM']))
    S = np.array([blockmap(S[p], Mto) for p in range(6)]); R = blockmap(R, Mto)
    print(f'warm start {WARM} (mapped to {PREC} coordinates)', flush=True)
else:   # natural lift on the four basic plane monomials, R = 0
    basic = [[mono((m, q), b) for b in itertools.product((0, 1), repeat=2)] for (m, q) in PLANES]
    Sw = np.array([C * np.kron(np.ones((1, 1)), 1) * 0 + np.zeros((960, 960)) for _ in range(6)], complex)
    for p in range(6):
        if NL is None:   # cold start (no natural lift for this symbol): scaled identity, folds fixed by the affine projection
            Sw[p] = (C / 6.0) * np.eye(960); continue
        B4 = np.kron(np.eye(4), Tm); Hn = NL['Hn'][p] / 1e12; On = NL['On'][p] / 1e12
        Sw[p] = C * (B4 @ Hn @ B4.T) - 0.5j * (B4 @ On @ B4.T)
    S, R = embed(Sw, np.zeros((2640, 2640)), basic, [np.zeros(4, int)] + [unit(a) for a in range(4)] + [unit(a) + unit(b) for (a, b) in PLANES])
S, R = proj_affine(S, R)
print(f'MODE {MODE} [{PREC}] (extra {DIG if MODE == "B" else "-"}) C={C}: plane dim {NS}, residual dim {NRR}, real offsets {len(real_slots)}, EPS={EPS}, LAM={LAM}, AA m={AAM}', flush=True)
def T(z):
    Sz, Rz = unpack(z)
    xs, ws = zip(*[ppsd(Sz[p]) for p in range(6)]); xR, wR = ppsd(Rz); xS = np.array(xs)
    aS, aR = proj_affine(2 * xS - Sz, 2 * xR - Rz)
    return z + LAM * (pack(aS, aR) - pack(xS, xR)), (xS, xR)
z = pack(S, R); dF, dG = [], []; fprev = gprev = None; t0 = time.time(); best = np.inf; nrej = 0
TLIM = float(os.environ.get('TLIM', '1e12'))
for it in range(1, IT + 1):
    if time.time() - t0 > TLIM: print(f'time limit at it {it}', flush=True); break
    g, (xS, xR) = T(z); f = g - z; fn = np.linalg.norm(f)
    if fprev is not None and fn > best * 1.02 and zplain is not None:   # safeguard: reject the accelerated point
        nrej += 1; z = zplain; dF, dG = [], []; fprev = None; zplain = None; continue
    best = min(best, fn)
    if fprev is not None:
        dF.append((f - fprev).astype(np.float32)); dG.append((g - gprev).astype(np.float32))
        if len(dF) > AAM: dF.pop(0); dG.pop(0)
    fprev, gprev = f, g; zplain = g
    if dF:
        Fm = np.array([[float(np.dot(a, b)) for b in dF] for a in dF]); rhs = np.array([float(np.dot(a, f)) for a in dF])
        gam = np.linalg.solve(Fm + 1e-10 * np.trace(Fm) * np.eye(len(dF)), rhs)
        z = g - sum(gm * dg for gm, dg in zip(gam, dG))
    else: z = g
    if it % CHECK == 0 or it == IT:
        eS, eR = proj_affine(xS, xR); eS = np.array([blockmap(eS[p], Mback) for p in range(6)]); eR = blockmap(eR, Mback)
        m = [mineig(eS[p]) for p in range(6)] + [mineig(eR)]
        print(f'it {it}: |f| {fn:.3e}  affine-point min eigs {np.array2string(np.array(m), formatter={'float_kind': lambda v: f'{v:.2e}'}, separator=',')}  rejects {nrej} [{time.time()-t0:.0f}s]', flush=True)
        if min(m) >= float(os.environ.get('FEAS', EPS / 2)):
            np.savez(f'{OUT}_feasible.npz', S=eS, R=eR, C=C, PM=np.array(PM), RM=np.array(RM), MODE=MODE, EXTRA=DIG)
            print(f'FEASIBLE CANDIDATE (floating point) at it {it}: worst block eig {min(m):.3e}', flush=True); break
        if it % (5 * CHECK) == 0: np.savez(f'{OUT}_state.npz', S=eS, R=eR, PM=np.array(PM), RM=np.array(RM))
def save_compact(path, S, R):
    iu = np.triu_indices(NS); ir = np.triu_indices(NRR)
    np.savez_compressed(path, Su=np.array([S[p][iu] for p in range(6)]).astype(np.complex64), Ru=R[ir].astype(np.float32),
                        PM=np.array(PM), RM=np.array(RM), C=C, MODE=MODE, EXTRA=DIG)
if os.environ.get('FINALSAVE'):   # float64 state in diag coordinates, for continuation across runs
    eS, eR = proj_affine(xS, xR); eS = np.array([blockmap(eS[p], Mback) for p in range(6)]); eR = blockmap(eR, Mback)
    np.savez(os.environ['FINALSAVE'], S=eS, R=eR, PM=np.array(PM), RM=np.array(RM)); print('final state saved', flush=True)
if os.environ.get('COMPACT'):
    eS, eR = proj_affine(xS, xR); eS = np.array([blockmap(eS[p], Mback) for p in range(6)]); eR = blockmap(eR, Mback)
    save_compact(f'{OUT}_compact.npz', eS, eR); print('compact state saved', flush=True)
print('done', flush=True)
