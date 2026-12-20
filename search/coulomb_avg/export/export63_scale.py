"""Review 55: turn a floating-point Gram candidate into an exact integer certificate and verify it.
  1. unscale to the original integer units of review 53 (scale S^2), round every entry to an integer;
  2. exact affine correction at common scale 140 (lcm of slot multiplicities): per offset, the residual
     140*(target - current) is split equally over its slots (integer because every multiplicity divides 140);
  3. independent exact re-fold: sum_p F(Re S_p) + F(R) = 140*C*H0 on all 63 offsets (zero off support) and
     F(Im S_p) = 140*(-Om_p/2) for every plane, compared entry by entry against review 53's integer data;
  4. exact positive-definiteness of the seven integer blocks: integer fixed-point Cholesky (intchol) and the exact
     __int128 residual test (psdcheck).  Steps 2-4 use integers only; step 1 reads the untrusted search output.
Usage: export63.py candidate.npz C tag   (generalized: plane/residual monomial sets are read from the candidate)"""
import sys, os, subprocess, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); from mkwitness import witness
cand, CSTR, MODE = sys.argv[1], sys.argv[2], (sys.argv[3] if len(sys.argv) > 3 else 'none')
SCALE = float(os.environ.get('SCALE', '1e12'))
CN, CD = (int(t) for t in (CSTR.split('/') if '/' in CSTR else (CSTR, '1')))   # C = CN/CD exactly
assert CN > 0 and CD > 0
C = CSTR
D53 = np.load(os.path.join(HERE, 'symbol_exact.npz'))
offs = [tuple(o) for o in D53['offs']]; oidx = {o: i for i, o in enumerate(offs)}
H0X = D53['H0X'].astype(np.int64); OMX = D53['OMX'].astype(np.int64)
assert (OMX % 2 == 0).all(), 'magnetic coefficients must be even'
planes = [(m, n) for m in range(4) for n in range(m + 1, 4)]
dsc = 1 / np.sqrt(np.diag(H0X[oidx[(0, 0, 0, 0)]].astype(float) / SCALE))
n = 240
def unit(m): e = np.zeros(4, int); e[m] = 1; return e
d = np.load(cand); S = d['S']; R = d['R']
PM = [list(x) for x in d['PM']]; RM = list(d['RM'])   # monomial sets travel with the candidate
def unscale(X, nb):
    Dinv = np.tile(1 / dsc, nb)
    return SCALE * (Dinv[:, None] * X * Dinv[None, :])
def int_herm(X):   # exact Hermitian integer rounding from the upper triangle
    Xr = np.rint(X.real).astype(np.int64); iu = np.triu_indices(X.shape[0], 1)
    Xr.T[iu] = Xr[iu]
    if np.iscomplexobj(X):
        Xi = np.rint(X.imag).astype(np.int64); Xi.T[iu] = -Xi[iu]; np.fill_diagonal(Xi, 0)
        return Xr, Xi
    return Xr, None
NP_ = len(PM[0])
Sr, Si = [], []
for p in range(6):
    x, y = int_herm(unscale(S[p], NP_ ) * CD); Sr.append(x); Si.append(y)
Rr, _ = int_herm(unscale(R, len(RM)) * CD)
blk = lambda X, a, c: X[a * n:(a + 1) * n, c * n:(c + 1) * n]
real_slots = {}
for p in range(6):
    for a, ma in enumerate(PM[p]):
        for c, mc in enumerate(PM[p]):
            real_slots.setdefault(tuple(int(t) for t in mc - ma), []).append(('P', p, a, c))
for a, ma in enumerate(RM):
    for c, mc in enumerate(RM):
        real_slots.setdefault(tuple(int(t) for t in mc - ma), []).append(('R', None, a, c))
imag_slots = [{} for _ in range(6)]
for p in range(6):
    for a, ma in enumerate(PM[p]):
        for c, mc in enumerate(PM[p]):
            imag_slots[p].setdefault(tuple(int(t) for t in mc - ma), []).append((a, c))
def tgt_real(dd): return CN * H0X[oidx[dd]] if dd in oidx else np.zeros((n, n), np.int64)
def tgt_imag(p, dd): return -(CD * OMX[p, oidx[dd]]) // 2 if dd in oidx else np.zeros((n, n), np.int64)
neg = lambda dd: tuple(-t for t in dd)
maxcorr = 0
for dd, slots in real_slots.items():          # one designated slot per pair {d, -d}: an R slot when available
    if neg(dd) < dd: continue
    k, p, a, c = next((s for s in slots if s[0] == 'R' and (dd != (0,0,0,0) or s[2] == s[3])), None) or \
                 next(s for s in slots if dd != (0,0,0,0) or s[2] == s[3])
    cur = sum(blk(Sr[q], x, y) if kk == 'P' else blk(Rr, x, y) for kk, q, x, y in slots)
    r = tgt_real(dd) - cur; maxcorr = max(maxcorr, int(np.abs(r).max()))
    X = Sr[p] if k == 'P' else Rr
    X[a * n:(a + 1) * n, c * n:(c + 1) * n] += r
    if dd != neg(dd): X[c * n:(c + 1) * n, a * n:(a + 1) * n] += r.T
for p in range(6):
    for dd, slots in imag_slots[p].items():
        if neg(dd) < dd: continue
        a, c = next(s for s in slots if dd != (0,0,0,0) or s[0] == s[1])
        cur = sum(blk(Si[p], x, y) for x, y in slots)
        r = tgt_imag(p, dd) - cur; maxcorr = max(maxcorr, int(np.abs(r).max()))
        Si[p][a * n:(a + 1) * n, c * n:(c + 1) * n] += r
        if dd != (0,0,0,0): Si[p][c * n:(c + 1) * n, a * n:(a + 1) * n] -= r.T
        else: assert np.array_equal(r, -r.T)
print(f'exact affine correction applied; largest entry change {maxcorr} (entries up to {max(int(np.abs(x).max()) for x in Sr + [Rr])})', flush=True)
# independent exact re-fold
for X in Sr + [Rr]: assert np.array_equal(X, X.T)
for X in Si: assert np.array_equal(X, -X.T)
nreal = nimag = 0
for dd in real_slots:
    tot = np.zeros((n, n), np.int64)
    for p in range(6):
        for a, ma in enumerate(PM[p]):
            for c, mc in enumerate(PM[p]):
                if tuple(mc - ma) == dd: tot += blk(Sr[p], a, c)
    for a, ma in enumerate(RM):
        for c, mc in enumerate(RM):
            if tuple(mc - ma) == dd: tot += blk(Rr, a, c)
    assert np.array_equal(tot, tgt_real(dd)), dd; nreal += 1
for p in range(6):
    for dd in imag_slots[p]:
        tot = sum(blk(Si[p], a, c) for a, c in imag_slots[p][dd])
        assert np.array_equal(tot, tgt_imag(p, dd)), (p, dd); nimag += 1
for i, o in enumerate(offs):   # every nonzero magnetic coefficient must be covered by the plane's offsets
    for p in range(6):
        if np.abs(OMX[p, i]).max(): assert o in imag_slots[p]
print(f'EXACT FOLDS: {nreal} real offsets = {CN}*H0 (block scale {CD}, zero off support); {nimag} plane-imaginary offsets = -{CD}*Om_p/2', flush=True)
np.savez_compressed(os.path.join(HERE, f'cert_C{CN}_{CD}_{MODE}.npz'), Sr=np.array(Sr), Si=np.array(Si), R=Rr, CN=CN, CD=CD, PM=np.array(PM), RM=np.array(RM))
# exact positive definiteness of the seven blocks: integer-only from here on (intchol + psdcheck, no floating point)
def bitlen_min_diag(Ar):
    return min(int(v).bit_length() for v in np.diag(Ar))
def certify_block(Ar, Ai, path, k=24):
    hi = bitlen_min_diag(Ar) + 2 * k          # shift exponent can never exceed the smallest diagonal entry
    lo = 2 * k - 8
    if not witness(Ar, Ai, k, lo, path)[0]: return None, 'FAIL|not positive definite even at the smallest margin tried'
    while hi - lo > 1:                          # largest exponent for which every integer pivot stays positive
        mid = (lo + hi) // 2
        if witness(Ar, Ai, k, mid, path)[0]: lo = mid
        else: hi = mid
    for ds in range(lo - 1, 2 * k - 9, -1):     # one step of slack, then psdcheck's exact residual test
        if not witness(Ar, Ai, k, ds, path)[0]: continue
        res = subprocess.run([os.path.join(HERE, 'psdcheck'), path], capture_output=True, text=True).stdout.strip()
        if res.startswith('PASS'): return ds, res
    return None, 'FAIL|residual test not passed'
ok = True
for name, (Ar, Ai) in [(f'S{p}', (Sr[p], Si[p])) for p in range(6)] + [('R', (Rr, None))]:
    path = f'/tmp/w_{name}.bin'
    ds, res = certify_block(Ar, Ai, path)
    print(f'{name}: {res}' + (f' (certified lambda_min > 2^{ds - 48} in these integer units, up to the residual)' if ds else ''), flush=True)
    ok = ok and ds is not None
    for pth in (path, path + '.in'):
        if os.path.exists(pth): os.remove(pth)
print('CERTIFICATE', 'VALID' if ok else 'NOT VALID', f'for C = {CN}/{CD}', flush=True)
