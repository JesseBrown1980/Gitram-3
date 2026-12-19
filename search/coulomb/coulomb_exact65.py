"""Review 65b: EXACT integer symbol in the block-local Coulomb slice (no floating point).
G_C = G + d W G|inner, W = -Lap^{-1} d^T (Dirichlet at the centre). With D = 181440 (common denominator of Lap^{-1})
and S = 27*46656: integer rows  GC_int = D * (S*G) + d (Wint (S*G)|inner),  Wint = D*W (integers).
Checks (integers): H0 from GC equals D^2 * H0X of review 53 exactly; each plane form has support only on in-plane offsets.
Output: symbol_coulomb_exact.npz with H0X (scale (S*D)^2 reduced by the common gcd g) and OMX on the same 33 offsets."""
import os, sys, time
os.environ['YM_MC'] = '3'
sys.path.insert(0, '/home/claude/r52/struct'); sys.path.insert(0, '/home/claude/r52')
exec(open('build65.py').read().split("print(f'S*G built")[0])
from fractions import Fraction as F
from math import gcd
t0 = time.time()
def blk_rel(Y, B): return ((b.COARSE[Y] - b.COARSE[B] + 1) % 3) - 1
planes = [(m, n) for m in range(4) for n in range(m + 1, 4)]
blk0 = [int(s) for s in range(b.NS) if b.BLOCK_OF_SITE[s] == 0]; sidx0 = {s: i for i, s in enumerate(blk0)}
centre = [s for s in blk0 if not any(b.LOC_OF_SITE[s])][0]
inner0 = [l for l in range(b.NLK) if b.LINK_BLOCK[l] == 0 and b.KIND[l] != 2]
def head(l): return int(b.sidx(b.SITES[l // 4] + b.unit(l % 4)))
keep = [s for s in blk0 if s != centre]; kid = {s: i for i, s in enumerate(keep)}; n = len(keep)
Lm = [[0] * n for _ in range(n)]
for l in inner0:
    t, h = l // 4, head(l)
    for u in (t, h):
        if u in kid: Lm[kid[u]][kid[u]] += 1
    if t in kid and h in kid: Lm[kid[t]][kid[h]] -= 1; Lm[kid[h]][kid[t]] -= 1
M = [[F(x) for x in row] + [F(int(i == j)) for j in range(n)] for i, row in enumerate(Lm)]
for c in range(n):
    p = next(r for r in range(c, n) if M[r][c] != 0); M[c], M[p] = M[p], M[c]
    pv = M[c][c]; M[c] = [x / pv for x in M[c]]
    for r in range(n):
        if r != c and M[r][c] != 0:
            f = M[r][c]; M[r] = [x - f * y for x, y in zip(M[r], M[c])]
Dn = 181440
Linv = [[int(x * Dn) for x in row[n:]] for row in M]
assert all((x * Dn).denominator == 1 for row in M for x in row[n:])
# Wint[s][l] = -D * (Lap^{-1} d^T)[s][l], over block-0 sites s (centre row 0) and inner links l
dT = {}   # (d^T)[site][link] = +1 at head, -1 at tail
for j, l in enumerate(inner0):
    dT.setdefault(head(l), {})[j] = dT.get(head(l), {}).get(j, 0) + 1
    dT.setdefault(l // 4, {})[j] = dT.get(l // 4, {}).get(j, 0) - 1
Wint = {}
for s in keep:
    row = {}
    for s2 in keep:
        c = Linv[kid[s]][kid[s2]]
        if c:
            for j, v in dT.get(s2, {}).items(): row[j] = row.get(j, 0) - c * v
    Wint[s] = {j: v for j, v in row.items() if v}
print('W built (exact)', f'[{time.time()-t0:.0f}s]', flush=True)
def rows_int(l):   # S*G row of link l: {true offset: {col: int}}
    row = GS.getrow(l).tocoo(); Bl = b.LINK_BLOCK[l]; out = {}
    for cc, vv in zip(row.col, row.data):
        d = tuple(int(t) for t in (blk_rel(Bl, 0) + blk_rel(cc // 240, Bl)))
        out.setdefault(d, {})[int(cc % 240)] = out.setdefault(d, {}).get(int(cc % 240), 0) + int(vv)
    return out
inner_rows = [rows_int(l) for l in inner0]
def omega0(s):   # Wint-weighted sum of inner rows: omega(s) * D * S, block-0 site s
    acc = {}
    for j, w in Wint.get(s, {}).items():
        for d, cols in inner_rows[j].items():
            a = acc.setdefault(d, {})
            for c, v in cols.items(): a[c] = a.get(c, 0) + w * v
    return acc
OM0 = {s: omega0(s) for s in keep}
def omega(s):
    X = b.BLOCK_OF_SITE[s]; off = blk_rel(X, 0); loc = int(b.sidx(b.SITES[s] - 3 * b.COARSE[X]))
    if loc == centre: return {}
    return {tuple(int(t) for t in (np.array(d) + off)): v for d, v in OM0[loc].items()}
def addrow(acc, r, sg):
    for d, cols in r.items():
        a = acc.setdefault(d, {})
        for c, v in cols.items(): a[c] = a.get(c, 0) + sg * v
sgn = [1, 1, -1, -1]
D53 = np.load('/home/claude/r53/symbol_exact.npz'); offs = [tuple(int(t) for t in o) for o in D53['offs']]; oi = {o: i for i, o in enumerate(offs)}
# exact integer rows per class (Python ints, sparse), then all products by CRT over primes (int64 arithmetic mod p)
CLS = []
for x in blk0:
    for pi_, (m, nn) in enumerate(planes):
        xm = int(b.sidx(b.SITES[x] + b.unit(m))); xn = int(b.sidx(b.SITES[x] + b.unit(nn)))
        Lk = [x * 4 + m, xm * 4 + nn, xn * 4 + m, x * 4 + nn]
        rows = []
        for l in Lk:
            acc = {}
            addrow(acc, {d: {c: Dn * v for c, v in cols.items()} for d, cols in rows_int(l).items()}, 1)
            addrow(acc, omega(head(l)), 1); addrow(acc, omega(l // 4), -1)
            rows.append(acc)
        CLS.append((pi_, rows))
maxrow = max(abs(v) for _, rows in CLS for r in rows for cols in r.values() for v in cols.values())
print('exact rows built; max |row entry| =', maxrow, f'[{time.time()-t0:.0f}s]', flush=True)
PR = [1073741789, 1073741783, 1073741741, 1073741723, 1073741719, 1073741717, 1073741689]   # primes < 2^30
Om4 = [[0] * 4 for _ in range(4)]
for i in range(4):
    for j in range(4):
        if i < j: Om4[i][j] = 2 * sgn[i] * sgn[j]
        elif i > j: Om4[i][j] = -2 * sgn[i] * sgn[j]
res = []
for p in PR:
    Hm = np.zeros((33, 240, 240), dtype=np.int64); Om = np.zeros((6, 33, 240, 240), dtype=np.int64)
    O4 = np.array(Om4, dtype=np.int64) % p; sg = np.array(sgn, dtype=np.int64) % p
    for pi_, rows in CLS:
        offsP = sorted(set(d for r in rows for d in r))
        B = {}
        for d in offsP:
            A = np.zeros((4, 240), dtype=np.int64)
            for i, r in enumerate(rows):
                for c, v in r.get(d, {}).items(): A[i, c] = v % p
            B[d] = A
        for d1 in offsP:
            k1 = (sg @ B[d1]) % p; T1 = (B[d1].T @ O4) % p          # 240x4
            for d2 in offsP:
                dd = tuple(int(t) for t in np.array(d2) - np.array(d1)); o = oi[dd]
                k2 = (sg @ B[d2]) % p
                Hm[o] = (Hm[o] + (k1[:, None] * k2[None, :]) % p) % p
                Om[pi_, o] = (Om[pi_, o] + (T1 @ B[d2]) % p) % p
    res.append((Hm, Om)); print('prime done', p, f'[{time.time()-t0:.0f}s]', flush=True)
# CRT reconstruction to symmetric residues
Mod = 1
for p in PR: Mod *= p
def crt(arrs):
    flat = [a.ravel() for a in arrs]; out = []
    coef = []
    for p in PR:
        Mp = Mod // p; coef.append(Mp * pow(Mp, -1, p))
    for idx in range(flat[0].size):
        v = sum(int(f[idx]) * c for f, c in zip(flat, coef)) % Mod
        out.append(v - Mod if v > Mod // 2 else v)
    return out
Hf = crt([r[0] for r in res]); Of = crt([r[1] for r in res])
mxH = max(abs(v) for v in Hf); mxO = max(abs(v) for v in Of)
print(f'max |H| = {mxH:.3e}, max |Om| = {mxO:.3e}; CRT modulus {Mod:.3e} (must exceed 2*max by a wide margin)', flush=True)
assert 4 * max(mxH, mxO) < Mod
H0ref = D53['H0X'].ravel()
okH = all(Hf[i] == Dn * Dn * int(H0ref[i]) for i in range(len(Hf)))
print('H0 in the Coulomb slice == D^2 * review-53 H0 exactly (integers):', okH, flush=True)
P = planes; inplane = True; nz_off = [set() for _ in range(6)]
for p_ in range(6):
    for o in range(33):
        base = (p_ * 33 + o) * 57600
        if any(Of[base + t] != 0 for t in range(57600)):
            nz_off[p_].add(offs[o])
            if any(offs[o][a] != 0 for a in range(4) if a not in P[p_]): inplane = False
print('nonzero offsets per plane:', [len(s) for s in nz_off], '; all in their own plane (integers):', inplane, flush=True)
g = 0
for v in Hf: g = gcd(g, v)
for v in Of: g = gcd(g, v)
print('common gcd of H and Om:', g, flush=True)
Hr = np.array([v // g for v in Hf], dtype=object).reshape(33, 240, 240); Or = np.array([v // g for v in Of], dtype=object).reshape(6, 33, 240, 240)
mx = max(mxH, mxO) // g
fits = mx < 2 ** 62
print(f'after reduction max |entry| = {mx:.3e}; fits int64: {fits}', flush=True)
if fits:
    np.savez_compressed('symbol_coulomb_exact.npz', offs=np.array(offs), H0X=Hr.astype(np.int64), OMX=Or.astype(np.int64), scale=np.array([Dn, g]))
else:
    import pickle; pickle.dump({'offs': offs, 'H0X': Hr, 'OMX': Or, 'Dn': Dn, 'g': g}, open('symbol_coulomb_exact.pkl', 'wb'))
print('saved', f'[{time.time()-t0:.0f}s]')
