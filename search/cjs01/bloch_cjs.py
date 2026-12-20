"""CJS-01 Bloch machinery (floating point, exploratory, untrusted).
Single-wave leading-order backgrounds c(X) = Re(c_hat e^{i q.X}) and the joint first-order operator
(four-corner averaged magnetic + multiplier) in the block-local Coulomb slice, with the background momentum q kept
separate from the fluctuation momentum k: the operator couples k -> k + q, so for q = 2 pi m / N the normalised problem
lives on the chain k, k+q, ..., k+(N-1)q (N x 240 for the abelian charged sector).
Geometry and all offset coefficients come from block 0 of the Mc = 3 torus; every operator here has block range <= 1
per step, and offsets are composed (link block, then column block), so arbitrary q and k are exact Bloch folds."""
import os, sys, time, itertools
os.environ['YM_MC'] = '3'
import numpy as np, scipy.sparse as sp, scipy.linalg as sla
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)) if '__file__' in globals() else '.')
import bgH as b
from census52 import paths, occurrences
t0 = time.time()

def rel(Y, X):   # true offset of block Y relative to block X, in {-1,0,1}^4
    return tuple(int(t) for t in ((b.COARSE[Y] - b.COARSE[X] + 1) % 3 - 1))

H = b.Hessian(b.identity_bg())
T0 = (b.P - H.RU @ H.LP).tocsr()[0::3, 0::3].tocsc()
Ls = H.L[0::3, 0::3].tocsr()
print(f'flat tangent map on Mc=3 [{time.time()-t0:.0f}s]', flush=True)
# translation-covariant block basis: inner links by LINK_TYPE (136), each face's 27 links by LINK_TYPE -> 26 orthonormal combos
inner_types = sorted({int(b.LINK_TYPE[l]) for l in np.nonzero(b.KIND == 0)[0]})
assert len(inner_types) == 136
ityp = {t: j for j, t in enumerate(inner_types)}
qf, _ = np.linalg.qr((np.eye(27) - 1 / 27)[:, :26])
rows_q, cols_q, vals_q = [], [], []
for l in np.nonzero(b.KIND == 0)[0]:
    rows_q.append(l); cols_q.append(int(b.LINK_BLOCK[l]) * 240 + ityp[int(b.LINK_TYPE[l])]); vals_q.append(1.0)
for e, fl in enumerate(b.FACES):
    X, mu = divmod(e, 4)
    fl = fl[np.argsort(b.LINK_TYPE[fl])]
    for j in range(26):
        rows_q += list(fl); cols_q += [X * 240 + 136 + mu * 26 + j] * 27; vals_q += list(qf[:, j])
Q = sp.csr_matrix((vals_q, (rows_q, cols_q)), shape=(b.NLK, b.NB * 240))
G = (T0 @ Q).tocsr()
# block-local Coulomb map (inner-link divergence zero at the 80 non-centre sites, Dirichlet at the centre)
NS, NL = b.NS, b.NLK
Dfull = sp.lil_matrix((NL, NS))
for l in range(NL):
    t = l // 4; h = int(b.sidx(b.SITES[t] + b.unit(l % 4))); Dfull[l, h] += 1; Dfull[l, t] -= 1
Dfull = Dfull.tocsr()
blk0_sites = [s for s in range(NS) if b.BLOCK_OF_SITE[s] == 0]
cen0 = [s for s in blk0_sites if not np.any(b.LOC_OF_SITE[s])][0]
Wc = sp.lil_matrix((NS, NL))
for X in range(b.NB):
    sites = [s for s in range(NS) if b.BLOCK_OF_SITE[s] == X]
    cen = [s for s in sites if not np.any(b.LOC_OF_SITE[s])][0]; keep = [s for s in sites if s != cen]
    inn = [l for l in range(NL) if b.LINK_BLOCK[l] == X and b.KIND[l] != 2]
    Din = Dfull[inn][:, keep].toarray(); Lap = Din.T @ Din
    Wx = -np.linalg.solve(Lap, Din.T)
    for i, s in enumerate(keep):
        for j, l in enumerate(inn):
            if abs(Wx[i, j]) > 1e-15: Wc[s, l] = Wx[i, j]
GC = ((sp.identity(NL) + Dfull @ Wc.tocsr()) @ G).tocsr()
print(f'Coulomb tangent rows ready [{time.time()-t0:.0f}s]', flush=True)


_rowcache = {}
def row(l):
    """GC row of link l as {offset of column block relative to block 0: 240-vector}."""
    if l in _rowcache: return _rowcache[l]
    r = GC.getrow(l).tocoo(); ol = np.array(rel(int(b.LINK_BLOCK[l]), 0)); out = {}
    for c, v in zip(r.col, r.data):
        d = tuple(int(t) for t in ol + np.array(rel(c // 240, int(b.LINK_BLOCK[l]))))
        out.setdefault(d, np.zeros(240))[c % 240] += v
    _rowcache[l] = out
    return out

sgn = np.array([1, 1, -1, -1])
planes = [(m, n) for m in range(4) for n in range(m + 1, 4)]
LINKS = []; LPOS = {}
def lid(l):
    if l not in LPOS: LPOS[l] = len(LINKS); LINKS.append(l)
    return LPOS[l]
CLS = []   # (plane, [4 link ids]) for plaquettes based in block 0
for x in blk0_sites:
    for pi_, (m, n) in enumerate(planes):
        xm = int(b.sidx(b.SITES[x] + b.unit(m))); xn = int(b.sidx(b.SITES[x] + b.unit(n)))
        CLS.append((pi_, [lid(l) for l in (x * 4 + m, xm * 4 + n, xn * 4 + m, x * 4 + n)]))
def ltype(l): return b.LTIDX[(tuple(int(t) for t in b.LOC_OF_SITE[l // 4]), l % 4)]
NT = len(b.LTYPES)
tree_types = {ltype(l) for l in np.nonzero(b.KIND == 1)[0]}
free_types = [t for t in range(NT) if t not in tree_types]
fidx = {t: i for i, t in enumerate(free_types)}
FACE0 = []
for mu in range(4):
    r = Ls.getrow(mu).tocoo(); FACE0.append([(int(l), float(v)) for l, v in zip(r.col, r.data)])
BR = [float(Ls[mu, b.FACES[mu]].sum()) for mu in range(4)]
def face_pairs():
    out = {}
    for mu in range(4):
        gam = {}
        for w, seq in paths(mu):
            occ, _ = occurrences(seq)
            for i in range(len(occ)):
                for j in range(i + 1, len(occ)):
                    (ei, si), (ej, sj) = occ[i], occ[j]
                    if ei != ej: gam[(ei, ej)] = gam.get((ei, ej), 0) + w * si * sj
        out[mu] = [(e1, e2, v / 46656) for (e1, e2), v in gam.items() if v]
    return out
FP = face_pairs()
def li0(r): return lid(int(b.sidx(np.array(r[0]))) * 4 + r[1])
FPI = {mu: [(li0(r1), li0(r2), g) for (r1, r2, g) in FP[mu]] for mu in range(4)}
NLINK = len(LINKS)
OFFS = sorted({d for l in LINKS for d in row(l)})
RD = []
for d in OFFS:
    rr, cc, vv = [], [], []
    for i, l in enumerate(LINKS):
        v = row(l).get(d)
        if v is not None:
            nz = np.nonzero(v)[0]; rr += [i] * len(nz); cc += list(nz); vv += list(v[nz])
    RD.append(sp.csr_matrix((vv, (rr, cc)), shape=(NLINK, 240)))
OFFA = np.array(OFFS, float)
SINC = sp.lil_matrix((len(CLS), NLINK))
for ci, (pi_, ids) in enumerate(CLS):
    for i, l in enumerate(ids): SINC[ci, l] += sgn[i]
SINC = SINC.tocsr()
print(f'links {NLINK}, offsets {len(OFFS)} (max |d| {int(np.abs(OFFA).max())}), classes {len(CLS)} [{time.time()-t0:.0f}s]', flush=True)

def F(k):
    ph = np.exp(1j * OFFA @ np.asarray(k, float))
    out = np.zeros((NLINK, 240), complex)
    for p, R in zip(ph, RD): out += p * R.toarray() if False else p * R
    return np.asarray(out)
def Hk(k):
    Kv = SINC @ F(k); Hm = Kv.conj().T @ Kv; return (Hm + Hm.conj().T) / 2

def background(q, chat):
    q = np.asarray(q, float)
    Kq = np.zeros((len(CLS), len(free_types)), complex)
    for ci, (pi_, ids) in enumerate(CLS):
        for i, li in enumerate(ids):
            l = LINKS[li]; t = ltype(l)
            if t in fidx: Kq[ci, fidx[t]] += sgn[i] * np.exp(1j * np.dot(q, rel(int(b.LINK_BLOCK[l]), 0)))
    Bq = np.zeros((4, len(free_types)), complex)
    for mu in range(4):
        for l, v in FACE0[mu]:
            t = ltype(l)
            if t in fidx: Bq[mu, fidx[t]] += v * np.exp(1j * np.dot(q, rel(int(b.LINK_BLOCK[l]), 0)))
    n = len(free_types)
    KKT = np.block([[Kq.conj().T @ Kq, Bq.conj().T], [Bq, np.zeros((4, 4))]])
    sol = np.linalg.lstsq(KKT, np.concatenate([np.zeros(n), np.asarray(chat, complex)]), rcond=None)[0]
    A = sol[:n]; f = Kq @ A; g = Kq.conj().T @ f
    lam = np.array([sum(g[fidx[ltype(int(l))]] for l in b.FACES[mu] if ltype(int(l)) in fidx) / BR[mu] for mu in range(4)])
    return f, lam, float(np.linalg.norm(Bq @ A - chat))

W_AVG = {(0, 1): 1, (0, 3): 1, (1, 2): -1, (2, 3): 1}
W_C0 = {(i, j): 2 * sgn[i] * sgn[j] for i in range(4) for j in range(i + 1, 4)}
def Dop(f, lam, wts=W_AVG, mult=True):
    rr, cc, vv = [], [], []
    for ci, (pi_, ids) in enumerate(CLS):
        if abs(f[ci]) < 1e-15: continue
        for (i, j), w in wts.items():
            c = f[ci] * w; rr += [ids[i], ids[j]]; cc += [ids[j], ids[i]]; vv += [c / 2j, -c / 2j]
    if mult:
        for mu in range(4):
            if abs(lam[mu]) < 1e-15: continue
            for (a, bb, g) in FPI[mu]:
                c = -2 * g * lam[mu]; rr += [a, bb]; cc += [bb, a]; vv += [c / 2j, -c / 2j]
    return sp.csr_matrix((vv, (rr, cc)), shape=(NLINK, NLINK))
def Jq(k, q, D):
    Fa = F(np.asarray(k) + np.asarray(q)); Fb = F(k)
    return Fa.conj().T @ (D @ Fb)
def chain_lmax(k, q, N, D, Fcache=None, Hcache=None):
    ks = [np.asarray(k, float) + j * np.asarray(q, float) for j in range(N)]
    Fs = [F(kk) for kk in ks]
    A = np.zeros((N * 240, N * 240), complex); B = np.zeros_like(A)
    for j in range(N):
        Kv = SINC @ Fs[j]; B[j*240:(j+1)*240, j*240:(j+1)*240] = Kv.conj().T @ Kv
        Jj = Fs[(j + 1) % N].conj().T @ (D @ Fs[j]) / 2
        a, bb = ((j + 1) % N) * 240, j * 240
        A[a:a+240, bb:bb+240] += Jj; A[bb:bb+240, a:a+240] += Jj.conj().T
    A = (A + A.conj().T) / 2; B = (B + B.conj().T) / 2
    return float(sla.eigh(A, B, eigvals_only=True)[-1])
def max_angle(f, q, N):
    th = np.array([np.dot(q, X) for X in itertools.product(range(N), repeat=4)])
    return float(np.abs((f[:, None] * np.exp(1j * th)[None, :]).real).max())

# ---------------- optimiser over (k, c_hat) for one background momentum q = 2 pi m / N ----------------
from scipy.optimize import linprog, minimize
def dF(k, a):
    ph = 1j * OFFA[:, a] * np.exp(1j * OFFA @ np.asarray(k, float))
    out = np.zeros((NLINK, 240), complex)
    for p, R in zip(ph, RD):
        if p != 0: out += p * R
    return np.asarray(out)

class Wave:
    def __init__(self, m, N, wts=W_AVG, mult=True):
        self.N = N; self.q = 2 * np.pi * np.asarray(m, float) / N
        fs, ls = [], []
        for j in range(4):
            e = np.zeros(4, complex); e[j] = 1
            f, lam, r = background(self.q, e); assert r < 1e-9
            fs.append(f); ls.append(lam)
        self.real_only = (N == 2)
        self.nx = 4 if self.real_only else 8
        self.fb = [fs[j] for j in range(4)] + ([] if self.real_only else [1j * fs[j] for j in range(4)])
        self.lb = [ls[j] for j in range(4)] + ([] if self.real_only else [1j * ls[j] for j in range(4)])
        self.Db = [Dop(self.fb[j], self.lb[j], wts, mult) for j in range(self.nx)]
        th = 2 * np.pi * np.arange(N) / N
        P = np.stack([np.concatenate([(fb * np.exp(1j * t)).real for t in th]) for fb in self.fb], 1)
        keep = np.abs(P).max(1) > 1e-12
        self.P = P[keep]
    def angle(self, x): return float(np.abs(self.P @ x).max())
    def D(self, x):
        out = self.Db[0] * x[0]
        for j in range(1, self.nx): out = out + self.Db[j] * x[j]
        return out
    def solve(self, k, x):
        N = self.N; ks = [np.asarray(k, float) + j * self.q for j in range(N)]
        Fs = [F(kk) for kk in ks]; D = self.D(x)
        A = np.zeros((N * 240, N * 240), complex); B = np.zeros_like(A)
        for j in range(N):
            Kv = SINC @ Fs[j]; B[j*240:(j+1)*240, j*240:(j+1)*240] = Kv.conj().T @ Kv
            Jj = Fs[(j + 1) % N].conj().T @ (D @ Fs[j]) / 2
            a, bb = ((j + 1) % N) * 240, j * 240
            A[a:a+240, bb:bb+240] += Jj; A[bb:bb+240, a:a+240] += Jj.conj().T
        A = (A + A.conj().T) / 2; B = (B + B.conj().T) / 2
        w, V = sla.eigh(A, B, subset_by_index=[N * 240 - 1, N * 240 - 1])
        v = V[:, 0]
        return float(w[0]), [v[j*240:(j+1)*240] for j in range(N)], Fs, ks
    def grad_x(self, vs, Fs):
        N = self.N; us = [Fs[j] @ vs[j] for j in range(N)]
        return np.array([sum((us[(j + 1) % N].conj() @ (Db @ us[j])).real for j in range(N)) for Db in self.Db])
    def grad_k(self, lam, vs, Fs, ks, x):
        N = self.N; D = self.D(x); us = [Fs[j] @ vs[j] for j in range(N)]
        g = np.zeros(4)
        for a in range(4):
            ups = [dF(ks[j], a) @ vs[j] for j in range(N)]
            dA = sum(((ups[(j + 1) % N].conj() @ (D @ us[j])) + (us[(j + 1) % N].conj() @ (D @ ups[j]))).real for j in range(N))
            dB = sum(2 * ((SINC @ us[j]).conj() @ (SINC @ ups[j])).real for j in range(N))
            g[a] = dA - lam * dB
        return g
    def x_step(self, g):
        n = self.nx
        A_ub = np.vstack([self.P, -self.P]); b_ub = np.ones(2 * len(self.P))
        r = linprog(-g, A_ub=A_ub, b_ub=b_ub, bounds=[(None, None)] * n, method='highs')
        return r.x
    def optimise(self, k, x, iters=12, kiters=25, log=None):
        x = x / self.angle(x); best = -9
        for it in range(iters):
            # k ascent at fixed x (normalised slope = lambda since angle(x) = 1)
            def fun(kk):
                lam, vs, Fs, ks = self.solve(kk, x)
                return -lam, -self.grad_k(lam, vs, Fs, ks, x)
            r = minimize(fun, k, jac=True, method='L-BFGS-B', options={'maxiter': kiters})
            k = r.x
            lam, vs, Fs, ks = self.solve(k, x)
            # x ascent at fixed k: linearise lambda (convex in x) over the angle polytope
            xn = self.x_step(self.grad_x(vs, Fs))
            lam2 = self.solve(k, xn)[0]
            if log: log(f'      it {it}: k {np.round(np.mod(k, 2*np.pi), 4)} slope {lam:.5f} -> vertex {lam2:.5f}')
            if lam2 > lam + 1e-7: x = xn / self.angle(xn); best = lam2
            else: best = lam; break
        return best, k, x
