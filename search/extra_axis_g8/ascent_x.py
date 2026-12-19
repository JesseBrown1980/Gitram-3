"""Review 60 (search side, untrusted floating point): lean factor ascent for the plane-local wall on a product grid.
Maximize F(B) = sum_q ||X_q^* M_q X_q||_1 / sum_q tr(X_q^* H_q X_q), X_q = [B_k : k over plane point q],
which equals the dual value of Z_k = B_k B_k^* with the closed-form optimal P (so every F is a valid lower bound).
Gradient (envelope, signs fixed): M_q X_q sign(X_q^* M_q X_q) - F H_q X_q, scattered to the momenta; backtracking steps.
Usage: ascent.py G r iters out.npz [init.npz|fine4] """
import sys, os, time, itertools, gzip, struct, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
from axes import axis_table
G, R, IT, OUT = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]; MODE = os.environ.get('MODE', 'plane'); INIT = sys.argv[5] if len(sys.argv) > 5 else None; ODDW = float(sys.argv[6]) if len(sys.argv) > 6 else 0.7
herm = lambda A: (A + A.conj().swapaxes(-1, -2)) / 2
s = np.load(os.path.join(HERE, 'stencils_planes.npz')); sc = 729 / 1e12
OFFS = s['OFFS'].astype(float); HP = s['HP'].astype(float) * sc; OM = s['OM'].astype(float) * sc
PLANES = [(a, b) for a in range(4) for b in range(a + 1, 4)]
tab = axis_table(); step = 8 // G
theta = np.array([[2 * np.arctan2(*tab[j][t * step]) for t in range(G)] for j in range(4)])
K = list(itertools.product(range(G), repeat=4)); KI = {t: i for i, t in enumerate(K)}
def extra_axis(p):
    m, n = PLANES[p]; off = [j for j in range(4) if j not in (m, n)]
    return {'plane': None, 'low': off[0], 'high': off[1]}[MODE] if MODE in ('plane', 'low', 'high') else off[int(MODE[p])]
Hq, Mq, FIB = [], [], []
for p, (m, n) in enumerate(PLANES):
    Hp, Mp, Fp = [], [], []
    ex = extra_axis(p); axes_kept = (m, n) if ex is None else (m, n, ex)
    for pt in itertools.product(range(G), repeat=len(axes_kept)):
        u, w = pt[0], pt[1]
        ph = np.exp(1j * (OFFS[:, m] * theta[m, u] + OFFS[:, n] * theta[n, w]))
        Hp.append(herm(np.tensordot(ph, HP[p], 1))); Mp.append(herm(-0.5j * np.tensordot(ph, OM[p], 1)))
        Fp.append([i for i, t in enumerate(K) if tuple(t[a] for a in axes_kept) == pt])
    Hq.append(np.array(Hp)); Mq.append(np.array(Mp)); FIB.append(np.array(Fp))
nK = len(K)
import scipy.linalg as sla
Hk_planes = [[(p, FIB[p].tolist()) for p in range(6)]]
qidx = np.zeros((nK, 6), dtype=int)  # point index of each momentum in each plane
for p in range(6):
    for qi, fib in enumerate(FIB[p]):
        for k in fib: qidx[k, p] = qi
Lk = np.empty((nK, 240, 240), dtype=np.complex64 if G == 8 else complex)
for k in range(nK):
    Hk = sum(Hq[p][qidx[k, p]] for p in range(6)); Lk[k] = np.linalg.cholesky(herm(Hk))
def B_of(C): return np.array([sla.solve_triangular(Lk[k].astype(complex), C[k], lower=True, trans='C') for k in range(nK)])
def gC_of(gB): return np.array([sla.solve_triangular(Lk[k].astype(complex), gB[k], lower=True) for k in range(nK)])
def evaluate(B, grad=True):
    Nv = 0.0; Dv = 0.0; gN = np.zeros_like(B) if grad else None; gD = np.zeros_like(B) if grad else None
    for p in range(6):
        nq, fl = FIB[p].shape
        X = B[FIB[p]]                                   # (points, fiber, 240, r)
        X = X.transpose(0, 2, 1, 3).reshape(nq, 240, -1)
        MX = Mq[p] @ X; HX = Hq[p] @ X
        Gm = herm(X.conj().swapaxes(1, 2) @ MX); w, U = np.linalg.eigh(Gm)
        Nv += np.abs(w).sum(); Dv += np.real(np.einsum('qij,qij->', X.conj(), HX))
        if grad:
            S = (U * np.sign(w)[:, None, :]) @ U.conj().swapaxes(1, 2)
            a = (MX @ S).reshape(nq, 240, fl, -1).transpose(0, 2, 1, 3); b = HX.reshape(nq, 240, fl, -1).transpose(0, 2, 1, 3)
            np.add.at(gN, FIB[p], a); np.add.at(gD, FIB[p], b)
    F = Nv / Dv
    return F, Dv, ((gN - F * gD) / Dv if grad else None)
if INIT == 'fine4':
    raw = gzip.decompress(open(os.path.join(HERE, 'fine4.i64.gz'), 'rb').read())
    v = np.frombuffer(raw, dtype='<i8'); g4, r4 = int(v[0]), int(v[1]); Bf = v[3:3 + 2 * 256 * r4 * 240].reshape(2, 256, r4, 240).astype(float)
    B4 = (Bf[0] + 1j * Bf[1]).transpose(0, 2, 1)       # (256, 240, r4)
    K4 = list(itertools.product(range(4), repeat=4))
    B = np.zeros((nK, 240, R), complex)
    for i, t in enumerate(K):
        if G == 4: B[i] = B4[K4.index(t)][:, :R]
        else:
            t4 = tuple(x // 2 for x in t); B[i] = B4[K4.index(t4)][:, :R] * (1.0 if all(x % 2 == 0 for x in t) else ODDW)
elif INIT and INIT.endswith('.npz'):
    B = np.load(INIT)['B'].astype(complex)
else:
    rng = np.random.default_rng(1); B = rng.standard_normal((nK, 240, R)) + 1j * rng.standard_normal((nK, 240, R))
C = np.array([Lk[k].astype(complex).conj().T @ B[k] for k in range(nK)]); C /= np.sqrt(np.real(np.vdot(C, C)))
def evalC(C):
    B = B_of(C); F, Dv, gB = evaluate(B); g = gC_of(gB); g -= np.real(np.vdot(C, g)) * C / np.real(np.vdot(C, C)); return F, g, B
F, g, B = evalC(C)
eta = 1e-2; t0 = time.time(); print(f'G={G} r={R}: start F {F:.6f} (conjugate gradient)', flush=True)
d = g.copy(); gprev = g.copy()
for it in range(1, IT + 1):
    dn = np.sqrt(np.real(np.vdot(d, d)))
    if np.real(np.vdot(d, g)) <= 0: d = g.copy(); dn = np.sqrt(np.real(np.vdot(d, d)))
    tried = 0
    while True:
        Cc = C + (eta / dn) * d; Cc /= np.sqrt(np.real(np.vdot(Cc, Cc)))
        Fc, gc, Bc = evalC(Cc); tried += 1
        if Fc > F or tried > 12: break
        eta *= 0.5
    if Fc > F:
        beta = max(0.0, np.real(np.vdot(gc, gc - g)) / max(np.real(np.vdot(g, g)), 1e-300))
        C, F, B = Cc, Fc, Bc
        d = gc + beta * (d - np.real(np.vdot(C, d)) * C)       # transport: drop the radial part
        g = gc; eta *= 1.3
    else:
        d = g.copy()
    if it % 10 == 0 or it == IT:
        print(f'iter {it}: F {F:.6f} step {eta:.2e} [{time.time()-t0:.0f}s]', flush=True)
        np.savez_compressed(OUT, B=B.astype(np.complex64), F=F, G=G, r=R, it=it)
np.savez_compressed(OUT, B=B.astype(np.complex64), F=F, G=G, r=R, it=IT)
