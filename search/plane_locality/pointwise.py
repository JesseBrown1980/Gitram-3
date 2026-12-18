"""Per-momentum per-plane relaxation (original anchor) at grid momentum number T of a G^4 grid: Douglas-Rachford in whitened
coordinates, then Clarabel on the top-24 dual directions.  Saves the unwhitened dual Z's top eigenvectors (subspace for the
grid wall) and the lifted lower bound.  Untrusted floating point.  Usage: pointwise.py G T sweeps out.npz"""
import sys, time, numpy as np, scipy.linalg as sla, cvxpy as cp
from common import load, grid, Hof, Mof, herm
G, T, SW, OUT = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
OFFS, H0, OM = load(); K, Q, kv, over, qk = grid(G); k = kv(K[T])
H = Hof(k, OFFS, H0); Lc = np.linalg.cholesky(H); Li = sla.solve_triangular(Lc, np.eye(240), lower=True)
W = np.array([herm(Li @ Mof(k, p, OFFS, OM) @ Li.conj().T) for p in range(6)])
n = 240; I = np.eye(n); GAM = 5.0; SG = (1, -1); m = 2
def prox_f(Y0, P0, T0, t0):
    t0 = t0 - GAM
    b = Y0 - T0[None] + sum(s * W + P0[:, si] for si, s in enumerate(SG))
    Sb = b.sum(0)
    t = (t0 + np.trace(T0).real + np.trace(Sb).real / (7 + m)) / ((n + 1) - 6 * n / (7 + m))
    S = (Sb + 6 * t * I) / (7 + m); Y = (b - S[None] + t * I[None]) / (1 + m)
    P = np.stack([Y - s * W for s in SG], 1); Tm = t * I - Y.sum(0)
    return Y, P, Tm, t
def split(X):
    w, U = np.linalg.eigh(herm(X)); return (U * np.maximum(w, 0)) @ U.conj().T, (U * np.minimum(w, 0)) @ U.conj().T
Y = np.array([herm(sla.sqrtm(herm(W[p] @ W[p]))) for p in range(6)]); t = 10.6
P = np.stack([Y - s * W for s in SG], 1); Tm = t * I - Y.sum(0); z = [Y, P, Tm, t]; t0 = time.time()
for it in range(1, SW + 1):
    zY, zP, zT, zt = z; xP = np.empty_like(zP); nP = np.empty_like(zP)
    for p in range(6):
        for s in range(2): xP[p, s], nP[p, s] = split(zP[p, s])
    xT, nT = split(zT)
    aY, aP, aT, at = prox_f(2 * zY - zY, 2 * xP - zP, 2 * xT - zT, 2 * zt - zt)
    z = [zY + 1.8 * (aY - zY), zP + 1.8 * (aP - xP), zT + 1.8 * (aT - xT), zt + 1.8 * (at - zt)]
    if it % 100 == 0: print(f'T={T} sweep {it}: primal t {zt:.5f} [{time.time()-t0:.0f}s]', flush=True)
LamT = -nT / GAM
w, U = np.linalg.eigh(herm(LamT)); V = U[:, ::-1][:, :24]
Wc = [herm(V.conj().T @ W[p] @ V) for p in range(6)]
Yv = [cp.Variable((24, 24), hermitian=True) for _ in range(6)]; tv = cp.Variable()
cons = [Yv[p] - s * Wc[p] >> 0 for p in range(6) for s in SG]; cT = tv * np.eye(24) - sum(Yv) >> 0
prob = cp.Problem(cp.Minimize(tv), cons + [cT]); prob.solve(solver='CLARABEL')
Zw = V @ herm(cT.dual_value) @ V.conj().T
Z = herm(Li.conj().T @ Zw @ Li)                   # unwhitened: tr(Z H) = tr(Zw)
wz, Uz = np.linalg.eigh(Z); order = np.argsort(wz)[::-1][:20]
print(f'T={T} k/pi={np.round(k/np.pi,5)}: DR primal {zt:.5f}, compressed lower bound {prob.value:.6f} [{time.time()-t0:.0f}s]', flush=True)
np.savez(OUT, T=T, k=k, primal=zt, lower=prob.value, Zvec=Uz[:, order], Zval=wz[order])
