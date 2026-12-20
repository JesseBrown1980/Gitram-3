"""Review 65f: the harmonic pencil on the ternary momentum grid in Eisenstein integers (no floating point).
On the 9^4 periodic lattice (3 blocks per side) the block operator splits exactly into the 81 coarse momenta
k = 2*pi*m/3, m in {0,1,2}^4, where every Fourier phase is a cube root of unity: 2*omega^t = A + B*sqrt(-3) with
(A, B) = (2, 0), (-1, 1), (-1, -1) for t = 0, 1, 2.  With S_d = sum_p sigma_p OMX[p][d]:
    Hs = 2*DIV*(X2 + sqrt(-3)*Y2),  X2 = sum_d A_d H0X[d],  Y2 = sum_d B_d H0X[d]
    Ms = Xm + sqrt(-3)*Ym,          Xm = 3 sum_d B_d S_d,   Ym = -sum_d A_d S_d
satisfy  lambda(Ms, Hs) = sqrt(3) * lambda(M_sigma(k), H0(k))  exactly, all entries rational integers.
* upper bound: cn*Hs - cd*Ms = X + sqrt(-3)*Y is positive definite  <=>  [[3X, -3Y], [3Y, X]] (480 x 480 integer) is
  positive definite (congruence by diag(I, I/sqrt 3) of the real form of X + i*sqrt(3)*Y); checked by review 63's
  independent fixed-point Cholesky pd63 (integer only).  Then lambda_max(M_sigma, H0) < (cn/cd)/sqrt(3).
* lower bound: for psi = u + v*sqrt(-3) (integer vectors), psi^* Ms psi / psi^* Hs psi is computed exactly; it is a
  lower bound on sqrt(3)*lambda_max.
numpy is used to hold integer arrays only (int64 for the matrices, Python integers for the exact quadratic forms)."""
import sys, os, subprocess, itertools, struct
import numpy as np

AB = {0: (2, 0), 1: (-1, 1), 2: (-1, -1)}          # ternary grid, k = 2 pi m / 3
AB6 = {0: (2, 0), 1: (1, 1), 2: (-1, 1), 3: (-2, 0), 4: (-1, -1), 5: (1, -1)}   # sixfold grid, k = 2 pi m / 6 (sixth roots of unity, still Eisenstein)


class Form:
    def __init__(self, npz, key, div, N=3):
        d = np.load(npz)
        self.offs = [tuple(int(t) for t in o) for o in d['offs']]
        self.H0X = d['H0X'].astype(np.int64)
        self.OMX = d[key].astype(np.int64)
        self.DIV = div
        self.N = N; self.tab = AB if N == 3 else AB6

    def mats(self, m, sigma_mask):
        X2 = np.zeros((240, 240), dtype=np.int64); Y2 = np.zeros_like(X2)
        Xm = np.zeros_like(X2); Ym = np.zeros_like(X2)
        sig = [-1 if (sigma_mask >> p) & 1 else 1 for p in range(6)]
        for i, d in enumerate(self.offs):
            t = sum(mj * dj for mj, dj in zip(m, d)) % self.N
            A, B = self.tab[t]
            S = sum(sig[p] * self.OMX[p, i] for p in range(6))
            X2 += A * self.H0X[i]; Y2 += B * self.H0X[i]
            Xm += 3 * B * S; Ym += -A * S
        return 2 * self.DIV * X2, 2 * self.DIV * Y2, Xm, Ym   # Hs = HX + sqrt(-3) HY, Ms = Xm + sqrt(-3) Ym

    def pd_matrix(self, m, sigma_mask, cn, cd):
        HX, HY, Xm, Ym = self.mats(m, sigma_mask)
        X = cn * HX - cd * Xm; Y = cn * HY - cd * Ym
        assert (X == X.T).all() and (Y == -Y.T).all(), 'not Hermitian'
        T = np.block([[3 * X, -3 * Y], [3 * Y, X]])
        mx = int(np.abs(T).max()); s = 0
        while (mx << (s + 1)) < (1 << 50): s += 1
        return T << s, s


def run_pd63(T, pd63='./pd63'):
    n = T.shape[0]
    blob = struct.pack('<qq', n, 0) + T.astype('<i8').tobytes()
    p = subprocess.run([pd63], input=blob, capture_output=True)
    return p.stdout.decode().strip()


def quad(X, Y, u, v):
    """psi^* (X + sqrt(-3) Y) psi for psi = u + sqrt(-3) v, exactly; returns (real, sqrt(-3) part)."""
    Xo = X.astype(object); Yo = Y.astype(object); uo = np.array(u, dtype=object); vo = np.array(v, dtype=object)
    wa = Xo.dot(uo) - 3 * Yo.dot(vo); wb = Xo.dot(vo) + Yo.dot(uo)
    return int(uo.dot(wa) + 3 * vo.dot(wb)), int(uo.dot(wb) - vo.dot(wa))


def rayleigh(form, m, sigma_mask, u, v):
    HX, HY, Xm, Ym = form.mats(m, sigma_mask)
    num, ni = quad(Xm, Ym, u, v); den, di = quad(HX, HY, u, v)
    assert ni == 0 and di == 0 and den > 0, 'quadratic forms must be real and the denominator positive'
    return num, den   # sqrt(3) * lambda_max(M_sigma, H0) >= num/den
