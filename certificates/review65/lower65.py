"""Review 65: exact lower bound C_h >= 4.46813 in the block-local Coulomb slice (integer check of a frozen witness).

The witness (`lower_witness_coulomb.txt`) gives a rational momentum tan(k_j/2) = a_j/b_j, a colour pattern sigma_p = +-1
and a Gaussian-integer vector psi. With the exact integer symbol (`symbol_exact.npz`; any positive common factor of H0 and
the magnetic forms cancels), this script computes in Python integers

    R = psi^* M_sigma(k) psi / psi^* H0(k) psi,   M_sigma(k) = sum_p sigma_p * (-(i/2)) * sum_d e^{i d.k} OMX[p, d],

using e^{i k_j} = (b^2 - a^2 + 2iab)/(a^2 + b^2), so both quadratic forms are Gaussian integers after multiplying by
Q = prod_j (a_j^2 + b_j^2). It checks that both imaginary parts are exactly 0 and that the denominator is positive.
Since R is a Rayleigh quotient of the generalized pencil (M_sigma(k), H0(k)) and the per-plane colour lemma allows any
|f_p| <= 1, R <= C_h. numpy is used only to read the .npz into Python integers; no floating-point value enters the check.

Usage: python3 lower65.py symbol_exact.npz lower_witness_coulomb.txt [THRESHOLD_NUM THRESHOLD_DEN]
Default threshold 446813/100000. Exit status 0 iff R > threshold."""
import sys
import numpy as np

sym = np.load(sys.argv[1])
offs = [tuple(int(t) for t in o) for o in sym['offs']]
H0X = sym['H0X']
OMX = sym['OMX']
tn, td = (int(sys.argv[3]), int(sys.argv[4])) if len(sys.argv) > 4 else (446813, 100000)

AB, SIG, PSI = None, None, {}
for line in open(sys.argv[2]):
    w = line.split('#')[0].split()
    if not w:
        continue
    if w[0] == 'MOMENTUM':
        AB = [tuple(int(x) for x in t.split('/')) for t in w[1:5]]
    elif w[0] == 'SIGNS':
        SIG = [int(x) for x in w[1:7]]
    elif w[0] == 'PSI':
        PSI[int(w[1])] = (int(w[2]), int(w[3]))
n = H0X.shape[1]
assert AB and len(AB) == 4 and all(b > 0 for _, b in AB), 'bad momentum'
assert SIG and len(SIG) == 6 and all(s in (1, -1) for s in SIG), 'bad colour pattern'
assert sorted(PSI) == list(range(n)), 'psi must have one Gaussian integer per coordinate'
RE = [PSI[i][0] for i in range(n)]
IM = [PSI[i][1] for i in range(n)]


def gmul(x, y):
    return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])


Z = [(b * b - a * a, 2 * a * b) for a, b in AB]
q = [a * a + b * b for a, b in AB]


def phase_q(d):  # Q * e^{i d.k} as a Gaussian integer, offsets d_j in {-1, 0, 1}
    out = (1, 0)
    for j, dj in enumerate(d):
        assert dj in (-1, 0, 1), 'offset outside {-1,0,1}^4'
        out = gmul(out, Z[j] if dj == 1 else (Z[j][0], -Z[j][1]) if dj == -1 else (q[j], 0))
    return out


def quad(X):  # psi^* X psi for an integer matrix X (Python integers only)
    rows = X.tolist()
    vr = [sum(int(c) * r for c, r in zip(row, RE)) for row in rows]
    vi = [sum(int(c) * r for c, r in zip(row, IM)) for row in rows]
    return (sum(a * b for a, b in zip(RE, vr)) + sum(a * b for a, b in zip(IM, vi)),
            sum(a * b for a, b in zip(RE, vi)) - sum(a * b for a, b in zip(IM, vr)))


hn = [0, 0]
for i, d in enumerate(offs):
    t = gmul(phase_q(d), quad(H0X[i]))
    hn[0] += t[0]
    hn[1] += t[1]
mn = [0, 0]
for p in range(6):
    for i, d in enumerate(offs):
        if not OMX[p, i].any():
            continue
        t = gmul(phase_q(d), quad(OMX[p, i]))
        mn[0] += SIG[p] * t[0]
        mn[1] += SIG[p] * t[1]
# psi^* M psi * Q = -(i/2) * (mn0 + i mn1) = mn1/2 - i mn0/2
num, num_im, den = mn[1], -mn[0], 2 * hn[0]   # R = num / den
ok = hn[1] == 0 and num_im == 0 and hn[0] > 0
digits = (num * 10 ** 10) // den if den > 0 else 0
print(f'LOWER65|imag_H={hn[1]}|imag_M={num_im}|den_positive={int(hn[0] > 0)}'
      f'|R_floor_1e10={digits}|num_digits={len(str(abs(num)))}|den_digits={len(str(den))}')
if not ok:
    print('LOWER65|REJECT|reason=nonreal_or_nonpositive')
    sys.exit(1)
if num * td > tn * den:
    print(f'LOWER65|PASS|R>{tn}/{td}|C_h_coulomb_lower_bound')
    sys.exit(0)
print(f'LOWER65|REJECT|R<={tn}/{td}')
sys.exit(1)
