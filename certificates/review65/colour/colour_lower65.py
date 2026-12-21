"""Review 65f checker: exact independent-colour lower bound on C_h in the block-local Coulomb slice (Python integers).
numpy is used only to load the integer symbol; every value is converted to a Python int before any arithmetic.
At k* = (0, 0, 0, pi): H = sum_d (-1)^{d_3} H0X[d] (real symmetric), O_p = sum_d (-1)^{d_3} OM[p, d] (real skew).
Witness: six rational unit colour vectors f_p = (x, y, z)/q and three integer columns z_1, z_2, z_3 of length 240.
    R = sum_p sum_{(c,i,j) in (1,2,3),(2,3,1),(3,1,2)} f_p^c z_i^T O_p z_j / (DIV * sum_i z_i^T H z_i)
is a Rayleigh quotient of the charged operator sum_p (f_p . J) (x) (-i O_p / (2 DIV)) against I_3 (x) H, so C_h >= R
for that form (C_h is the supremum over momenta, colour vectors and vectors).
Usage: colour_lower65.py SYMBOL.npz WITNESS THRESHOLD_NUM THRESHOLD_DEN
Exit 0 and 'PASS' iff R > THRESHOLD_NUM/THRESHOLD_DEN exactly. Controls: the same check at a threshold above R fails, and
flipping one colour vector (f_1 -> -f_1) lowers R."""
import sys
import numpy as np

npz, wit, tn, td = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
lines = open(wit).read().split('\n')
head = dict(kv.split('=') for kv in lines[0].split('|')[1:] if '=' in kv)
KEY, DIV = head['key'], int(head['div'])
assert head['momentum'] == '0,0,0,pi'
F = [tuple(int(t) for t in lines[1 + p].split()) for p in range(6)]
Z = [[int(t) for t in lines[7 + c].split()] for c in range(3)]
assert all(len(col) == 240 for col in Z)
for x, y, z, q in F: assert q > 0 and x * x + y * y + z * z == q * q, 'colour vector not exactly unit'
d = np.load(npz)
offs = [tuple(int(t) for t in o) for o in d['offs']]
assert len(offs) == 33 and d['H0X'].dtype.kind == 'i' and d[KEY].dtype.kind == 'i'
sgn = [1 if o[3] % 2 == 0 else -1 for o in offs]
def red(A):   # sum_d sign_d A[d] as a 240 x 240 list of Python ints
    M = [[0] * 240 for _ in range(240)]
    for i in range(33):
        Ai = A[i].tolist()
        for r in range(240):
            row, src, s = M[r], Ai[r], sgn[i]
            for c in range(240):
                if src[c]: row[c] += s * src[c]
    return M
H = red(d['H0X']); O = [red(d[KEY][p]) for p in range(6)]
assert all(H[i][j] == H[j][i] for i in range(240) for j in range(240)), 'H not symmetric'
assert all(O[p][i][j] == -O[p][j][i] for p in range(6) for i in range(240) for j in range(240)), 'O_p not skew'
def mv(M, v): return [sum(a * b for a, b in zip(row, v)) for row in M]
def dot(u, v): return sum(a * b for a, b in zip(u, v))
def exact_R(F):
    L = 1
    for *_, q in F: L *= q
    num = 0
    for p in range(6):
        fx, fy, fz, q = F[p]
        Oz = [mv(O[p], Z[j]) for j in range(3)]
        num += (fx * dot(Z[1], Oz[2]) + fy * dot(Z[2], Oz[0]) + fz * dot(Z[0], Oz[1])) * (L // q)
    den = DIV * L * sum(dot(Z[i], mv(H, Z[i])) for i in range(3))
    return num, den
num, den = exact_R(F)
assert den > 0
if num < 0: num = -num          # f -> -f for all six planes flips the sign; both are admissible colour fields
ok = num * td > tn * den
above = (num * 10 ** 7 // den + 1, 10 ** 7)        # control threshold just above R
ctrl1 = not (num * above[1] > above[0] * den)
F2 = [tuple(-t for t in F[0][:3]) + (F[0][3],)] + F[1:]
n2, d2 = exact_R(F2)
ctrl2 = abs(n2) * den < num * d2
print('COLOUR_LOWER|key=%s|div=%d|momentum=0,0,0,pi|R_floor_1e10=%d|num_digits=%d|den_digits=%d|threshold=%d/%d|%s'
      '|control_threshold_above_R=%s|control_flip_f1_lowers_R=%s|json=0'
      % (KEY, DIV, num * 10 ** 10 // den, len(str(num)), len(str(den)), tn, td, 'PASS' if ok else 'FAIL',
         'REJECTED' if ctrl1 else 'ACCEPTED', 'YES' if ctrl2 else 'NO'))
sys.exit(0 if ok and ctrl1 and ctrl2 else 1)
