"""Review 65f (search, untrusted): independent-colour witness at k* = (0, 0, 0, pi) in the block-local Coulomb slice.
At k* every phase is +-1, so H = sum_d (-1)^{d_3} H0X[d] is real symmetric and O_p = sum_d (-1)^{d_3} OM[p, d] real skew.
For rational unit colours f_p and a real 240 x 3 integer matrix Z:
    R = sum_p sum_{(c,i,j) cyclic} f_p^c z_i^T O_p z_j / (DIV * sum_i z_i^T H z_i)
is a Rayleigh quotient of sum_p (f_p . J) (x) (-i O_p / (2 DIV)) against I_3 (x) H, hence a lower bound on C_h of that form.
Search: integer fixed-point power iteration (untrusted). Output: a witness file for colour_lower65.py.
Usage: colour_witness65.py SYMBOL.npz KEY DIV COLOURS OUT [ITERS]
COLOURS: 'audit6' (the six rational vectors of the outside audit) or a file of six fixed-point vectors (scale 2^30)."""
import sys
import numpy as np
from math import isqrt

npz, KEY, DIV, COL, OUT = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4], sys.argv[5]
ITERS = int(sys.argv[6]) if len(sys.argv) > 6 else 150
d = np.load(npz)
offs = [tuple(int(t) for t in o) for o in d['offs']]
H = sum(((-1) ** (o[3] % 2)) * d['H0X'][i].astype(object) for i, o in enumerate(offs))
O = [sum(((-1) ** (o[3] % 2)) * d[KEY][p, i].astype(object) for i, o in enumerate(offs)) for p in range(6)]

def audit6():
    dd, g, h = 1010, 13860, 33461
    a, b, den1 = dd * dd - 2, 2 * dd, dd * dd + 2
    t, u, den2 = h * h - g * g, 2 * g * h, h * h + g * g
    return [(a, b, b, den1), (b, a, -b, den1), (t, u, 0, den2), (b, -b, a, den1), (t, 0, u, den2), (0, t, -u, den2)]

def rational_unit(f, S30=1 << 30):
    x, y, z = f; sgn = 1
    if z < 0: x, y, z, sgn = -x, -y, -z, -1
    D = 1 << 16
    X = (x * D) // (S30 + z); Y = (y * D) // (S30 + z)
    num = (2 * X * D, 2 * Y * D, D * D - X * X - Y * Y); den = D * D + X * X + Y * Y
    return (sgn * num[0], sgn * num[1], sgn * num[2], den)

if COL == 'audit6':
    F = audit6()
else:
    v = [int(t) for t in open(COL).read().split()]
    F = [rational_unit(v[3 * p:3 * p + 3]) for p in range(6)]
for x, y, z, q in F: assert x * x + y * y + z * z == q * q

n = 240; S = 1 << 40
Hi = [[int(H[i, j]) for j in range(n)] for i in range(n)]
L = [[0] * n for _ in range(n)]
for j in range(n):
    L[j][j] = isqrt((Hi[j][j] << 40) - sum(L[j][k] * L[j][k] for k in range(j)))
    for i in range(j + 1, n):
        L[i][j] = ((Hi[i][j] << 40) - sum(L[i][k] * L[j][k] for k in range(j))) // L[j][j]
def lsolve(b):
    x = [0] * n
    for i in range(n): x[i] = (b[i] - sum(L[i][k] * x[k] for k in range(i))) // L[i][i]
    return x
def ltsolve(b):
    x = [0] * n
    for i in range(n - 1, -1, -1): x[i] = (b[i] - sum(L[k][i] * x[k] for k in range(i + 1, n))) // L[i][i]
    return x
ROUNDS = int(sys.argv[7]) if len(sys.argv) > 7 else 1
def unit30(v):
    nn = isqrt(sum(x * x for x in v)) or 1
    return [x * (1 << 30) // nn for x in v]
Ol = [[[int(O[p][i, j]) for j in range(n)] for i in range(n)] for p in range(6)]
seed = 12345; y = []
for _ in range(3 * n):
    seed = (seed * 6364136223846793005 + 1442695040888963407) % (1 << 64); y.append((seed >> 20) - (1 << 43))
for rnd in range(ROUNDS):
  Fq = [(fx * S // q, fy * S // q, fz * S // q) for fx, fy, fz, q in F]
  for it in range(ITERS):
      mx = max(abs(v) for v in y); sh = mx.bit_length() - 60
      y = [v >> sh for v in y] if sh > 0 else [v << (-sh) for v in y]
      z = [ltsolve(y[c * n:(c + 1) * n]) for c in range(3)]
      w = [[0] * n for _ in range(3)]
      for p in range(6):
          fx, fy, fz = Fq[p]
          Oz = [[sum(Ol[p][i][j] * z[c][j] for j in range(n)) for i in range(n)] for c in range(3)]
          for i in range(n):
              w[0][i] += fz * Oz[1][i] - fy * Oz[2][i]
              w[1][i] += fx * Oz[2][i] - fz * Oz[0][i]
              w[2][i] += fy * Oz[0][i] - fx * Oz[1][i]
      u = []
      for c in range(3): u += lsolve([(v << 40) // (2 * DIV * S) for v in w[c]])
      y = [ui + 6 * yi for ui, yi in zip(u, y)]
      if it % 25 == 0: print('iter', it, flush=True)

  Zr = [ltsolve(y[c * n:(c + 1) * n]) for c in range(3)]
  if rnd < ROUNDS - 1:
      G = []
      for p in range(6):
          Oz = [[sum(Ol[p][i][j] * Zr[c][j] for j in range(n)) for i in range(n)] for c in range(3)]
          g = [sum(a * b for a, b in zip(Zr[1], Oz[2])), sum(a * b for a, b in zip(Zr[2], Oz[0])), sum(a * b for a, b in zip(Zr[0], Oz[1]))]
          mx = max(abs(t) for t in g) or 1; sh2 = max(0, mx.bit_length() - 60)
          G.append(unit30([t >> sh2 for t in g]))
      F = [rational_unit(g) for g in G]
      for x, yy, zz, q in F: assert x * x + yy * yy + zz * zz == q * q
      print('round', rnd, 'colours updated', flush=True)
Z = [ltsolve(y[c * n:(c + 1) * n]) for c in range(3)]
mx = max(abs(v) for col in Z for v in col); sh = max(0, mx.bit_length() - 24)
Z = [[v >> sh for v in col] for col in Z]
with open(OUT, 'w') as f:
    f.write('COLOUR_WITNESS|key=%s|div=%d|momentum=0,0,0,pi|json=0\n' % (KEY, DIV))
    for x, yy, z, q in F: f.write('%d %d %d %d\n' % (x, yy, z, q))
    for col in Z: f.write(' '.join(str(v) for v in col) + '\n')
print('wrote', OUT)
