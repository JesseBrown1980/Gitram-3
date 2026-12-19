"""Review 65b: exact (integer/rational) Dirichlet-at-centre block Laplacian for the inner links of one block.
Integer-only: Fraction-free Bareiss determinant and exact inverse via Python integers (no floating point)."""
import os, sys
os.environ['YM_MC'] = '3'
sys.path.insert(0, '/home/claude/r52/struct')
import bgH as b
from math import gcd
blk0 = [int(s) for s in range(b.NS) if b.BLOCK_OF_SITE[s] == 0]
idx = {s: i for i, s in enumerate(blk0)}
centre = [s for s in blk0 if not any(b.LOC_OF_SITE[s])][0]
inner = [l for l in range(b.NLK) if b.LINK_BLOCK[l] == 0 and b.KIND[l] != 2]
def head(l): return int(b.sidx(b.SITES[l // 4] + b.unit(l % 4)))
keep = [s for s in blk0 if s != centre]; kid = {s: i for i, s in enumerate(keep)}
n = len(keep)
L = [[0] * n for _ in range(n)]
for l in inner:
    t, h = l // 4, head(l)
    for u in (t, h):
        if u in kid: L[kid[u]][kid[u]] += 1
    if t in kid and h in kid:
        L[kid[t]][kid[h]] -= 1; L[kid[h]][kid[t]] -= 1
# exact inverse by Gauss-Jordan over the rationals with a common denominator (integers only)
A = [row[:] + [1 if i == j else 0 for j in range(n)] for i, row in enumerate(L)]
den = [1] * n
from fractions import Fraction as F
M = [[F(x) for x in row] for row in A]
for c in range(n):
    p = next(r for r in range(c, n) if M[r][c] != 0); M[c], M[p] = M[p], M[c]
    pv = M[c][c]; M[c] = [x / pv for x in M[c]]
    for r in range(n):
        if r != c and M[r][c] != 0:
            f = M[r][c]; M[r] = [x - f * y for x, y in zip(M[r], M[c])]
Inv = [row[n:] for row in M]
lcm = 1
for row in Inv:
    for x in row: lcm = lcm * x.denominator // gcd(lcm, x.denominator)
print('inner links', len(inner), ' sites', len(blk0), ' Laplacian size', n)
print('common denominator of Lap^-1:', lcm, ' factorisation:', end=' ')
m, f, out = lcm, 2, []
while f * f <= m:
    while m % f == 0: out.append(f); m //= f
    f += 1
if m > 1: out.append(m)
from collections import Counter
print(dict(Counter(out)))
print('largest |numerator| at that scale:', max(abs(int(x * lcm)) for row in Inv for x in row))
