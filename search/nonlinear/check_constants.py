"""Exact check of the constants in DRAFT.md (integers and fractions only).  usage: python3 -B check_constants.py"""
from fractions import Fraction as F
from itertools import product
from math import isqrt

up = lambda x, k=6: F(isqrt(int(x*10**(2*k)))+1, 10**k)       # upper bound of a square root
delta, X = F(1, 36), F(1, 1000)
kappa = 1/(F(7, 8)-11*X)                                       # inverse of A in the ball
assert 1+11*kappa <= 14
assert 1+kappa**2*(1+F(75, 64)) <= 4                           # |a'|^2 <= 4 |w|_8^2
theta = delta+4*X
mu = kappa*27*6*theta; assert mu <= 6
dmu = kappa*(27*6*4+6*11); assert dmu <= 830
occ = 11*F(1992, 1944)                                         # sum over the faces of the mean of (sum |a'|)^2
da = kappa*11*up(F(76))                                        # |d a'| <= da X |a'|
T = dict(T1=F(96), T2=dmu*occ, T3=6*11*occ, T4=2*(24*da+6*kappa*11*F(76, 27)))
total = sum(T.values()); assert total <= 16000
for k, v in T.items(): print(k, '<=', int(v)+1)
print('sum <=', int(total)+1, '<= 16000')
floor = F(1, 10)*F(1, 200)
eps = floor/2/(16000*4*14)
print('radius: any eps <=', eps, '; the note takes 1/4000000000:', F(1, 4*10**9) <= eps)

# lattice counts used in the text, side 9 torus, direction 0, block centres at multiples of 3
def shortest(z):
    """all monotone paths from 0 to z as lists of steps"""
    z = list(z)
    if not any(z): return [[]]
    out = []
    for i, c in enumerate(z):
        if c:
            s = 1 if c > 0 else -1; y = z[:]; y[i] -= s
            out += [[(i, s)]+p for p in shortest(y)]
    return out
occurrence, longest, crossings = {}, 0, set()
for z in product((-1, 0, 1), repeat=4):
    P = shortest(z); w = F(1, 81*len(P))
    longest = max(longest, 2*sum(map(abs, z))+3)
    for p in P:
        x = (0, 0, 0, 0)
        for i, s in p:
            y = tuple(x[k]+(s if k == i else 0) for k in range(4)); e = (min(x, y), i); x = y
            occurrence[e] = occurrence.get(e, 0)+w                       # connector at the start; the one at the end is its translate
    for m in range(3):
        e = (tuple(z[k]+(m if k == 0 else 0) for k in range(4)), 0); occurrence[e] = occurrence.get(e, 0)+F(1, 81)
    crossings.add(sum((z[0]+m) % 3 == 1 for m in range(3)))
print('longest path', longest, '; crossing links per path', crossings)
assert longest == 11 and crossings == {1}
