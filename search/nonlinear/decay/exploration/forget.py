#!/usr/bin/env python3
"""Floating point, a test and not evidence: how fast the small-field measure of Draft 9 forgets its boundary, in the Gaussian approximation (flat lattice, no walls).
One component, torus with LB blocks along axis 0 and 3 along the others.  All groups of the blocks with x0 = 0 are frozen at a given value (random, or the worst direction for the answer); the mean of the other links follows from the linear problem.
Printed: largest mean of a link at the distance d, divided by the largest frozen link.  The proof gives a factor e^(-1/25) = 0.961 per block.
usage: python3 forget.py [blocks along axis 0]"""
import sys
from itertools import product
import numpy as np
L0 = int(sys.argv[1]) if len(sys.argv) > 1 else 8
SH = (L0, 3, 3, 3)
n = tuple(3 * l for l in SH)
g = np.indices(n)
t = g % 3 - 1
B = g // 3
PL = [(a, c) for a in range(4) for c in range(a + 1, 4)]
sites = list(product((-1, 0, 1), repeat=4))
links = [(p, a) for p in sites for a in range(4) if p[a] < 1]
G = np.zeros((216, 81))
for i, (p, a) in enumerate(links):
    G[i, sites.index(p)] -= 1
    G[i, sites.index(tuple(p[j] + (j == a) for j in range(4)))] += 1
P = np.eye(216) - G @ np.linalg.pinv(G)
IX = np.array([[tuple(np.array(b) * 3 + 1 + np.array(p)) + (a,) for p, a in links] for b in product(*map(range, SH))])
IX = tuple(IX[..., i] for i in range(5))
cross = np.stack([t[a] == 1 for a in range(4)], -1)
block = np.ravel_multi_index(tuple(B), SH)
r = lambda f, a, k=1: np.roll(f, -k, axis=a)


def proj(f):
    f = f.copy()
    f[IX] = f[IX] @ P
    for a in range(4):
        m = np.bincount(block.ravel(), (f[..., a] * cross[..., a]).ravel(), np.prod(SH)) / 27
        f[..., a] -= cross[..., a] * m[block]
    return f


def H(b):
    o = np.zeros_like(b)
    for a, c in PL:
        F = b[..., a] + r(b[..., c], a) - r(b[..., a], c) - b[..., c]
        o[..., a] += F - r(F, c, -1)
        o[..., c] += r(F, a, -1) - F
    return o


frozen = np.stack([(B[0] == 0)] * 4, -1)
inner = ~frozen & ~np.stack([(B[0] == L0 - 1) & (a == 0) & cross[..., 0] for a in range(4)], -1)
rng = np.random.default_rng(3)
xi = proj(rng.normal(size=n + (4,)))
xi = np.where(inner, 0, xi)
xi /= abs(xi).max()
e = -proj(np.where(inner, H(xi), 0))
e = np.where(inner, e, 0)
x, q = np.zeros_like(e), e
p, rr = q, (q * q).sum()
for it in range(400):
    h = np.where(inner, proj(H(p)), 0)
    al = rr / (p * h).sum()
    x, q = x + al * p, q - al * h
    new = (q * q).sum()
    if new < 1e-26 * (e * e).sum():
        break
    p, rr = q + new / rr * p, new
dist = np.minimum(B[0], L0 - B[0])
top = [abs(x[dist == d]).max() for d in range(1, L0 // 2 + 1)]
print("distance in blocks:", " ".join("%8d" % d for d in range(1, L0 // 2 + 1)))
print("largest mean      :", " ".join("%.1e" % v for v in top))
print("factor per block  :", " ".join("%8.3f" % (b / a) for a, b in zip(top, top[1:])))
