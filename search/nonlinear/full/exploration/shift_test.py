#!/usr/bin/env python3
"""Floating point, a test and not evidence: formula (1) of Draft 7 and the density of a block.
The shift s_f and its first two derivatives when each group is scaled at its own speed, for random fields and for fields built to make the shift large, compared with the bounds; the change of the log density of a block per unit of the weight.
usage: python3 -B shift_test.py"""
import sys
import numpy as np
sys.argv = ["x", "3"]
from repair_test import *
worst = [0, 0]
for trial in range(8):
    C = coarse(1e-9)
    v = np.zeros((LB,) * 4 + (4, 3))
    b = rng.normal(size=(n,) * 4 + (4, 3))
    if trial % 2:                                                     # two colours, smooth: commutators of one sign
        for j in range(4):
            b[..., j, 0] = np.cos(2 * np.pi * g[(j + 1) % 4] / n + j)
            b[..., j, 1] = np.sin(2 * np.pi * g[(j + 1) % 4] / n + j)
            b[..., j, 2] = 0
    b = into_slice(b)
    inner = np.linalg.norm(np.where(cross[..., None], 0, b), axis=-1).max()
    outer = np.linalg.norm(np.where(cross[..., None], b, 0), axis=-1).max()
    b = np.where(cross[..., None], b * .0022 / outer, b * .00053 / inner)
    ub, uf = rng.uniform(0, 1, (LB,) * 4), rng.uniform(0, 1, (LB,) * 4 + (4,))
    if trial < 4:
        ub, uf = np.ones_like(ub), np.ones_like(uf)
    h = .05
    f = lambda t: shift(scale(b, t * ub, t * uf), v, C)
    s0, sp, sm = f(.3), f(.3 + h), f(.3 - h)
    K = .0022 + .0001 + 10 * .00053
    first, second = np.linalg.norm(sp - sm, axis=-1).max() / (2 * h), np.linalg.norm(sp + sm - 2 * s0, axis=-1).max() / h ** 2
    e1, e2 = K / (1 - K) * K, K * K / (1 - K)
    worst = [max(worst[0], first / e1), max(worst[1], second / e2)]
    print("trial %d: |s| %.1e (allowed %.1e), |s'| %.1e (%.1e), |s''| %.1e (%.1e)" % (trial, np.linalg.norm(f(0), axis=-1).max(), .56 * K * K, first, e1, second, e2))
print("largest share of the bounds: first %.3f, second %.3f" % tuple(worst))
# density of a block: log|det| of (eta, slice part) -> links, along b -> (1-u) b
E_ = np.zeros((3, 3, 3)); E_[0, 1, 2] = E_[1, 2, 0] = E_[2, 0, 1] = 1; E_[0, 2, 1] = E_[2, 1, 0] = E_[1, 0, 2] = -1
ad = lambda w: 2 * np.einsum('ijk,j->ik', E_, w)                       # ad(w) y = 2 w x y
from scipy.linalg import expm
keep = [i for i, p in enumerate(sites) if p != (0, 0, 0, 0)]
basis = np.linalg.svd(P)[0][:, :136]


def logdet(b):
    M = np.zeros((648, 648))
    for i, (p, a) in enumerate(links):
        q = tuple(p[j] + (j == a) for j in range(4))
        A = ad(b[i])
        R = expm(A)
        J = np.eye(3) + A / 2 + A @ A / 6 + A @ A @ A / 24
        for s_, mat in ((p, -np.eye(3)), (q, R)):
            if sites.index(s_) in keep:
                c = keep.index(sites.index(s_)) * 3
                M[3 * i:3 * i + 3, c:c + 3] += mat
        for k in range(136):
            M[3 * i:3 * i + 3, 240 + 3 * k:243 + 3 * k] = J * basis[i, k]
    return np.linalg.slogdet(M)[1]


for trial in range(4):
    b = P @ rng.normal(size=(216, 3))
    b *= .00054 / np.linalg.norm(b, axis=-1).max()
    print("density: change of the logarithm per unit of the weight %.1e (allowed 13); at 0: %.4f, a positive number" % (abs(logdet(b) - logdet(.9 * b)) / .1, logdet(0 * b)))
