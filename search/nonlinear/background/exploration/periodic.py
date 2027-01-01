#!/usr/bin/env python3
"""Floating point, a test and not evidence: the linear response on a periodic lattice, by unrelated code, compared with the tables of Draft 8.
For each kind: sum over the coarse squares of |sum of the nine corner curls| (GROUP), the same with the defect itself (DEFECT), the sum of all curls.
usage: python3 -B periodic.py TABLES [blocks per direction]"""
import sys
from itertools import product
import numpy as np
LB = int(sys.argv[2]) if len(sys.argv) > 2 else 6
n = 3 * LB
g = np.indices((n,) * 4)
t = g % 3 - 1
PL = [(a, c) for a in range(4) for c in range(a + 1, 4)]
sites = list(product((-1, 0, 1), repeat=4))
links = [(p, a) for p in sites for a in range(4) if p[a] < 1]
G = np.zeros((216, 81))
for i, (p, a) in enumerate(links):
    G[i, sites.index(p)] -= 1
    G[i, sites.index(tuple(p[j] + (j == a) for j in range(4)))] += 1
P = np.eye(216) - G @ np.linalg.pinv(G)
IX = np.array([[tuple(np.array(b) * 3 + 1 + np.array(p)) + (a,) for p, a in links] for b in product(range(LB), repeat=4)])
IX = tuple(IX[..., i] for i in range(5))
cross = np.stack([t[a] == 1 for a in range(4)], -1)
B = g // 3
block = np.ravel_multi_index(tuple(B), (LB,) * 4)


def proj(f):
    f = f.copy()
    f[IX] = f[IX] @ P
    for a in range(4):
        m = np.bincount(block.ravel(), (f[..., a] * cross[..., a]).ravel(), LB ** 4) / 27
        f[..., a] -= cross[..., a] * m[block]
    return f


r = lambda f, a, k=1: np.roll(f, -k, axis=a)
curl = lambda b: np.stack([b[..., a] + r(b[..., c], a) - r(b[..., a], c) - b[..., c] for a, c in PL], -1)


def curlT(F):
    o = np.zeros((n,) * 4 + (4,))
    for i, (a, c) in enumerate(PL):
        o[..., a] += F[..., i] - r(F[..., i], c, -1)
        o[..., c] += r(F[..., i], a, -1) - F[..., i]
    return o


def solve(e):
    x, q = np.zeros_like(e), proj(e)
    p, rr = q, (q * q).sum()
    stop = 1e-24 * rr
    while rr > stop:
        h = proj(curlT(curl(p)))
        al = rr / (p * h).sum()
        x, q = x + al * p, q - al * h
        new = (q * q).sum()
        p, rr = q + new / rr * p, new
    return x


tables, now = {}, None
for line in open(sys.argv[1]):
    w = line.split()
    if w[0] == "NAME":
        now = tables[w[1]] = {}
    elif w[0] in ("GROUP", "DEFECT", "CURL", "LINKS"):
        now[w[0]] = sum(map(int, w[1:])) / 2 ** 32
for name, T in tables.items():
    k = int(name[1])
    o = [1, 1, 1, 1]
    o[0] += name[0] in "cfk"
    o[1] += name[0] == "k"
    for i in range(k):
        o[(1 if name[0] in "ic" else 2) + i] += 1
    e = np.zeros((n,) * 4 + (4,))
    if name[0] in "ic":
        e[tuple(o) + (0,)] = 1
    else:
        F = np.zeros((n,) * 4 + (6,))
        F[tuple(o) + (0,)] = 1
        e = curlT(F)
    w = solve(e)
    F = curl(w)
    grp = dfc = 0
    for i, (a, c) in enumerate(PL):
        m = cross[..., a] & cross[..., c]
        h = np.bincount(block[m], F[..., i][m], LB ** 4)
        grp += abs(h).sum()
        if i == 0 and name[0] == "k":
            h[block[tuple(o)]] -= 1
        dfc += abs(h).sum()
    print("%s: GROUP %.4f table %.4f; all curls %.3f table %.3f; links %.3f table %.3f%s" % (name, grp, T["GROUP"], abs(F).sum(), T["CURL"], abs(w).sum(), T["LINKS"], "; DEFECT %.4f table %.4f" % (dfc, T["DEFECT"]) if name[0] == "k" else ""), flush=True)
