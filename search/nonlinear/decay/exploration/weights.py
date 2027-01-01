#!/usr/bin/env python3
"""Floating point, a test and not evidence: the linear problem of Draft 9, section 4, one component.
Smallest eigenvalue of  (e^phi eta, curl^T curl e^(-phi) eta)  on fields without divergence inside the blocks and with sum 0 on every face, for weights phi = mu * (distance from one block) and phi = mu * (x1 + x2 + x3 + x4) between two walls.
The proof gives at least 0.126 at mu = 1/25 (at the walls of K), and uses 0.1.
usage: python3 weights.py [blocks per direction]"""
import sys
from itertools import product
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh
LB = int(sys.argv[1]) if len(sys.argv) > 1 else 3
n = 3 * LB
idx = lambda p, a: ((p[0] % n * n + p[1] % n) * n * n + (p[2] % n) * n + p[3] % n) * 4 + a
go = lambda p, a, k=1: tuple(p[j] + (k if j == a else 0) for j in range(4))
st = list(product((-1, 0, 1), repeat=4))
links = [(p, a) for p in st for a in range(4) if p[a] < 1]
G = np.zeros((216, 81))
for i, (p, a) in enumerate(links):
    G[i, st.index(p)] -= 1
    G[i, st.index(go(p, a))] += 1
Z = np.linalg.svd(G)[0][:, 80:]
H = np.linalg.svd(np.ones((1, 27)))[2][1:].T
R, C, V, place = [], [], [], []
col = 0
for b in product(range(LB), repeat=4):
    c = tuple(3 * t + 1 for t in b)
    rows = [idx(tuple(c[j] + p[j] for j in range(4)), a) for p, a in links]
    R += list(np.repeat(rows, 136)); C += list(np.tile(np.arange(136), 216) + col); V += list(Z.ravel()); col += 136
    place += [tuple(map(float, b))] * 136
    for a in range(4):
        rows = []
        for t in product((-1, 0, 1), repeat=3):
            q = list(t)
            q.insert(a, 1)
            rows.append(idx(tuple(c[j] + q[j] for j in range(4)), a))
        R += list(np.repeat(rows, 26)); C += list(np.tile(np.arange(26), 27) + col); V += list(H.ravel()); col += 26
        place += [tuple(b[j] + (.5 if j == a else 0) for j in range(4))] * 26
Q = sp.csr_matrix((V, (R, C)), shape=(4 * n ** 4, col))
r_, c_, v_ = [], [], []
m = 0
for p in product(range(n), repeat=4):
    for a in range(4):
        for b in range(a + 1, 4):
            for e, s in ((idx(p, a), 1), (idx(go(p, a), b), 1), (idx(go(p, b), a), -1), (idx(p, b), -1)):
                r_.append(m); c_.append(e); v_.append(s)
            m += 1
D = sp.csr_matrix((v_, (r_, c_)), shape=(m, 4 * n ** 4)) @ Q
A = (D.T @ D).tocsr()
pos = np.array(place)
one = np.minimum(pos, LB - pos).sum(1)                                # distance from the block 0 on the torus
two = np.minimum(pos, LB - pos)[:, 0]
print("unknowns", col)
for mu in (0, 1 / 25, .1, .2, .4, .7, 1.):
    out = []
    for d in (one, two):
        e = sp.diags(np.exp(mu * d))
        f = sp.diags(np.exp(-mu * d))
        B = e @ A @ f
        out.append(eigsh((B + B.T) / 2, k=1, which="SA", tol=1e-5)[0][0])
    print("mu %.3f: smallest eigenvalue %.4f (distance from a block) %.4f (one axis)" % (mu, out[0], out[1]), flush=True)
