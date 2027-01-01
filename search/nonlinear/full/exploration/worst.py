#!/usr/bin/env python3
"""Floating point, a test and not evidence: the field for which the repair of Draft 7 saves least, in the linear problem (one component).
Smallest value of (action before - action after) / (sum of u_p times the action of the good squares + action of the bad ones), over all fields in the slice.
The proof gives at least 1/2 - 0.424 = 0.076 for the rate 1/35.
All eigenvalues of a dense problem with 240 unknowns per block: 2 blocks per direction (3840 unknowns) is quick.
usage: python3 worst.py blocks-per-direction rate [rate ...]"""
import sys
from itertools import product
import numpy as np
import scipy.sparse as sp
from scipy.linalg import eigh
LB = int(sys.argv[1])
n = 3 * LB
idx = lambda p, a: ((p[0] % n * n + p[1] % n) * n * n + (p[2] % n) * n + p[3] % n) * 4 + a
go = lambda p, a, k=1: tuple(p[j] + (k if j == a else 0) for j in range(4))
blk = lambda p: tuple((t % n) // 3 for t in p)
st = list(product((-1, 0, 1), repeat=4))
links = [(p, a) for p in st for a in range(4) if p[a] < 1]
G = np.zeros((216, 81))
for i, (p, a) in enumerate(links):
    G[i, st.index(p)] -= 1
    G[i, st.index(go(p, a))] += 1
u, s, _ = np.linalg.svd(G)
Z = u[:, 80:]                                                         # 136 fields without divergence
H = np.linalg.svd(np.ones((1, 27)))[2][1:].T
R, C, V, group = [], [], [], []
col = 0
for b in product(range(LB), repeat=4):
    c = tuple(3 * t + 1 for t in b)
    rows = [idx(tuple(c[j] + p[j] for j in range(4)), a) for p, a in links]
    R += list(np.repeat(rows, 136)); C += list(np.tile(np.arange(136), 216) + col); V += list(Z.ravel()); col += 136
    group += [(b, None)] * 136
    for a in range(4):
        rows = [idx(tuple(c[j] + (1 if j == a else t[k]) for j, k in zip(range(4), [sum(1 for m in range(j) if m != a) if j != a else 0 for j in range(4)])), a) for t in product((-1, 0, 1), repeat=3)]
        R += list(np.repeat(rows, 26)); C += list(np.tile(np.arange(26), 27) + col); V += list(H.ravel()); col += 26
        group += [(b, a)] * 26
Q = sp.csr_matrix((V, (R, C)), shape=(4 * n ** 4, col))
r_, c_, v_, T = [], [], [], []
m = 0
for p in product(range(n), repeat=4):
    for a in range(4):
        for b in range(a + 1, 4):
            for e, sgn in ((idx(p, a), 1), (idx(go(p, a), b), 1), (idx(go(p, b), a), -1), (idx(p, b), -1)):
                r_.append(m); c_.append(e); v_.append(sgn)
            T.append({blk(p), blk(go(p, a)), blk(go(p, b)), blk(go(go(p, a), b))})
            m += 1
D = sp.csr_matrix((v_, (r_, c_)), shape=(m, 4 * n ** 4)) @ Q
dist = lambda b: sum(min(t, LB - t) for t in b)
near = lambda a, b: tuple((b[j] + (j == a)) % LB for j in range(4))
for rate in map(float, sys.argv[2:]):
    w = np.array([np.exp(-rate * (dist(b) if a is None else min(dist(b), dist(near(a, b))))) for b, a in group])
    lo = np.array([min(map(dist, t)) for t in T]); hi = np.array([max(map(dist, t)) for t in T])
    up = np.where(lo == 0, 1, np.exp(-rate * (lo + hi) / 2))
    after = D @ sp.diags(1 - w)
    A = (D.T @ D - after.T @ after).tocsr()
    M = (D.T @ sp.diags(up) @ D).tocsr()
    val = eigh(A.toarray(), M.toarray(), eigvals_only=True)
    print("rate %.4f: saved share between %.4f and %.4f" % (rate, val[0], val[-1]), flush=True)
