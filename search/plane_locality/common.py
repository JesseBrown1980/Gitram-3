"""Shared loading for the plane-locality search (untrusted floating point)."""
import itertools, numpy as np
TAN = [(5404, 3839), (-6785, 3664), (-1123, 1805), (494, 1405)]
KQ = np.array([2 * np.arctan2(a, b) for a, b in TAN])
PLANES = [(a, b) for a in range(4) for b in range(a + 1, 4)]
herm = lambda A: (A + A.conj().T) / 2
def load(path='stencils.npz'):
    s = np.load(path); sc = 729 / 1e12
    return s['OFFS'].astype(float), s['H'].astype(float) * sc, s['OM'].astype(float) * sc
def grid(G):
    vals = [[KQ[j] + 2 * np.pi * t / G for t in range(G)] for j in range(4)]
    K = list(itertools.product(range(G), repeat=4)); Q = [(p, a, b) for p in range(6) for a in range(G) for b in range(G)]
    kv = lambda t: np.array([vals[j][t[j]] for j in range(4)])
    over = [[i for i, t in enumerate(K) if (t[PLANES[q[0]][0]], t[PLANES[q[0]][1]]) == (q[1], q[2])] for q in Q]
    def qk(q):
        m, n = PLANES[q[0]]; k = KQ.copy(); k[m] = vals[m][q[1]]; k[n] = vals[n][q[2]]; return k
    return K, Q, kv, over, qk
def Hof(k, OFFS, H): return herm(np.tensordot(np.exp(1j * (OFFS @ k)), H, 1))
def Mof(k, p, OFFS, OM): return herm(-0.5j * np.tensordot(np.exp(1j * (OFFS @ k)), OM[p], 1))
