"""independent check of the frame-to-frame rule for two plaquettes: all 8^7 link changes of Q8, loops read off the links, no gauge fixing"""
import random, sys
from itertools import product
sys.dont_write_bytecode = True
sys.path.insert(0, '.')
from gauge_memory import Group, World
g = Group('Q8'); m, inv = g.m, g.inv
w = World(g, 2, 5, 2, 2, 0, 1); W = g.weights(5, 2)
r = random.Random(3); f = [r.randrange(1000) for _ in range(w.S)]; Kf = w.kin(f)
conj = [[m[m[h][x]][inv[h]] for x in range(8)] for h in range(8)]
orbit = {}
for i, t in enumerate(w.rep):
    for c in conj: orbit[tuple(c[x] for x in t)] = i
def P(*x):
    y = g.one
    for a in x: y = m[y][a]
    return y
for i in (5, 17, 26):
    # a random gauge copy of the state: links B1 B2 T1 T2 V0 V1 V2, sites b0 b1 b2 t0 t1 t2
    t = w.rep[i]; h = [r.randrange(8) for _ in range(6)]
    e = lambda x, u, y: P(h[x], u, inv[h[y]]); o = g.one
    U = [e(0, o, 1), e(1, o, 2), e(3, t[0], 4), e(4, t[1], 5), e(0, o, 3), e(1, o, 4), e(2, o, 5)]
    tab = {}
    for ch in product(range(8), repeat=7):
        c = 1
        for x in ch: c *= W[x]
        B1, B2, T1, T2, V0, V1, V2 = [m[x][u] for x, u in zip(ch, U)]
        # path along the top against path along the bottom, both from b0
        L1 = P(V0, T1, inv[V1], inv[B1]); L2 = P(B1, V1, T2, inv[V2], inv[B2], inv[B1])
        k = orbit[(L1, L2)]; tab[k] = tab.get(k, 0)+c
    print(i, 'direct == program:', sum(c*f[k] for k, c in tab.items()) == Kf[i], flush=True)
