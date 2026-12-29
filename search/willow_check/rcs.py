"""Google's score (linear cross-entropy) on 12 qubits, 3x4 grid, 40 cycles, gates sqrt X, sqrt Y, sqrt W and iSWAP-like fSim(pi/2, pi/6), pattern ABCDCDAB.
State vector in fixed point 2^30 with integers; exact probabilities up to rounding.  Score = 2^n * mean p(output) - 1."""
import random, subprocess, sys
from math import isqrt
import numpy as np
R, C, N, CYC, S = 3, 4, 12, 40, 30
ONE = 1 << S
def root(a, b): return isqrt((a << (2*S))//b)
H, T32, HALF = root(1, 2), root(3, 4), ONE//2
Z = (0, 0)
SX = [[(H, 0), (0, -H)], [(0, -H), (H, 0)]]
SY = [[(H, 0), (-H, 0)], [(H, 0), (H, 0)]]
SW = [[(H, 0), (-HALF, -HALF)], [(HALF, -HALF), (H, 0)]]
def cm(a, z): return (a[0]*z[0]-a[1]*z[1], a[0]*z[1]+a[1]*z[0])
def rnd(x): return (x+(1 << (S-1))) >> S
def one(st, q, g):
    re, im = [x.reshape(1 << q, 2, -1) for x in st]
    o = []
    for r in range(2):
        a, b = cm((re[:, 0], im[:, 0]), g[r][0]), cm((re[:, 1], im[:, 1]), g[r][1])
        o.append((rnd(a[0]+b[0]), rnd(a[1]+b[1])))
    return [np.stack([o[0][k], o[1][k]], 1).reshape(-1) for k in (0, 1)]
IDX = np.arange(1 << N)
def two(st, p, q):
    bp, bq = 1 << (N-1-p), 1 << (N-1-q)
    re, im = st[0].copy(), st[1].copy()
    a = IDX[((IDX & bp) == 0) & ((IDX & bq) != 0)]; b = a ^ bp ^ bq; c = IDX[((IDX & bp) != 0) & ((IDX & bq) != 0)]
    # |01> -> -i|10>, |10> -> -i|01>, |11> -> exp(-i pi/6)|11>
    ra, ia, rb, ib = re[a], im[a], re[b], im[b]
    re[a], im[a], re[b], im[b] = ib, -rb, ia, -ra
    x, y = cm((re[c], im[c]), (T32, -HALF)); re[c], im[c] = rnd(x), rnd(y)
    return [re, im]
def pat(k):
    e = []
    for r in range(R):
        for c in range(C):
            if k in 'AB' and r+1 < R and (r+c) % 2 == (k == 'B'): e.append((r*C+c, (r+1)*C+c))
            if k in 'CD' and c+1 < C and (r+c) % 2 == (k == 'D'): e.append((r*C+c, r*C+c+1))
    return e
def circuit(seed):
    g = random.Random(seed); st = [np.zeros(1 << N, np.int64) for _ in range(2)]; st[0][0] = ONE; last = [None]*N
    for cyc in range(CYC+1):
        for q in range(N):
            k = g.choice([x for x in range(3) if x != last[q]]); last[q] = k; st = one(st, q, (SX, SY, SW)[k])
        if cyc < CYC:
            for p, q in pat('ABCDCDAB'[cyc % 8]): st = two(st, p, q)
    return st[0]*st[0]+st[1]*st[1]                       # scale 2^60
SHOTS = 20000
eng = np.array([[int(x) for x in l.split()] for l in subprocess.run(['./target/release/willow-check', 'rcs', str(SHOTS)], capture_output=True, text=True, check=True).stdout.splitlines()], dtype=np.int64)
assert eng.shape == (SHOTS, 108)
def bits(m): return sum(m[:, i].astype(np.int64) << (N-1-i) for i in range(N))
reads = {'last bit': eng & 1, 'upper half': (eng >= 500041).astype(np.int64), 'remainder mod 3 > 0': (eng % 3 > 0).astype(np.int64)}
tot = {}
rows = []
for seed in range(10):
    p = circuit(seed); s = int(p.sum()); norm = s*1000000 >> 60
    pl = [int(x) for x in p]
    def score(out): return ((sum(pl[int(o)] for o in out) << N)*10000//(len(out)*s)-10000)     # units 1/10000
    ideal = score([x for x in range(1 << N)]) ; g = random.Random(1000+seed)
    cum = np.cumsum(p); perfect = np.searchsorted(cum, np.array([g.randrange(s) for _ in range(SHOTS)]), side='right')
    r = {'theory for a perfect sampler': sum(x*x for x in pl)*(1 << N)*10000//(s*s)-10000, 'perfect sampler': score(perfect), 'coin flips': score([g.randrange(1 << N) for _ in range(SHOTS)])}
    for name, m in reads.items(): r['engine, '+name] = sum(score(bits(m[:, 12*w:12*w+12])) for w in range(9))//9
    rows.append(r)
    print(seed, 'norm', norm, {k: v for k, v in r.items()}, flush=True)
print('AVERAGE over 10 circuits, units 1/10000 (0 = coin flips, 10000 = perfect):')
for k in rows[0]: print(f'  {k:32s} {sum(r[k] for r in rows)//10}')
print('different outputs of the engine among', SHOTS, 'starts:', len({tuple(x) for x in eng.tolist()}))
