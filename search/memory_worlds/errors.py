#!/usr/bin/env python3
"""One frame has an error: n neighbouring points of a calm ring are flipped.  For how many frames can the point in its middle, and the point
opposite to it, tell the difference by at least 1 in 100 (and 1 in 1000)?  Exact integers, L = 12, two kinds."""
import sys
sys.dont_write_bytecode = True
sys.path.insert(0, __file__.rsplit('/', 1)[0] if '/' in __file__ else '.')
from memory_worlds import World
L, T = 12, 160
for W in ((2, 1), (12, 5), (3, 1), (4, 1)):
    w = World(L, W, 'third', 25); near, far = 2, 8
    starts = {n: sum(1 << i for i in range(near-(n-1)//2, near-(n-1)//2+n)) if n < 6 else sum(1 << (i % L) for i in range(near-2, near+4)) for n in (1, 2, 3, 4, 5, 6)}
    b = {p: [f if w.dig[s][p] else 0 for s, f in enumerate(w.fut)] for p in (near, far)}; c = list(w.fut)
    last = {(n, p, q): 0 for n in starts for p in (near, far) for q in (100, 1000)}
    for k in range(1, T+1):
        c = w.bw(c); b = {p: w.bw(v) for p, v in b.items()}
        for n, s in starts.items():
            for p in b:
                x = b[p][s]*c[0]-b[p][0]*c[s]; d = c[s]*c[0]
                for q in (100, 1000):
                    if abs(x)*q >= d: last[n, p, q] = k
        if k % 20 == 0:
            g = min(v.bit_length() for v in c)-1500
            if g > 0: c = [v >> g for v in c]; b = {p: [x >> g for x in v] for p, v in b.items()}
    for q in (100, 1000):
        print(f"weights {W[0]}:{W[1]} seen at 1 in {q}: frames for errors of size 1..6: middle", [last[n, near, q] for n in starts], "opposite side", [last[n, far, q] for n in starts], flush=True)
