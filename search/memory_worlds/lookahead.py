#!/usr/bin/env python3
"""A local agent sees a window of the ring in one frame and guesses its middle point k frames later.  Exact integers.
score = (share of right guesses - 1/2) * 2 for the best possible rule: 1 = always right, 0 = a coin.  Two kinds, no point is preferred."""
import hashlib, sys
sys.dont_write_bytecode = True
sys.path.insert(0, __file__.rsplit('/', 1)[0] if '/' in __file__ else '.')
from memory_worlds import World, dec, fade
rows = []
for L, W in ((9, (3, 2)), (9, (2, 1)), (9, (12, 5)), (9, (4, 1))):
    w = World(L, W, 'all', 60); fd = fade(w); mid = L//2
    for r in (0, 1, L):
        seen = [i for i in range(L) if abs(i-mid) <= r]; out = []
        for k in (1, 3, 9, 27):
            b = [f if w.dig[s][mid] else 0 for s, f in enumerate(w.fut)]; c = list(w.fut)
            for _ in range(k): b, c = w.bw(b), w.bw(c)
            t = {}
            for s in range(w.n):
                key = tuple(w.dig[s][i] for i in seen); x = t.setdefault(key, [0, 0]); one = w.past[s]*b[s]; x[1] += one; x[0] += w.past[s]*c[s]-one
            tot = sum(x[0]+x[1] for x in t.values()); out.append(dec(2*sum(max(x) for x in t.values())-tot, tot, 6))
        line = f"L={L} weights={W[0]}:{W[1]} agent_sees={len(seen)} score_at_1,3,9,27_frames={','.join(out)} world_fade={dec(fd, 10**6, 4)}"
        rows.append(line); print(line, flush=True)
leaf = [hashlib.sha256(x.encode()).digest() for x in rows]
while len(leaf) > 1:
    leaf = [hashlib.sha256(b''.join(leaf[i:i+3])).digest() for i in range(0, len(leaf), 3)]
print('GLOBAL HASH (tree of threes over all lines)', leaf[0].hex())
