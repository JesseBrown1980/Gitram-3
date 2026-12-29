#!/usr/bin/env python3
"""Exact memory of a partly hidden frame-by-frame world. Python integers only, no floating point.

World: a ring of L points, each of N kinds (0..N-1), one ring per frame. A step from kind a to kind b,
between neighbours in space or from one frame to the next, has the weight W[(b-a) mod N].
Seen: --see third : every third point in full.   --see us : at every point only "kind 0 or not".
      --see all   : everything (control).
D(m) = the largest total-variation distance between the laws of the next seen frame, over all pairs of
histories that agree in the last m seen frames and differ only in the seen frame before them.
K frames before and K after are summed over. D(m) = 0 means that no memory beyond m frames exists.
"""
import argparse, sys
from multiprocessing import Pool

def dec(num, den, k=9):
    q = num * 10 ** k // den                      # cut downwards
    return f"{q // 10**k}.{q % 10**k:0{k}d}"

class World:
    def __init__(self, L, W, see, K):
        N = len(W); self.L, self.W, self.N, self.n = L, W, N, N ** L
        self.dig = [[(s // N ** i) % N for i in range(L)] for s in range(self.n)]
        self.A = []
        for d in self.dig:
            w = 1
            if L > 1:
                for i in range(L): w *= W[(d[(i + 1) % L] - d[i]) % N]
            self.A.append(w)
        if see == 'third': key = [tuple(d[::3]) for d in self.dig]
        elif see == 'us': key = [tuple(int(x == 0) for x in d) for d in self.dig]
        else: key = [tuple(d) for d in self.dig]
        keys = sorted(set(key)); idx = {k: i for i, k in enumerate(keys)}
        self.lab = [idx[k] for k in key]; self.nv = len(keys)
        self.past, self.fut = list(self.A), [1] * self.n
        for _ in range(K): self.past, self.fut = self.fw(self.past), self.bw(self.fut)
    def step(self, v, W):
        """new[b] = sum over a of v[a] * W[b-a], one point at a time"""
        N, v = self.N, list(v)
        for i in range(self.L):
            b = N ** i
            for s in range(self.n):
                if self.dig[s][i] == 0:
                    x = [v[s + a * b] for a in range(N)]
                    if any(x):
                        for c in range(N): v[s + c * b] = sum(x[a] * W[(c - a) % N] for a in range(N))
        return v
    def fw(self, v): return [a * x for a, x in zip(self.A, self.step(v, self.W))]
    def bw(self, v):
        return self.step([a * x for a, x in zip(self.A, v)], [self.W[-d % self.N] for d in range(self.N)])
    def cut(self, v, a): return [x if l == a else 0 for x, l in zip(v, self.lab)]
    def law(self, w):
        p = [0] * self.nv
        for x, f, l in zip(w, self.fut, self.lab): p[l] += x * f
        return p

def worst(laws):
    best = (0, 1); sums = [sum(p) for p in laws]
    for i in range(len(laws)):
        for j in range(i):
            sp, sq = sums[i], sums[j]
            d = sum(abs(x * sq - y * sp) for x, y in zip(laws[i], laws[j])); e = 2 * sp * sq
            if d * best[1] > best[0] * e: best = (d, e)
    return best

G = {}
def explore(first):
    """all histories v1 = first, v2, ..., vm; one vector for every choice of the older frame v0"""
    w, depth = G['w'], G['depth']; best = [(0, 1)] * (depth + 1)
    def go(vecs, m):
        new = [w.fw(v) for v in vecs]
        b = worst([w.law(x) for x in new])
        if b[0] * best[m][1] > best[m][0] * b[1]: best[m] = b
        if m < depth:
            for a in range(w.nv): go([w.cut(x, a) for x in new], m + 1)
    go([w.cut(x, first) for x in G['start']], 1)
    return best

def root(num, den, r, k=6):
    """largest q with (q/10^k)^r <= num/den, integers only"""
    lo, hi = 0, 10 ** (k + 1)
    while hi - lo > 1:
        q = (lo + hi) // 2
        if q ** r * den <= num * 10 ** (k * r): lo = q
        else: hi = q
    return lo

def fade(w, a=40, b=80):
    """|lambda_1|/lambda_0 of the whole world: growth of the length of the signal "kind 0 against the rest"
    between frames a and b. That signal never mixes with the constant one, because turning all kinds together
    is a symmetry. The length is used, not the signal, since with W[1] != W[2] the eigenvalue can be complex."""
    N = w.N; f = [N - 1 if d[0] == 0 else -1 for d in w.dig]
    o, e = [x * y for x, y in zip(w.past, f)], list(w.past); rec = {}
    for t in range(1, b + 1):
        o, e = w.fw(o), w.fw(e)
        if t in (a, b): rec[t] = (sum(x * x for x in o), sum(x * x for x in e))
    (o1, e1), (o2, e2) = rec[a], rec[b]
    return root(o2 * e1, o1 * e2, 2 * (b - a)) if o1 else 0

def run(L, W, see, depth, K, jobs, quiet=False):
    w = World(L, W, see, K); G['w'], G['depth'] = w, depth
    parts = [w.cut(w.past, a) for a in range(w.nv)]
    assert sum(sum(w.law(p)) for p in parts) == sum(x * y for x, y in zip(w.past, w.fut))    # labels lose nothing
    G['start'] = [w.fw(p) for p in parts]
    if jobs > 1:
        with Pool(jobs) as pool: res = pool.map(explore, range(w.nv), chunksize=1)
    else: res = [explore(a) for a in range(w.nv)]
    best = []
    for m in range(1, depth + 1):
        b = (0, 1)
        for r in res:
            if r[m][0] * b[1] > b[0] * r[m][1]: b = r[m]
        best.append(b)
    if not quiet:
        fd = fade(w)
        print(f"RESULT kinds={w.N} L={L} weights={':'.join(map(str, W))} see={see} seen_values={w.nv} "
              f"D={','.join(dec(*b) for b in best)} "
              f"ratios={','.join(dec(b[0]*a[1], b[1]*a[0], 4) for a, b in zip(best, best[1:]) if a[0])} "
              f"world_fade={dec(fd, 10 ** 6, 4)}", flush=True)
    return best

def controls():
    """nothing hidden, or one lonely point, must give exactly 0; a brute-force sum over all frames must agree"""
    from itertools import product
    assert all(b[0] == 0 for b in run(3, (2, 1), 'all', 2, 3, 1, True))
    assert all(b[0] == 0 for b in run(1, (2, 1, 1), 'us', 3, 3, 1, True))
    assert run(3, (1, 1), 'third', 2, 3, 1, True)[0][0] == 0
    assert run(3, (3, 1), 'third', 2, 3, 1, True)[0][0] > 0
    for W, see in (((3, 1), 'third'), ((4, 2, 1), 'us')):
        L, K = 2 if len(W) == 3 else 3, 1
        got = run(L, W, see, 1, K, 1, True)[0]; w = G['w']; N = w.N
        def T(a, b):
            r = w.A[b]
            for x, y in zip(w.dig[a], w.dig[b]): r *= W[(y - x) % N]
            return r
        n = range(w.n); M = [[T(a, b) for b in n] for a in n]; tab = {}
        for f in product(n, repeat=5):                        # past, v0, v1, v2, future
            x = w.A[f[0]] * M[f[0]][f[1]] * M[f[1]][f[2]] * M[f[2]][f[3]] * M[f[3]][f[4]]
            k = (w.lab[f[2]], w.lab[f[1]], w.lab[f[3]]); tab[k] = tab.get(k, 0) + x
        b = (0, 1)
        for v1 in range(w.nv):
            c = worst([[tab[(v1, v0, v2)] for v2 in range(w.nv)] for v0 in range(w.nv)])
            if c[0] * b[1] > b[0] * c[1]: b = c
        assert b[0] * got[1] == b[1] * got[0] and b[0] > 0, (W, see)
    print("CONTROLS passed: nothing hidden 0, lonely point 0, no coupling 0, brute force equal", flush=True)

if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--L', type=int); ap.add_argument('--w'); ap.add_argument('--see', default='third')
    ap.add_argument('--depth', type=int, default=3); ap.add_argument('--K', type=int, default=20)
    ap.add_argument('--jobs', type=int, default=4); a = ap.parse_args()
    controls()
    for W in a.w.split(','): run(a.L, tuple(map(int, W.split(':'))), a.see, a.depth, a.K, a.jobs)
