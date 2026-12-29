#!/usr/bin/env python3
"""Exact memory of a blurred lattice gauge field, small finite groups, Python integers only.

World: a strip of N plaquettes with free ends, 3N+1 links, one strip per frame; plaquette weights in space and in time are the same
(Wilson action), the links in the time direction are summed over (Gauss law).  In the gauge where the bottom and the vertical links are 1 a state is
(T_1..T_N), the top links, up to one common conjugation; T_i is then plaquette i.
Seen: the products T_1..T_k, T_k+1..T_2k, ... of k neighbours = the coarse plaquettes after a blocking step, up to a common conjugation.
Hidden: everything else.   D(m): largest total-variation distance between the laws of the next seen frame over all pairs of histories
that agree in the last m seen frames and differ only in the seen frame before them.  --skip 2: only every second frame is seen.

groups:  Q8  8 elements of SU(2), half trace 1, 0, -1        weights a^2, a b, b^2                a/b = exp(beta)
         2T  24 elements of SU(2), half trace 1, 1/2, 0, ..  weights a^4, a^3 b, ..., b^4         a/b = exp(beta/2)
         D27 27 elements of SU(3), Re trace/3 = 1, 0, -1/2   weights a^3, a b^2, b^3              a/b = exp(beta/2); centre Z_3 = three kinds
"""
import argparse
from itertools import product
from multiprocessing import Pool


def dec(num, den, k=9):
    q = num*10**k//den                                        # cut downwards
    return f"{q//10**k}.{q % 10**k:0{k}d}"


class Group:
    def __init__(self, name):
        if name == 'D27':
            el = list(product(range(3), repeat=3))
            mul = lambda x, y: ((x[0]+y[0]+x[2]*y[1]) % 3, (x[1]+y[1]) % 3, (x[2]+y[2]) % 3)
            lev = lambda x: 1 if x[1] or x[2] else (0 if x[0] == 0 else 2)
            one = (0, 0, 0)
        else:                                                 # quaternions times 2
            el = [tuple(2*s*(i == j) for j in range(4)) for i in range(4) for s in (1, -1)]
            if name == '2T':
                el += list(product((1, -1), repeat=4))

            def mul(x, y):
                a, b, c, d = x
                e, f, g, h = y
                r = (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g, a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)
                return tuple(v//2 for v in r)
            lev = (lambda x: 2-x[0]) if name == '2T' else (lambda x: 1-x[0]//2)
            one = (2, 0, 0, 0)
        ix = {x: i for i, x in enumerate(el)}
        self.n = n = len(el)
        self.m = [[ix[mul(x, y)] for y in el] for x in el]
        self.one = ix[one]
        self.inv = [next(j for j in range(n) if self.m[i][j] == self.one) for i in range(n)]
        self.lev = [lev(x) for x in el]
        self.name = name
        assert all(self.lev[self.m[self.m[g][x]][self.inv[g]]] == self.lev[x] == self.lev[self.inv[x]] for g in range(n) for x in range(n))

    def weights(self, a, b):
        v = {'Q8': [a*a, a*b, b*b], '2T': [a**4, a**3*b, a*a*b*b, a*b**3, b**4], 'D27': [a**3, a*b*b, b**3]}[self.name]
        return [v[i] for i in self.lev]


class World:
    def __init__(self, g, N, a, b, block, K, skip):
        self.G, self.N, self.skip = g, N, skip
        n, m, inv, w = g.n, g.m, g.inv, g.weights(a, b)
        conj = [[m[m[h][x]][inv[h]] for x in range(n)] for h in range(n)]

        def canon(t):
            return min(tuple(c[x] for x in t) for c in conj)
        idx, rep = {}, []
        for t in product(range(n), repeat=N):
            if t not in idx:
                for c in conj:
                    idx[tuple(c[x] for x in t)] = len(rep)
                rep.append(t)
        self.rep, self.S = rep, len(rep)
        size = [0]*self.S
        for t in idx.values():
            size[t] += 1
        self.size = size
        A = []
        for t in rep:
            x = 1
            for y in t:
                x *= w[y]
            A.append(x)
        self.A = A
        # one link multiplied by h: top link i / vertical link j / bottom link j, back in the gauge
        moves = [lambda t, h, i=i: t[:i]+(m[h][t[i]],)+t[i+1:] for i in range(N)]

        def vert(t, h, j):
            t = list(t)
            if j > 0:
                t[j-1] = m[t[j-1]][inv[h]]
            if j < N:
                t[j] = m[h][t[j]]
            return tuple(t)

        def bottom(t, h, j):
            return t[:j]+(m[t[j]][inv[h]],)+tuple(conj[h][x] for x in t[j+1:])
        moves += [lambda t, h, j=j: vert(t, h, j) for j in range(N+1)]+[lambda t, h, j=j: bottom(t, h, j) for j in range(N)]
        self.links = []
        for mv in moves:                                      # for every state the sum of w(h) f(moved state), equal targets joined
            row = []
            for t in rep:
                d = {}
                for h in range(n):
                    k = idx[mv(t, h)]
                    d[k] = d.get(k, 0)+w[h]
                row.append(tuple(d.items()))
            self.links.append(row)
        blocks = [range(i, i+block) for i in range(0, N, block)]
        assert N % block == 0

        def coarse(t):
            r = []
            for bl in blocks:
                x = g.one
                for i in bl:
                    x = m[x][t[i]]
                r.append(x)
            return canon(tuple(r))
        key = [coarse(t) for t in rep]
        ks = {k: i for i, k in enumerate(sorted(set(key)))}
        self.lab, self.nv = [ks[k] for k in key], len(ks)
        self.past, self.fut = list(A), [1]*self.S
        for _ in range(K):
            self.past, self.fut = self.fw(self.past), self.bw(self.fut)

    def kin(self, v):                                         # symmetric for the measure size[]
        for row in self.links:
            v = [sum(c*v[k] for k, c in r) for r in row]
        return v

    def fw(self, v):
        """v = density of the state (per configuration)"""
        for _ in range(self.skip):
            v = [a*x for a, x in zip(self.A, self.kin(v))]
        return v

    def bw(self, v):
        for _ in range(self.skip):
            v = self.kin([a*x for a, x in zip(self.A, v)])
        return v

    def cut(self, v, a):
        return [x if l == a else 0 for x, l in zip(v, self.lab)]

    def law(self, w):
        p = [0]*self.nv
        for x, f, l, s in zip(w, self.fut, self.lab, self.size):
            p[l] += x*f*s
        return p


def worst(laws):
    best, sums = (0, 1), [sum(p) for p in laws]
    for i in range(len(laws)):
        for j in range(i):
            sp, sq = sums[i], sums[j]
            if sp and sq:
                d = sum(abs(x*sq-y*sp) for x, y in zip(laws[i], laws[j]))
                if d*best[1] > best[0]*2*sp*sq:
                    best = (d, 2*sp*sq)
    return best


GL = {}


def explore(first):
    w, depth = GL['w'], GL['depth']
    best = [(0, 1)]*(depth+1)

    def go(vecs, m):
        new = [w.fw(v) for v in vecs]
        b = worst([w.law(x) for x in new])
        if b[0]*best[m][1] > best[m][0]*b[1]:
            best[m] = b
        if m < depth:
            for a in range(w.nv):
                go([w.cut(x, a) for x in new], m+1)
    go([w.cut(x, first) for x in GL['start']], 1)
    return best


def fade(w, a=30, b=60):
    """|lambda_1|/lambda_0 of the whole world: length of a vector without its part along the top one, integer steps with rescaling, first digits only"""
    x, seed = [], 12345
    for _ in range(w.S):
        seed = (seed*1103515245+12345) % (1 << 31)
        x.append((seed >> 8)-(1 << 22))
    x = [v << 400 for v in x]
    top = sum(p*f*s for p, f, s in zip(w.past, w.fut, w.size))
    e, rec, shift = list(w.past), {}, 0
    for t in range(1, b+1):
        x, e = w.fw(x), w.fw(e)
        c = sum(v*f*s for v, f, s in zip(x, w.fut, w.size))
        x = [v-c*p//top for v, p in zip(x, w.past)]
        r = max(abs(v) for v in x).bit_length()-420
        if r > 0:
            x, shift = [v >> r for v in x], shift+r
        if t in (a, b):
            rec[t] = (sum(v*v*s for v, s in zip(x, w.size)), shift, sum(v*v*s for v, s in zip(e, w.size)))
    (x1, s1, e1), (x2, s2, e2) = rec[a], rec[b]
    num, den = x2*e1 << 2*(s2-s1), x1*e2
    lo, hi, r = 0, 10**6+1, 2*(b-a)
    while hi-lo > 1:
        q = (lo+hi)//2
        if q**r*den <= num*10**(6*r):
            lo = q
        else:
            hi = q
    return lo


def run(name, N, a, b, block, depth, K, jobs, skip=1, quiet=False):
    w = World(Group(name), N, a, b, block, K, skip)
    GL['w'], GL['depth'] = w, depth
    parts = [w.cut(w.past, v) for v in range(w.nv)]
    assert sum(sum(w.law(p)) for p in parts) == sum(x*y*s for x, y, s in zip(w.past, w.fut, w.size))
    GL['start'] = [w.fw(p) for p in parts]
    if jobs > 1:
        with Pool(jobs) as pool:
            res = pool.map(explore, range(w.nv), chunksize=1)
    else:
        res = [explore(v) for v in range(w.nv)]
    best = []
    for m in range(1, depth+1):
        x = (0, 1)
        for r in res:
            if r[m][0]*x[1] > x[0]*r[m][1]:
                x = r[m]
        best.append(x)
    if not quiet:
        print(f"RESULT group={name} plaquettes={N} merged={block} a/b={a}/{b} skip={skip} states={w.S} seen_values={w.nv} D={','.join(dec(*x) for x in best)} "
              f"ratios={','.join(dec(y[0]*x[1], y[1]*x[0], 4) for x, y in zip(best, best[1:]) if x[0])} world_fade={dec(fade(w), 10**6, 4)}", flush=True)
    return best


def controls():
    for name in ('Q8', 'D27'):
        assert all(x[0] == 0 for x in run(name, 2 if name == 'Q8' else 1, 3, 2, 1, 1, 2, 1, 1, True)), 'nothing hidden'
        assert run(name, 2, 1, 1, 2, 1, 2, 1, 1, True)[0][0] == 0, 'no coupling'
    for name in ('Q8', '2T', 'D27'):                          # one plaquette: a function that depends on the centre only gets the exact factor of four links
        g = Group(name)
        w = World(g, 1, 3, 2, 1, 0, 1)
        W = g.weights(3, 2)
        f = [sum(1 for h in range(g.n) if g.lev[h] == 0 and h == x[0]) for x in w.rep]
        k = w.kin(f)
        direct = [sum(W[p]*W[q]*W[r]*W[s] for p in range(g.n) for q in range(g.n) for r in range(g.n)
                      for s in [g.m[g.inv[g.m[g.m[p][q]][r]]][x[0]]]) for x in w.rep] if g.n <= 27 else None
        assert k == direct, 'four links'
    print('CONTROLS passed: nothing hidden 0, no coupling 0, one plaquette equal to the direct sum', flush=True)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--group')
    ap.add_argument('--N', type=int)
    ap.add_argument('--merge', type=int)
    ap.add_argument('--depth', type=int)
    ap.add_argument('--w')
    ap.add_argument('--K', type=int, default=10)
    ap.add_argument('--skip', type=int, default=1)
    ap.add_argument('--jobs', type=int, default=4)
    z = ap.parse_args()
    controls()
    for c in z.w.split(','):
        a, b = map(int, c.split('/'))
        run(z.group, z.N, a, b, z.merge, z.depth, z.K, z.jobs, z.skip)
