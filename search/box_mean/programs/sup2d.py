#!/usr/bin/env python3
"""Exact suprema of the closed spin network states of the 2x2 layer, class by class (integers and fractions).
rho(U) = sum over the invariant states of one label set of |s(U)|^2 <= prod (n+1)/2^n prod_sites C_k/(2k-1)!! sum over pairings of the average over permutations of 4^loops,
also <= prod (n+1) * min(product of the dimensions at the even sites, at the odd sites)."""
import collections, itertools, sys
from math import comb
from rat import Q
LINKS = [(v, v ^ 1) for v in range(4)]+[(v, v ^ 2) for v in range(4)]
INC = [[i for i, e in enumerate(LINKS) if v in e] for v in range(4)]
MEMO = {}


def dim(t):
    t = tuple(sorted(t))
    if t not in MEMO:
        row = {0: 1}
        for m in t:
            new = collections.Counter()
            for a, c in row.items():
                for k in range(abs(a-m), a+m+1, 2):
                    new[k] += c
            row = new
        MEMO[t] = row.get(0, 0)
    return MEMO[t]


def labels(total):
    def go(i, left, q):
        if i == 8:
            if left == 0 and all(dim(q[j] for j in v) for v in INC):
                yield tuple(q)
            return
        for m in range(left+1):
            q[i] = m
            yield from go(i+1, left-m, q)
        q[i] = 0
    return go(0, total, [0]*8)


def pairings(items):
    if not items:
        yield ()
        return
    a = items[0]
    for k in range(1, len(items)):
        if items[k][0] != a[0]:
            for r in pairings(items[1:k]+items[k+1:]):
                yield ((a, items[k]),)+r


def rho(q):
    w, use = Q(1), [i for i in range(8) if q[i]]
    dims = [dim(q[j] for j in v) for v in INC]
    second = min(dims[0]*dims[3], dims[1]*dims[2])
    for i in use:
        w = w*Q(q[i]+1, 1 << q[i])
        second *= q[i]+1
    ps, size = [], 1
    for v in range(4):
        e = [(j, c) for j in INC[v] for c in range(q[j])]
        k, dd = len(e)//2, 1
        for r in range(1, 2*k, 2):
            dd *= r
        w = w*Q(comb(2*k, k)//(k+1), dd)
        size *= dd
        ps.append(e)
    for i in use:
        for r in range(2, q[i]+1):
            size *= r
    if size > 200000:
        return Q(second)
    ps = [list(pairings(e)) for e in ps]
    mult = [i for i in use if q[i] > 1]
    total = count = 0
    for s in itertools.product(*(itertools.permutations(range(q[i])) for i in mult)):
        p, cross = dict(zip(mult, s)), {}
        count += 1
        for i in use:
            for c in range(q[i]):
                d = p[i][c] if i in p else c
                cross[i, c, 0], cross[i, d, 1] = (i, d, 1), (i, c, 0)
        side = lambda x, v: (x[0], x[1], 0 if LINKS[x[0]][0] == v else 1)
        for pi in itertools.product(*ps):
            nx = {}
            for v in range(4):
                for a, b in pi[v]:
                    a, b = side(a, v), side(b, v)
                    nx[a], nx[b] = b, a
            seen, loops = set(), 0
            for a in nx:
                if a not in seen:
                    loops += 1
                    c = a
                    while c not in seen:
                        seen.add(c)
                        c = nx[c]
                        seen.add(c)
                        c = cross[c]
            total += 1 << (2*loops)
    first = w*Q(total, count)
    return first if first < Q(second) else Q(second)


SYM = []
for _t in range(4):
    for _s in (0, 1):
        for _f in itertools.product((0, 1), repeat=2):
            _m = []
            for _i, (_a, _b) in enumerate(LINKS):
                d = _i//4
                v = _b if _f[d] else _a
                v ^= _t
                if _s:
                    v = (v & 1) << 1 | v >> 1
                    d ^= 1
                _m.append(4*d+v)
            SYM.append(tuple(_m))
SYM = sorted(set(SYM))


def table(emax):
    """{energy: {label type: (number of states, sum of suprema)}}"""
    out = {}
    for e in range(2, emax+1, 2):
        left, t = set(labels(e)), {}
        while left:
            q = next(iter(left))
            orbit = set()
            for p in SYM:
                r = [0]*8
                for i in range(8):
                    r[p[i]] = q[i]
                orbit.add(tuple(r))
            left -= orbit
            n = 1
            for v in INC:
                n *= dim(q[j] for j in v)
            k = tuple(sorted(x for x in q if x))
            a, b = t.get(k, (0, Q(0)))
            t[k] = (a+n*len(orbit), b+rho(q)*len(orbit))
        out[e] = t
    return out


if __name__ == '__main__':
    for e, t in table(int(sys.argv[1])).items():
        x = Q(0)
        for v in t.values():
            x = x+v[1]
        print('LAYER|energy=%d|states=%d|sum_of_suprema=%d/%d' % (e, sum(v[0] for v in t.values()), x.n, x.d))
