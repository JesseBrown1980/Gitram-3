#!/usr/bin/env python3
"""Integer table of the 6j symbols with doubled spins 0..15: value = floor(|x|*2^60) with sign, error below one unit.  Integers only.
6j{a b c; d e f} = sqrt(D(abc)D(aef)D(dbf)D(dec)) * sum_t (-1)^t (t+1)! / (prod (t-q_i)! prod (r_j-t)!)"""
import sys
from math import isqrt, gcd
LM = 15
FACT = [1]
for _i in range(1, 80):
    FACT.append(FACT[-1]*_i)


def tri(a, b, c):
    return (a+b+c) % 2 == 0 and abs(a-b) <= c <= a+b


def delta(a, b, c):
    return FACT[(a+b-c)//2]*FACT[(a-b+c)//2]*FACT[(b+c-a)//2], FACT[(a+b+c)//2+1]


def square(a, b, c, d, e, f):
    """(sign, numerator, denominator) of the square"""
    q = [(a+b+c)//2, (a+e+f)//2, (d+b+f)//2, (d+e+c)//2]
    r = [(a+b+d+e)//2, (b+c+e+f)//2, (a+c+d+f)//2]
    lo, hi = max(q), min(r)
    m = 1
    for t in range(lo, hi+1):
        k = 1
        for x in q:
            k *= FACT[t-x]
        for x in r:
            k *= FACT[x-t]
        m = m*k//gcd(m, k)
    s = 0
    for t in range(lo, hi+1):
        k = 1
        for x in q:
            k *= FACT[t-x]
        for x in r:
            k *= FACT[x-t]
        v = FACT[t+1]*(m//k)
        s += -v if t % 2 else v
    n, z = s*s, m*m
    for x in ((a, b, c), (a, e, f), (d, b, f), (d, e, c)):
        u, w = delta(*x)
        n *= u
        z *= w
    return (s > 0)-(s < 0), n, z


def main(path):
    memo = {}
    keys, vals = [], []
    R = range(LM+1)
    for a in R:
        for b in R:
            for c in range(abs(a-b), min(a+b, LM)+1, 2):
                for d in R:
                    for e in range(abs(d-c), min(d+c, LM)+1, 2):
                        for f in range(max(abs(a-e), abs(d-b)), min(a+e, d+b, LM)+1):
                            if (a+e+f) % 2 or (d+b+f) % 2:
                                continue
                            cols = sorted([(a, d), (b, e), (c, f)])
                            best = min(tuple(sorted(x)) for x in (cols, [(a, d), (e, b), (f, c)], [(d, a), (b, e), (f, c)], [(d, a), (e, b), (c, f)]))
                            if best not in memo:
                                (p, u), (q, v), (r, w) = best
                                s, n, z = square(p, q, r, u, v, w)
                                memo[best] = s*isqrt((n << 120)//z)
                            keys.append(((((a*16+b)*16+c)*16+d)*16+e)*16+f)
                            vals.append(memo[best])
    from array import array
    with open(path, 'wb') as h:
        array('q', [len(keys)]).tofile(h)
        array('q', keys).tofile(h)
        array('q', vals).tofile(h)
    return len(keys), len(memo)


if __name__ == '__main__':
    print('6j symbols %d, classes %d' % main(sys.argv[1]))
