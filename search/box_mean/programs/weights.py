#!/usr/bin/env python3
"""Integer weights at the coupling p/q.  a_n = I_{n+1}(b)/I_1(b).  All values are floors at the scale 2^s, error below one unit.
row 0: (n+1) a_n;  row 1: coefficient of chi_n in s w, s = chi_1/2;  row 2: in s^2 w;  rows 3 to 5: the same divided by n+1.
usage: weights.py p q out.bin [largest label] [scale]"""
import sys
from array import array
from rat import Q

SH, NM = 54, 9
BITS = 260
MEMO = {}


def bessel(n, p, q, high):
    """floor or upper bound of 2^260 I_n(p/q): series with positive terms"""
    if (n, p, q, high) not in MEMO:
        t = Q(1)
        for i in range(1, n+1):
            t = t*Q(p, 2*q*i)
        s, k, z = 0, 0, Q(p*p, 4*q*q)
        while True:
            s += t.up(BITS) if high else t.down(BITS)
            k += 1
            t = t*z.over(k*(k+n))
            if t.up(BITS) <= 1 and z < Q(k*(k+n), 2):
                break
        MEMO[n, p, q, high] = s+3 if high else s
    return MEMO[n, p, q, high]


def ratios(p, q, n):
    """[(lower, upper)] of a_0 .. a_n"""
    lo1, hi1 = bessel(1, p, q, False), bessel(1, p, q, True)
    return [(Q(1), Q(1))]+[(Q(bessel(i+1, p, q, False), hi1), Q(bessel(i+1, p, q, True), lo1)) for i in range(1, n+1)]


def rows(p, q, n=NM, s=SH):
    a = [(lo+hi)*Q(1, 2) for lo, hi in ratios(p, q, n+3)]
    ex = [(k+1)*x for k, x in enumerate(a)]
    s1 = [((ex[k-1] if k else 0)+ex[k+1])*Q(1, 2) for k in range(n+3)]
    s2 = [((s1[k-1] if k else 0)+s1[k+1])*Q(1, 2) for k in range(n+2)]
    r = [v[:n+1] for v in (ex, s1, s2)]
    r += [[x*Q(1, k+1) for k, x in enumerate(v)] for v in r]
    return [[x.down(s) for x in v] for v in r]


def write(path, p, q, n=NM, s=SH):
    with open(path, 'wb') as h:
        for v in rows(p, q, n, s):
            array('q', v+[0]*(16-len(v))).tofile(h)


if __name__ == '__main__':
    write(sys.argv[3], int(sys.argv[1]), int(sys.argv[2]), *[int(x) for x in sys.argv[4:]])
