#!/usr/bin/env python3
"""From the box number to every even cubic slice (Review 82, sections 2 and 8): integers only, scale 2^96, every rounding outwards.
If exp e(2) = Z(2;4,4,4)^2 / Z(4;4,4,4) <= exp(e/10000), then lambda_1 <= (num/1000) lambda_0 on every slice (2n)^3, n >= 2."""
from math import isqrt

P = 96
S = 1 << P


def need(ok, label):
    if not ok:
        raise ValueError(label)


def ipow(x, n):
    r = 1
    for _ in range(n):
        r *= x
    return r


def dn(a, b):
    return a*b >> P


def up(a, b):
    return -(-a*b >> P)


def root(goal, n, lo, hi):
    """largest m in [lo, hi] with m^n <= goal"""
    while lo < hi:
        m = (lo+hi+1)//2
        if ipow(m, n) <= goal:
            lo = m
        else:
            hi = m-1
    return lo


def step(x, n):
    """(lower, upper) bound of x^((n+1)/n) for 0 < x <= 5/4, scale S"""
    m = root(x << (P*(n-1)), n, 0, 2*S)
    return dn(x, m), up(x, m+1)+1


def g_low(r):
    """lower bound of (1+r)^2/(1+r^2)"""
    return dn(S+r, S+r)*S//(S+up(r, r)+1)


def radius(v):
    """least r <= 1/4 (rounded up) with g(r) >= v"""
    lo, hi = 0, S//4
    need(g_low(hi) >= v, 'REJECTED: radius above 1/4')
    while hi-lo > 1:
        m = (lo+hi)//2
        if g_low(m) >= v:
            hi = m
        else:
            lo = m
    return hi


def exp_up(e):
    """upper bound of exp(e/10000), 0 < e < 10000"""
    t, s = S, S
    for k in range(1, 40):
        t = t*e//(10000*k)+1
        s += t
    return s+S//ipow(2, 80)


def rounds(e, num):
    """single rounds n -> n+1 (three transverse steps, one step in time) until 121 r_n <= (num/1000)^n; returns that n"""
    r, x, n = radius(exp_up(e)), num*S//1000, 2
    p = dn(x, x)
    while True:
        need(r <= p, 'REJECTED: rate')
        if 121*r <= p:
            need(121*r <= S, 'round')
            return n
        for _ in range(3):
            a = step(S+r, n)[1]
            b = step(r, n)[0]
            r = radius(-(-(up(a, a)+1)*S//(S+dn(b, b))))
        r, p, n = step(r, n)[1], dn(p, x), n+1
        need(n < 400, 'REJECTED: no decay')


if __name__ == '__main__':
    import sys
    print(rounds(int(sys.argv[1]), int(sys.argv[2])))
