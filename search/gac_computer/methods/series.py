"""Strength of label n at coupling p/q: the power series of the Bessel numbers, summed from below and from above."""


def bessel(n, p, q, bits):
    lo = hi = 1 << bits
    for i in range(1, n+1):
        lo, hi = lo*p//(2*q*i), -(-hi*p//(2*q*i))
    slo, shi, k = lo, hi, 0
    while hi > 1 or p*p > 2*q*q*(k+1)*(k+1+n):
        k += 1
        den = 4*q*q*k*(k+n)
        lo, hi = lo*p*p//den, -(-hi*p*p//den)
        slo, shi = slo+lo, shi+hi
    return slo, shi+2                                     # the terms left out are together below 2


def answer(p, q, n, digits):
    """floor(10^digits I_{n+1}(p/q)/I_1(p/q))"""
    if n == 0:
        return 10**digits
    bits = 4*digits+200
    while True:
        (alo, ahi), (blo, bhi) = bessel(n+1, p, q, bits), bessel(1, p, q, bits)
        lo, hi = 10**digits*alo//bhi, 10**digits*ahi//blo
        if lo == hi:
            return lo
        bits *= 2
