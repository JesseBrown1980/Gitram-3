"""Exact fractions as pairs of integers (numerator, positive denominator), and integer interval arithmetic.  No floating point, no true division."""
from math import gcd, isqrt


class Q:
    __slots__ = ('n', 'd')

    def __init__(self, n, d=1):
        if isinstance(n, Q):
            n, d = n.n, n.d*d
        if d < 0:
            n, d = -n, -d
        g = gcd(n, d)
        self.n, self.d = n//g, d//g

    def __add__(self, o):
        if isinstance(o, R):
            return o+self
        o = q(o)
        return Q(self.n*o.d+o.n*self.d, self.d*o.d)
    __radd__ = __add__

    def __neg__(self):
        return Q(-self.n, self.d)

    def __sub__(self, o):
        return iv(self)-o if isinstance(o, R) else self+(-q(o))

    def __rsub__(self, o):
        return q(o)-self

    def __mul__(self, o):
        if isinstance(o, R):
            return o*self
        o = q(o)
        return Q(self.n*o.n, self.d*o.d)
    __rmul__ = __mul__

    def over(self, o):
        if isinstance(o, R):
            return iv(self).over(o)
        o = q(o)
        if o.n == 0:
            raise ValueError('division by zero')
        return Q(self.n*o.d, self.d*o.n)

    def power(self, k):
        r = Q(1)
        for _ in range(k):
            r = r*self
        return r

    def __lt__(self, o):
        o = q(o)
        return self.n*o.d < o.n*self.d

    def __gt__(self, o):
        return q(o) < self

    def __eq__(self, o):
        o = q(o)
        return self.n == o.n and self.d == o.d

    def __hash__(self):
        return hash((self.n, self.d))

    def up(self, s):
        """ceiling of 2^s x"""
        return -((-self.n << s)//self.d)

    def down(self, s):
        return (self.n << s)//self.d


def q(x):
    return x if isinstance(x, Q) else Q(x)


PR = 160
ONE = 1 << PR


class R:
    """interval (lo, hi) in units 2^-PR, rounded outwards"""
    __slots__ = ('lo', 'hi')

    def __init__(self, lo, hi):
        if lo > hi:
            raise ValueError('empty interval')
        self.lo, self.hi = lo, hi

    def __add__(self, o):
        o = iv(o)
        return R(self.lo+o.lo, self.hi+o.hi)
    __radd__ = __add__

    def __neg__(self):
        return R(-self.hi, -self.lo)

    def __sub__(self, o):
        o = iv(o)
        return R(self.lo-o.hi, self.hi-o.lo)

    def __rsub__(self, o):
        return iv(o)-self

    def __mul__(self, o):
        o = iv(o)
        v = (self.lo*o.lo, self.lo*o.hi, self.hi*o.lo, self.hi*o.hi)
        return R(min(v) >> PR, -(-max(v) >> PR))
    __rmul__ = __mul__

    def over(self, o):
        o = iv(o)
        if o.lo <= 0:
            raise ValueError('division')
        v = [(x << PR, y) for x in (self.lo, self.hi) for y in (o.lo, o.hi)]
        return R(min(x//y for x, y in v), max(-(-x//y) for x, y in v))

    def power(self, n):
        r = R(ONE, ONE)
        for _ in range(n):
            r = r*self
        return r

    def sqrt(self):
        if self.hi < 0:
            raise ValueError('root')
        return R(isqrt(max(self.lo, 0) << PR), isqrt(self.hi << PR)+1)

    def up(self):
        return R(self.hi, self.hi)

    def low(self):
        return R(self.lo, self.lo)

    def size(self):
        """bound of the absolute value"""
        return R(0, max(abs(self.lo), abs(self.hi)))

    def positive(self):
        """upper bound of max(x, 0)"""
        return R(0, max(self.hi, 0))

    def below(self, x):
        return self.hi < iv(x).lo

    def show(self, n=6, high=True):
        """decimal, rounded up (or down)"""
        t = int('1'+'0'*n)
        v = -(-(self.hi*t) >> PR) if high else (self.lo*t) >> PR
        s = str(abs(v)).rjust(n+1, '0')
        return ('-' if v < 0 else '')+s[:-n]+'.'+s[-n:]


def iv(x):
    if isinstance(x, R):
        return x
    if isinstance(x, int):
        return R(x << PR, x << PR)
    return R(x.down(PR), x.up(PR))


def hull(lo, hi):
    return R(iv(lo).lo, iv(hi).hi)


def units(v, e, s=54):
    """v +- e in units 2^-s"""
    return R((v-e) << (PR-s), (v+e) << (PR-s))


def smaller(a, b):
    return a if a.hi <= b.hi else b


def _atanh2(z):
    """log((1+z)/(1-z)) for 0 <= z <= 1/3"""
    s, t, k = iv(0), z, 1
    while t.hi > 4:
        s = s+t.over(k)
        t = t*z*z
        k += 2
        if k > 999:
            raise ValueError('series')
    return 2*R(s.lo, s.hi+2*t.hi+4)


LOG2 = _atanh2(iv(Q(1, 3)))


def log(x):
    def one(v, high):
        k = 0
        while v >= 2*ONE:
            v = -(-v >> 1) if high else v >> 1
            k += 1
        while v < ONE:
            v *= 2
            k -= 1
        y = R(v, v)
        r = _atanh2((y-1).over(y+1))+k*LOG2
        return r.hi if high else r.lo
    if x.lo <= 0:
        raise ValueError('logarithm')
    return R(one(x.lo, False), one(x.hi, True))


def root_up(x, n, bits=60):
    """2^-bits * ceiling of 2^bits x^(1/n), x a positive integer: upper bound of the root"""
    lo, hi = 0, x << bits
    goal = x << (bits*n)
    while hi-lo > 1:
        m = (lo+hi)//2
        p = 1
        for _ in range(n):
            p *= m
        if p >= goal:
            hi = m
        else:
            lo = m
    return Q(hi, 1 << bits)
