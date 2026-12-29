"""Strength of label n at coupling p/q: a continued fraction, walked back from a deep level that is only known to lie between 0 and 1."""


def answer(p, q, n, digits):
    if n == 0:
        return 10**digits
    unit, depth = 1 << (4*digits+200), n+digits
    while True:
        low, high, plow, phigh = 0, unit, unit, unit
        for v in range(depth, 0, -1):
            # r_v = I_{v+1}/I_v = 1/(2(v+1)q/p + r_{v+1})
            base = 2*(v+1)*q*unit
            low, high = p*unit*unit//(base+p*high+p), -(-p*unit*unit//(base+p*low))
            if v <= n:
                plow, phigh = plow*low//unit, -(-phigh*high//unit)
        a, b = 10**digits*plow//unit, 10**digits*phigh//unit
        if a == b:
            return a
        unit, depth = unit*unit, 2*depth
