"""Strength of label n at coupling p/q: count every walk.  A walker starts on step 0 of a stair and goes one step up or down at each tick;
the number of ways to stand on step j after m ticks, times (p/2q)^m/m!, adds up to the strength of label j."""


def answer(p, q, n, digits):
    if n == 0:
        return 10**digits
    ways, zero, here, scale, tick, power, tail = [1], 1, 0, 1, 0, 1, 1
    while True:
        tick += 1
        ways = [(ways[j-1] if j else 0)+(ways[j+1] if j+1 < len(ways) else 0) for j in range(len(ways)+1)]
        power *= p
        scale *= 2*q*tick
        zero = zero*2*q*tick+ways[0]*power
        here = here*2*q*tick+(ways[n]*power if n < len(ways) else 0)
        tail = power << (tick+1)                          # all later ticks together, in the same unit, if tick+1 >= 2p/q
        if (tick+1)*q >= 2*p and tick > n:
            low = 10**digits*here//((n+1)*(zero+tail))
            high = 10**digits*(here+tail)//((n+1)*zero)
            if low == high:
                return low
