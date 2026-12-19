"""Review 60 (exact): per-axis momenta for the 8^4 grid.  Axis j, index t: angle k_q,j + pi t / 4 (mod 2 pi).
Even t are exact quarter turns of review 53's k_q (so the 4^4 grid of the Review 59 addendum is a sub-grid); odd t use
a rational half-tangent close to the midpoint.  Each angle is stored as an integer pair (a, b), b > 0, tan(angle/2) = a/b,
so its unit phase (b^2 - a^2 + 2ab i)/(a^2 + b^2) is Gaussian rational.  Integers only in the exact part."""
TAN = [(5404, 3839), (-6785, 3664), (-1123, 1805), (494, 1405)]

def norm(a, b):
    if b < 0:
        a, b = -a, -b
    if b == 0:
        raise ValueError("half-angle pi/2: tangent infinite")
    from math import gcd
    g = gcd(a, b)
    return a // g, b // g

def plus_quarter(a, b):
    # tan(x + pi/4) = (1 + tan x) / (1 - tan x)
    return norm(b + a, b - a)

def exact_even(j, t):
    a, b = TAN[j]
    for _ in range(t // 2):
        a, b = plus_quarter(a, b)
    return a, b

def best_rational(x_num_float, limit):
    # continued fraction of a float, used only to propose an odd-index momentum (any rational momentum is valid)
    from fractions import Fraction
    f = Fraction(x_num_float).limit_denominator(limit)
    return norm(f.numerator, f.denominator)

def axis_table(limit=3000):
    import math
    out = []
    for j in range(4):
        row = []
        for t in range(8):
            if t % 2 == 0:
                row.append(exact_even(j, t))
            else:
                k = 2 * math.atan2(*TAN[j]) + math.pi * t / 4
                row.append(best_rational(math.tan(k / 2), limit))
        out.append(row)
    return out

if __name__ == "__main__":
    import math
    tab = axis_table()
    for j, row in enumerate(tab):
        print(j, row)
        print('   k/pi:', [round(2 * math.atan2(a, b) / math.pi % 2, 5) for a, b in row])
