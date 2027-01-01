#!/usr/bin/env python3
"""The full measure of one blocking step, second program, derived again from the text of Draft 7.  Whole numbers only, no code of full144.py or of Draft 6.
Positivity: an integer matrix X with diagonal F is guessed by elimination, and X A X^T is computed exactly; it has to be dominated by its diagonal.
Links: the iteration of Draft 6, section 4, written again, with averages that may differ by eta.
Costs: every square of a piece of the lattice is classified by the blocks it touches; nothing is counted by formula.
Jacobian: the blocks and faces are counted by distance; no closed formula for the sums.
usage: python3 -I -B own144.py"""
from itertools import permutations, product

T = 10 ** 27                                                          # unit of the estimates
F = 1 << 60                                                           # unit of the eliminations


def halt(ok, text):
    if not ok:
        raise SystemExit("REFUSED: " + text)


def fr(a, b=1):
    return -((-a * T) // b)


def mul(a, *more):
    for b in more:
        a = -((-a * b) // T)
    return a


def div(a, b):
    halt(b > 0, "division")
    return -((-a * T) // b)


def sqrt_up(a):
    """a number whose square (in units T) is at least a"""
    n = a * T
    g = 1 << (n.bit_length() // 2 + 1)
    while True:
        h = (g + n // g) // 2
        if h >= g:
            return g + 1
        g = h


def show(v, digits, low):
    k = len(str(v)) - 1                                               # digits after the first
    cut = k - digits + 1
    z = int("1" + "0" * cut) if cut > 0 else 1
    w = str(v // z if low else -(-v // z))
    return w, k - 27 + (len(w) - digits)


def line(name, v, digits=4, low=False):
    """upper bounds are rounded up, lower bounds down"""
    w, e = show(v, digits, low)
    print("%-58s %s.%s*10^%d" % (name, w[0], w[1:digits], e))


# ------------------------------------------------------------------ constants
ANGLE, COARSE_NUM, COARSE_DEN, STEP, CAP = 2800, 3, 10 ** 9, 35, 1300
ETA_DEN, LOG_ETA, NINES, PRICE = 10 ** 11, 10 ** 6, 19, 3 * 10 ** 7
beta = 1
for _ in range(NINES):
    beta *= 9
delta, rough, eta, rate = fr(1, ANGLE), fr(COARSE_NUM, COARSE_DEN), fr(1, ETA_DEN), fr(1, STEP)


def down(h, times):
    """lower and upper bound of e^(-h times 2^times), h small"""
    low, up = T - h, T - h + mul(h, h)
    for _ in range(times):
        low, up = low * low // T, mul(up, up)
    return low, up


E_LOW, E_UP = down(fr(1, STEP << 40), 40)                             # e^(-1/STEP)
halt(0 < E_LOW < E_UP < T and E_UP - E_LOW < T // 10 ** 9, "exponential")
grow = div(T, E_LOW)                                                  # e^(1/STEP), upper bound
grow_half = sqrt_up(grow)

# ------------------------------------------------------------------ lattice
STEPS = range(4)


def go(p, a, n=1):
    return p[:a] + (p[a] + n,) + p[a + 1:]


def block_of(p):
    return tuple((t + 1) // 3 for t in p)


def square(p, a, b):
    return ((p, a), (go(p, a), b), (go(p, b), a), (p, b))


def touched(s):
    return {block_of(p) for p, a in s} | {block_of(go(p, a)) for p, a in s}


def piece(blocks):
    site = [tuple(3 * c + t for c, t in zip(b, v)) for b in blocks for v in product((-1, 0, 1), repeat=4)]
    have = set(site)
    link = [(p, a) for p in site for a in STEPS if go(p, a) in have]
    sq = [square(p, a, b) for p in site for a in STEPS for b in range(a) if go(p, a) in have and go(p, b) in have]
    return site, link, sq


# ------------------------------------------------------------------ positivity
def dominated(a):
    """a symmetric matrix of whole numbers is positive: X A X^T, computed exactly, is dominated by its diagonal"""
    n = len(a)
    w = [[t * F for t in r] for r in a]
    xs = []
    near = [[(j, t) for j, t in enumerate(r) if t] for r in a]
    for k in range(n):                                                # row k of X: e_k minus combinations of the earlier rows
        xs.append([0] * k + [F])
    for k in range(n):
        piv = w[k][k]
        if piv <= 0:
            return False
        for i in range(k + 1, n):
            if w[i][k]:
                f = w[i][k] * F // piv
                wi, wk = w[i], w[k]
                for j in range(k, n):
                    if wk[j]:
                        wi[j] -= f * wk[j] // F
                xi, xk = xs[i], xs[k]
                for j in range(k + 1):
                    if xk[j]:
                        xi[j] -= f * xk[j] // F
    half_ = []
    for r in xs:                                                      # X A, exact
        v = [0] * n
        for i, t in enumerate(r):
            if t:
                for j, s in near[i]:
                    v[j] += t * s
        half_.append(v)
    for i in range(n):
        off = 0
        for j in range(n):
            e = sum(s * t for s, t in zip(xs[j], half_[i]) if s)
            if i == j:
                diag = e
            else:
                off += abs(e)
        if diag <= off:
            return False
    return True


def inequality(blocks, scale, inside, between, take):
    """scale * sum take(l) b_l^2 <= sum over the squares of (inside or between) curl^2 on fields without divergence at the sites that are not centres, and with sum 0 on the crossing links"""
    site, link, sq = piece(blocks)
    no = {e: i for i, e in enumerate(link)}
    cross = [e for e in link if block_of(e[0]) != block_of(go(*e))]
    n = len(link)
    a = [[0] * n for _ in range(n)]

    def add(row, weight):
        for i, s in row:
            for j, t in row:
                a[i][j] += weight * s * t
    for s in sq:
        add([(no[e], t) for e, t in zip(s, (1, 1, -1, -1))], inside if len(touched(s)) == 1 else between)
    for p in site:
        if any(t % 3 for t in p):
            out = [(no[p, c], 1) for c in STEPS if (p, c) in no and (p, c) not in cross]
            add(out + [(no[go(p, c, -1), c], -1) for c in STEPS if (go(p, c, -1), c) in no and (go(p, c, -1), c) not in cross], 80 * scale)
    add([(no[e], 1) for e in cross], 80 * scale)
    for e, i in no.items():
        a[i][i] -= scale * take(e, e in cross)
    return dominated(a)


ONE, TWO = [(0, 0, 0, 0)], [(0, 0, 0, 0), (0, 0, 1, 0)]
halt(inequality(ONE, 199, 100, 0, lambda e, c: 1), "sum of b^2 on a block")
halt(inequality(ONE, 4, 5, 0, lambda e, c: sum(t != 0 for j, t in enumerate(e[0]) if j != e[1])), "sum of n b^2 on a block")
halt(inequality(TWO, 100, 51, 270, lambda e, c: c * 1), "sum of x^2 on a face")
print("three quadratic inequalities hold")
IN, IN_SIDE, CR_BETWEEN, CR_INSIDE = fr(100, 199), fr(5, 4), fr(27, 10), fr(51, 100)

# ------------------------------------------------------------------ squares around a block and a face, by looking at them
around = {}
for p in product(range(-2, 6), range(-2, 3), range(-2, 3), range(-2, 3)):
    for a in STEPS:
        for b in range(a):
            s = square(p, a, b)
            for e in s:
                around.setdefault(e, []).append(len(touched(s)))
for (p, a), kinds in around.items():
    if block_of(p) == (0, 0, 0, 0) == block_of(go(p, a)):
        k = sum(t != 0 for j, t in enumerate(p) if j != a)
        halt(sorted(kinds) == [1] * (6 - k) + [2] * k, "squares at an internal link")
    if a == 0 and p[0] == 1 and max(map(abs, p[1:])) <= 1:
        k = sum(t != 0 for t in p[1:])
        halt(sorted(kinds) == [2] * (6 - k) + [4] * k, "squares at a crossing link")
owned = [len(touched(square(p, a, b))) for p in product((-1, 0, 1), repeat=4) for a in STEPS for b in range(a)]
halt([owned.count(k) for k in (1, 2, 4)] == [216, 216, 54], "squares of a block")
near_one = sum(1 for p in product(range(-3, 3), repeat=4) for a in STEPS for b in range(a) if (0, 0, 0, 0) in touched(square(p, a, b)))
halt(near_one == 864, "squares that touch a block")

# ------------------------------------------------------------------ paths of the eight faces of the block at the origin
mean_visits, by_length, longest = {}, {}, 0
PARTS = 81 * 576
for z in product((-1, 0, 1), repeat=4):
    for first in permutations(STEPS):
        for last in permutations(STEPS):
            p, net = (0, 0, 0, 0), {}
            for a, s in [(a, z[a]) for a in first] + [(0, 1)] * 3 + [(a, -z[a]) for a in last]:
                if s:
                    e = (p, a) if s > 0 else (go(p, a, -1), a)
                    net[e] = net.get(e, 0) + s
                    p = go(p, a, s)
            net = [e for e, s in net.items() if s]
            longest = max(longest, len(net))
            for e in net:
                mean_visits[e] = mean_visits.get(e, 0) + 1
                by_length[e] = by_length.get(e, 0) + len(net)
crossing = [e for e in by_length if e[1] == 0 and e[0][0] == 1]
halt(len(crossing) == 27 and all(27 * mean_visits[e] == PARTS for e in crossing) and longest == 11, "crossing links")
load = {}
for d in STEPS:                                                       # the face between the blocks 0 and 3 in the direction d, and the one before it
    for (p, a), v in by_length.items():
        turned = list(p)
        turned[0], turned[d] = turned[d], turned[0]
        e = tuple(turned), d if a == 0 else (0 if a == d else a)
        for f in (e, (go(e[0], d, -3), e[1])):
            if block_of(f[0]) == (0, 0, 0, 0) == block_of(go(*f)):
                load[f] = load.get(f, 0) + v
LOAD_IN, LOAD_CR = fr(max(load.values()), PARTS), fr(max(by_length[e] for e in crossing), PARTS)
VISIT2 = fr(sum(v * v for v in mean_visits.values()), PARTS * PARTS)

# ------------------------------------------------------------------ single links: the iteration of Draft 6 with averages up to eta
near1 = fr(1001, 1000)
ball = 5 * delta                                                      # the generator; 4.7512 and 5.3655 are the sums of Draft 6, section 4
w_in = mul(near1, fr(3, 2), delta)
halt(mul(fr(47512, 10000), near1, delta) + mul(fr(53655, 10000), fr(11, 10), 2 * mul(ball, w_in) + mul(ball, ball)) <= ball, "the generator stays in its ball")
b_in = mul(near1, near1, w_in + 2 * ball)
b_cr = mul(near1, near1, 16 * delta + 2 * ball + eta)
for _ in range(60):
    halt(4 * b_cr + 10 * b_in <= fr(15, 100), "lengths")
    b_in = min(b_in, mul(fr(1500001, 10 ** 6), delta + mul(fr(11, 10), 6 * mul(b_in, b_in))))
for _ in range(60):
    flux = delta + mul(fr(11, 10), mul(b_in, b_in) + mul(b_cr, b_cr) + 4 * mul(b_in, b_cr))
    way = b_cr + 10 * b_in
    b_cr = min(b_cr, mul(fr(6000001, 10 ** 6), flux) + mul(fr(101, 100), eta) + mul(fr(11, 20), way, way) + mul(way, way, way) // 6 + 1)
line("largest internal link", b_in)
line("largest crossing link", b_cr)
way = b_cr + 10 * b_in + fr(1, 5000)
lift = mul(fr(101, 100), eta) + mul(fr(56, 100), way, way)            # the shift of a face, on all ways
halt(b_cr + 2 * lift + 10 * b_in + eta <= way, "turn along a path")
ratio = div(way, T - way)
e_f = mul(ratio, b_cr + lift + 10 * b_in)
speed = b_cr + lift + e_f
bend = div(mul(speed + 10 * b_in, speed + 10 * b_in), T - way)

# ------------------------------------------------------------------ section 5
corner = mul(fr(3, 2), grow - T, grow - T)
side = max(mul(fr(3, 2), grow_half - T, grow_half - T), mul(fr(55, 100), rate, rate))
halt(21 * corner >= mul(fr(22, 5), rate, rate) and 105 * corner >= 110 * mul(rate, rate), "squares that touch a bad block")
four = 4 * speed
n_top = mul(four, four) + 4 * bend
angle = delta + four
for _ in range(12):
    angle = min(angle, sqrt_up(mul(near1, mul(delta, delta) + mul(angle, n_top) // 4)))
mix = 21 * 27 * mul(ratio, ratio, VISIT2)
X_BETWEEN = mul(fr(105, 100) + mix, CR_BETWEEN)
X_INSIDE = mul(fr(105, 100) + mix, CR_INSIDE) + mul(mix, IN)
per_cross = 4 * 3 * (corner + side)
angle_half = angle // 2 + 1
shared = 54 * T + 54 * 4 * (b_cr + 2 * lift + b_in)
bend_in, bend_cr = div(LOAD_IN, T - way), div(LOAD_CR, T - way)
# coefficient of every internal link squared, and of every crossing link squared
c_in = mul(angle_half, 24 * T + mul(shared, bend_in))
c_cr = per_cross + mul(angle_half, 24 * T + mul(shared, bend_cr))
COST_IN = 4 * mul(side, IN_SIDE) + mul(c_in, IN) + 8 * mul(c_cr, X_INSIDE)
COST_BETWEEN = mul(c_cr, X_BETWEEN)
COST = mul(grow, grow, max(COST_IN, COST_BETWEEN))
longest_side = max(4 * b_in, 2 * b_in + 2 * (b_cr + 2 * lift))
SUMS = mul(grow, grow, 24 * max(IN + 8 * X_INSIDE, X_BETWEEN))
back = div(T, T - mul(fr(55, 100), longest_side, sqrt_up(SUMS)))
SPENT = mul(fr(2002, 1000), fr(105, 100), COST, back, back)
line("share of the action that the weights cost", SPENT)
line("largest angle on the way", angle)
halt(2 * SPENT <= T, "the weights cost less than they save")

# ------------------------------------------------------------------ blocks and faces by distance
LAST = 100 * STEP
line1, face1 = [1] + [2] * LAST, [2] * (LAST + 1)                     # in one direction: points by distance; pairs of neighbours by the smaller distance


def spread(u, v):
    """counts of sums of distances; v is 1, 2, 2, ... : running sums"""
    out, run = [], 0
    for n in range(LAST + 1):
        out.append(u[n] + 2 * run)
        run += u[n]
    return out


count = line1
for _ in range(3):
    count = spread(count, line1)
faces = face1
for _ in range(3):
    faces = spread(faces, line1)
faces = [4 * v for v in faces]
halt(count[:3] == [1, 8, 32] and faces[0] == 8, "counts")


def minus_log(y):
    """upper bound of -ln(1 - y), 0 < y < 1: halve 1/(1-y) down to below 2, then the series of ln((1+s)/(1-s))"""
    v = div(T, T - y)
    k = 0
    while v > 2 * T:
        v = -(-v // 2)
        k += 1
    s = div(v - T, v + T)
    total, term, n = 0, s, 1
    while term > 1 and n < 200:
        total += -(-term // n)
        term = mul(term, s, s)
        n += 2
    return 2 * (total + 2 * term + 2) + k * fr(693147181, 10 ** 9)


weights, JACOBI, ALL_B, ALL_F = T, 0, T, 8 * T
for n in range(1, LAST + 1):
    weights = mul(weights, E_UP)
    JACOBI += (408 * count[n] + 78 * faces[n]) * minus_log(weights)
    ALL_B += count[n] * weights
    ALL_F += faces[n] * weights
tail = 3 * STEP * (1000 * (count[LAST] + faces[LAST])) * weights      # beyond LAST the terms fall by more than 1/(2 STEP) each
JACOBI, ALL_B, ALL_F = JACOBI + tail, ALL_B + tail, ALL_F + tail

# ------------------------------------------------------------------ the sum
zero = rough + mul(fr(405, 100), eta)
act = (delta - 1) * (delta - 1) // (2 * T) * 999999 // 10 ** 6
near_bad = near_one * mul(fr(11, 2), zero, zero)
extra = mul(grow, 54 * ALL_B, fr(3, 4), mul(zero, zero)) + near_bad + mul(21 * mul(COST, back, back), mul(grow, 216 * ALL_B), mul(mul(longest_side, 2 * eta), mul(longest_side, 2 * eta)) + 1)
line("action of one bad square, at least", act, low=True)
line("action added by the coarse field and the averages", extra)
line("of this at squares that touch a bad block", near_bad)
halt(4 * extra <= act, "a quarter")
high = mul(delta, delta) + 2 * (mul(fr(3, 4), zero, zero) + mul(angle_half, n_top) + mul(corner, four, four))
worst = max(sqrt_up(mul(near1, high)), mul(rate, four + 4 * e_f) + zero) + fr(1, 10 ** 7)
line("largest square of the repaired field", worst)
halt(CAP * worst <= T, "nearly flat")
move_ = 3 * mul(fr(117311, 10000), b_in)                              # 1 + 2 * 5.3655 in the maximum norm
dens_b = div(648 * move_, T - move_)
dens_f = 6 * div(mul(fr(11, 10), way), T - way) + 27 * mul(speed, b_cr + 2 * lift)
halt(dens_b <= 13 * T and 10 * dens_f <= T, "densities")
line("Jacobian", JACOBI)
ln_small = 4 * fr(2302585093, 10 ** 9) + NINES * fr(2197224578, 10 ** 9)      # ln(10^4 beta)
own_block = 137 * 3 * T + 408 * (ln_small + 3 * T) + 8 * (28 * 3 * T + 78 * (ln_small + 2 * T) + 3 * ln_small + 3 * LOG_ETA * T + 3 * T) + T
change = 13 * ALL_B + ALL_F // 10
line("change of the densities", change)
line("the bad block itself", own_block)
rest = beta * (act - extra) - JACOBI - change - own_block
halt(rest > 0 and rest * PRICE >= beta * T, "the price of a bad block")
line("exponent of one bad block, at least", rest, low=True)
print("ACCEPTED")
