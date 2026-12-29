#!/usr/bin/env python3
"""Trial, not registered: one two-block window at fine angle 1/33, target 1/100, with the sharper multiplier bound, on the block-local Coulomb slice.

This is the program of Review 131 with another angle, another target and the return constant that is valid
through 1/30.  The note states the inequality and proves every allowance used here.  This program rebuilds the geometry and the
allowances from the lattice, reads the free parameters and the candidate splittings from a table, and checks

    every candidate splitting S:     S  >=  +- i A            (plaquette terms and the multiplier term)
                                     S x 1_3  >=  both spin sectors of the pair-insertion map
    the window:                      form + multipliers + lending - all splittings - all other charges  >  0.

Nothing depends on how the table was found.  Integers only; standard library only; run with -I -B.
"""
import sys
from itertools import combinations, permutations, product
from operator import mul

INV = 33                                        # fine angle at most 1/INV
UNIT = 10 ** 11                                 # matrix entries are integers over UNIT
LIFT = 2 ** 24                                  # extra scale inside the square-root test
ROOM = {"plaquette": 200000, "pair": 15000, "window": 1000000}    # eigenvalue reserve over UNIT, above all rounding
BIG = 10 ** 15                                  # scalar allowances are rounded up over BIG
AX = (0, 1, 2, 3)
BASES = ((1, 0, 0, 0), (2, 0, 0, 0))
WS = 17280                                      # common denominator of all strip weights
WHOLE = 46656                                   # common denominator of the path weights
DIG = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz+-"
ROW = len(DIG)


def need(ok, what):
    if not ok:
        raise ValueError(what)


def up(p, q):
    return -((-p) // q)


def near(p, q):
    return (2 * p + q) // (2 * q)


def gcd(a, b):
    while b:
        a, b = b, a % b
    return a


# rational numbers as pairs (numerator, positive denominator)
def rat(p, q=1):
    g = gcd(abs(p), q)
    return p // g, q // g


def plus(*xs):
    p, q = 0, 1
    for a, b in xs:
        p, q = rat(p * b + a * q, q * b)
    return p, q


def times(*xs):
    p, q = 1, 1
    for a, b in xs:
        p, q = rat(p * a, q * b)
    return p, q


def inverse(x):
    need(x[0] > 0, "positive")
    return x[1], x[0]


def less(x, y):
    return x[0] * y[1] < y[0] * x[1]


def move(x, a, k=1):
    y = list(x)
    y[a] += k
    return tuple(y)


# ------------------------------------------------------------------ the window
SITES = [(t,) + r for t in range(-1, 5) for r in product((-1, 0, 1), repeat=3)]
INSIDE = set(SITES)
LINKS = [(x, a) for x in SITES for a in AX if move(x, a) in INSIDE]
AT = {l: i for i, l in enumerate(LINKS)}
N = len(LINKS)
SQUARES = [(x, a, b) for x in SITES for a, b in combinations(AX, 2) if move(move(x, a), b) in INSIDE]
SQ_AT = {s: i for i, s in enumerate(SQUARES)}
P = len(SQUARES)
RING = [(AT[x, a], AT[move(x, a), b], AT[move(x, b), a], AT[x, b]) for x, a, b in SQUARES]
SIGN = (1, 1, -1, -1)
CROSS = [a == 0 and x[0] == 1 for x, a in LINKS]


def centre(x):
    return (0, 0, 0, 0) if x[0] <= 1 else (3, 0, 0, 0)


def dev4(x, a):
    """four times the deviation of a link, in units of the angle"""
    return (0 if a == 0 else abs(2 * x[0] - 3)) + sum(abs(2 * x[j]) for j in (1, 2, 3) if j != a)


D4 = [dev4(x, a) for x, a in LINKS]


def key(x, axes):
    c = [2 * x[j] + (1 if j in axes else 0) for j in AX]
    return abs(c[0] - 3), tuple(sorted(abs(t) for t in c[1:]))


def letters(b, v):
    return [(c, 1 if v[c] > b[c] else -1) for c in AX for _ in range(abs(v[c] - b[c]))]


def step(x, l):
    c, s = l
    if s > 0:
        return move(x, c), AT[x, c], 1
    y = move(x, c, -1)
    return y, AT[y, c], -1


def swap_data(start, word, k):
    """word positions k, k+1 with different axes: the square, its sign, and the deviations of all other letters (times 4)"""
    p, rest, corner = start, 0, None
    for m, l in enumerate(word):
        if m == k:
            corner = p
        p, e, _ = step(p, l)
        if m != k and m != k + 1:
            rest += D4[e]
    a, b = word[k], word[k + 1]
    low = list(corner)
    if a[1] < 0:
        low[a[0]] -= 1
    if b[1] < 0:
        low[b[0]] -= 1
    r = SQ_AT[tuple(low), min(a[0], b[0]), max(a[0], b[0])]
    return r, a[1] * b[1] * (1 if a[0] < b[0] else -1), rest


def middle4(r):
    """four times (d_A + d_D)/2 on squares that cross the middle, else 0"""
    x, a, b = SQUARES[r]
    return (D4[RING[r][0]] + D4[RING[r][2]]) if a == 0 and x[0] == 1 else 0      # over 8


def strips():
    """h_l = sum_p s_lp F_p + error: rows over WS, and the conjugation sum v_l over 8 WS"""
    rows, cost = [], []
    for x, a in LINKS:
        y = move(x, a)
        row, c = {}, 0
        for b in BASES:
            out = abs(y[a] - b[a]) > abs(x[a] - b[a])
            far = y if out else x
            words = sorted(set(permutations(letters(b, far))))
            marks = [(w, j) for w in words for j, l in enumerate(w) if l[0] == a]
            w0, rem = divmod(WS, 2 * len(marks))
            need(rem == 0, "strip weight")
            for w, j in marks:
                w = list(w)
                for k in range(j, len(w) - 1):
                    if w[k + 1][0] != a:
                        r, s, rest = swap_data(b, w, k)
                        row[r] = row.get(r, 0) + (-s if out else s) * w0
                        c += w0 * (2 * rest + middle4(r))
                    w[k], w[k + 1] = w[k + 1], w[k]
        row = {r: t for r, t in row.items() if t}
        rows.append(row)
        cost.append(c)
        need(4 * sum(abs(t) for t in row.values()) == WS * D4[len(rows) - 1], "strip mass")
    return rows, cost


def distance(u, w):
    """number of pairs of labelled letters in different order; equal letters are paired in order"""
    place, seen = {}, {}
    for i, l in enumerate(w):
        k = seen.get(l, 0)
        seen[l] = k + 1
        place[l, k] = i
    seen, seq = {}, []
    for l in u:
        k = seen.get(l, 0)
        seen[l] = k + 1
        seq.append(place[l, k])
    return sum(1 for i in range(len(seq)) for j in range(i + 1, len(seq)) if seq[i] > seq[j])


def window_radius():
    """1 - r_v <= k_v delta^2 for the frame mean at each site class"""
    out = {}
    for m in range(3):
        for s in range(4):
            tr = list(range(1, s + 1))
            a = [(0,) + w for w in sorted(set(permutations([0] * m + tr)))]
            b = sorted(set(permutations([0] * (m + 1) + tr)))
            na, nb = len(a), len(b)
            den = 4 * na * na * nb * nb
            tot = nb * nb * sum(distance(u, w) * distance(u, w) for u in a for w in a)
            tot += na * na * sum(distance(u, w) * distance(u, w) for u in b for w in b)
            tot += 2 * na * nb * sum(distance(u, w) * distance(u, w) for u in a for w in b)
            q = rat(tot, den)
            need(not less(rat(33787, 1200), q), "largest variance")
            out[m, s] = times(q, rat(125, 498))
    return out


def link_errors(cost):
    """E_l of the second reading, section 5, rounded up over BIG"""
    k = window_radius()
    a = rat(101, 100)
    d1 = rat(1, INV)
    d2, d3 = times(d1, d1), times(d1, d1, d1)

    def kind(x):
        return min(abs(x[0] - 1), abs(x[0] - 2)), sum(1 for t in x[1:] if t)
    out = []
    for i, (x, c) in enumerate(LINKS):
        y = move(x, c)
        d = rat(D4[i], 4)
        if CROSS[i]:
            kk, j = times(rat(1, 2), plus(k[kind(x)], k[kind(y)])), 24
        else:
            nearer = x if x[c] >= (1 if c == 0 else 0) else y
            kk, j = k[kind(nearer)], 6
        e = plus(times(rat(cost[i], 8 * WS), a, d2), times(a, d, plus(kk, times(a, a, d, d, rat(1, j))), d3))
        out.append(up(e[0] * BIG, e[1]))
    return out


# ------------------------------------------------------------------ rotation between window frame and block frame
def block_strips():
    """theta_v (over WS) and its conjugation sum (over 8 WS) for every site"""
    theta, cost = {}, {}
    for v in SITES:
        c = centre(v)
        acc, err = {}, 0
        if v != c:
            for b in BASES:
                axis = letters(b, c)
                side = axis[0][1]
                tr = [(j, v[j]) for j in (1, 2, 3) if v[j]]
                back = 1 if (v[0] - c[0]) * side < 0 else 0
                if back:
                    words = sorted(set(permutations([(0, -side)] + tr)))
                    w0, rem = divmod(WS, 2 * len(words))
                    need(rem == 0, "return weight")
                    for w in words:
                        w = list(w)
                        k = [q for q, l in enumerate(w) if l[0] == 0][0]
                        while k:
                            r, s, rest = swap_data(c, w, k - 1)
                            x, i, j = SQUARES[r]
                            need(i == 0, "return square")
                            acc[r] = acc.get(r, 0) + s * w0
                            err += w0 * (2 * rest + middle4(r) + 2 * D4[RING[r][0]] + 2 * D4[RING[r][2]])
                            w[k - 1], w[k] = w[k], w[k - 1]
                            k -= 1
                front = len(axis) - back
                count = abs(v[0] - b[0])
                need(count - front == (0 if back or v[0] == c[0] else 1), "axis letters")
                words = sorted(set(permutations([(0, side)] * count + tr)))
                picks = list(combinations(range(count), front))
                w0, rem = divmod(WS, 2 * len(words) * len(picks))
                need(rem == 0, "front weight")
                for word in words:
                    place = [q for q, l in enumerate(word) if l[0] == 0]
                    for pick in picks:
                        w = list(word)
                        for t, q in enumerate(pick):
                            k = place[q]
                            while k > t:
                                if w[k - 1][0] != 0:
                                    r, s, rest = swap_data(b, w, k - 1)
                                    acc[r] = acc.get(r, 0) - s * w0
                                    err += w0 * (2 * rest + middle4(r))
                                w[k - 1], w[k] = w[k], w[k - 1]
                                k -= 1
        theta[v] = {r: t for r, t in acc.items() if t}
        cost[v] = err
    return theta, cost


def block_errors(theta, cost):
    """for an internal link: first-order rotation t (over WS), allowance ee and size ze of the change, over BIG"""
    a, d1 = rat(101, 100), rat(1, INV)
    d2 = times(d1, d1)
    spread = [rat(0), rat(0), rat(1, 2), rat(19, 6), rat(67, 6)]
    turn, ee, ze = [], [], []
    for i, (x, c) in enumerate(LINKS):
        if CROSS[i]:
            turn.append({})
            ee.append(0)
            ze.append(0)
            continue
        y, o = move(x, c), centre(x)
        t, size = {}, []
        for z in (x, y):
            for r, w in theta[z].items():
                t[r] = t.get(r, 0) + w
            size.append(plus(times(rat(sum(abs(w) for w in theta[z].values()), WS), d1), times(rat(cost[z], 8 * WS), a, d2)))
        t = {r: w for r, w in t.items() if w}
        h = times(rat(D4[i], 4), a, d1)                                       # angle of the link in the window frame
        db = rat(sum(1 for j in AX if j != c and x[j] != o[j]), 2)
        ub = times(db, d1, rat(250, 249))                                     # and in the block frame
        short = [times(spread[sum(1 for j in AX if z[j] != o[j])], rat(250, 998), d2) for z in (x, y)]     # 1 - |N_v|
        norm = plus(*[times(s, rat(101, 100), q) for s, q in zip(size, short)])
        sn = [times(s, plus(rat(1), times(rat(101, 100), q))) for s, q in zip(size, short)]
        for q in short:
            need(less(q, rat(1, 200)), "block mean")
        need(less(ub, rat(1, 10)) and less(h, rat(1, 10)), "small links")
        squares = plus(times(sn[0], sn[0]), times(sn[1], sn[1]))
        strip = times(rat(cost[x] + cost[y], 8 * WS), a, d2)
        lin = plus(strip, norm, times(plus(*sn), h, h, rat(1, 8)), times(rat(13, 50), h, squares), times(rat(1, 2), h, plus(ub, h)))
        first = times(rat(sum(abs(w) for w in t.values()), WS), d1)
        grow = plus(rat(1), times(ub, ub, rat(10, 79)))
        rho = times(plus(first, lin), grow)
        need(less(rho, rat(1, 2)), "small rotation")
        lin = plus(lin, times(rho, ub, ub, rat(10, 79)))
        e = plus(lin, times(rat(1, 2), rho, rho), times(rat(1, 7), rho, rho, rho))
        turn.append(t)
        ee.append(up(e[0] * BIG, e[1]))
        z = plus(first, e)
        ze.append(up(z[0] * BIG, z[1]))
    return turn, ee, ze


# ------------------------------------------------------------------ paths of the block mean
def paths():
    """every sampled word centre -> centre after cancelling retraced links: links, signs, weight, number of squares"""
    for z in product((-1, 0, 1), repeat=4):
        orders = list(permutations([a for a in AX if z[a]]))
        w = 24 // len(orders)
        w *= w
        side = [b for b in (1, 2, 3) if z[b]]

        def height(order, b):
            return z[0] if z[0] and order.index(0) < order.index(b) else 0
        for left in orders:
            for right in orders:
                x, word = (0, 0, 0, 0), []
                for l in [(a, z[a]) for a in left] + [(0, 1)] * 3 + [(a, -z[a]) for a in reversed(right)]:
                    x, e, s = step(x, l)
                    if word and word[-1] == (e, -s):
                        word.pop()
                    else:
                        word.append((e, s))
                need(x == (3, 0, 0, 0), "path end")
                swaps = sum(1 for b, c in combinations(side, 2) if (left.index(b) < left.index(c)) != (right.index(b) < right.index(c)))
                yield word, w, swaps + sum(abs(3 + height(right, b) - height(left, b)) for b in side)


def path_data(words, elink, amp):
    """mean row, first-order mean transport, pair form, E|W|^2, and the vectors of the error allowances"""
    mean = [0] * N
    shift = [{} for _ in range(N)]               # shift[i][l]: coefficient of h_l x a_i, over WHOLE
    pair, square = {}, {}
    taylor = [0] * N                             # sum D_P^2 per passage, D in quarters
    scalar = [0] * N                             # sum min(n_P, 1.01 D_P) per passage, over 400
    quart = [0] * N                              # D_P^2 (sum of amplitudes) per passage
    third = [0] * N                              # E_P (sum of amplitudes) per passage
    mass = count = second = area2 = 0
    for word, w, area in words:
        mass += w
        count += 1
        dp = sum(D4[l] for l, _ in word)
        second += w * dp * dp
        area2 += w * area * area
        ep = sum(elink[l] for l, _ in word)
        s_amp = sum(amp[l] for l, _ in word)
        for i, (l, s) in enumerate(word):
            mean[l] += s * w
            taylor[l] += w * dp * dp
            scalar[l] += w * min(400 * area, 101 * dp)
            quart[l] += w * dp * dp * s_amp
            third[l] += w * ep * s_amp
            for j, (m, t) in enumerate(word):
                square[l, m] = square.get((l, m), 0) + s * t * w
                if j != i:
                    shift[l][m] = shift[l].get(m, 0) + (s * t * w if j < i else -s * t * w)
                if j > i:
                    pair[l, m] = pair.get((l, m), 0) + s * t * w
                    pair[m, l] = pair.get((m, l), 0) - s * t * w
    need(mass == WHOLE and count == 10473 and area2 == 2556288, "path census")
    need(rat(second, 32 * WHOLE) == rat(2942, 81), "second moment")
    return mean, shift, pair, square, taylor, scalar, quart, third


# ------------------------------------------------------------------ symmetry
def symmetries():
    """signed permutations of links and constraint rows generated by the transverse symmetries and the mirror x0 -> 3 - x0"""
    def lift(f, axis, flip):
        p, s = [0] * N, [1] * N
        for i, (x, a) in enumerate(LINKS):
            y, b = f(x), axis(a)
            if flip == a:
                y = move(y, b, -1)
                s[i] = -1
            p[i] = AT[y, b]
        return tuple(p), tuple(s)

    def negate(j):
        return lift(lambda x: x[:j] + (-x[j],) + x[j + 1:], lambda a: a, j)

    def swap(i, j):
        def f(x):
            y = list(x)
            y[i], y[j] = y[j], y[i]
            return tuple(y)
        return lift(f, lambda a: j if a == i else i if a == j else a, None)
    gens = [negate(1), negate(2), negate(3), swap(1, 2), swap(2, 3), lift(lambda x: (3 - x[0],) + x[1:], lambda a: a, 0)]
    group = [(tuple(range(N)), (1,) * N)]
    seen = set(group)
    for p, s in group:
        for q, t in gens:
            new = tuple(q[i] for i in p), tuple(a * t[i] for a, i in zip(s, p))
            if new not in seen:
                seen.add(new)
                group.append(new)
    need(len(group) == 96, "window group")
    return group


def constraint_rows(mean):
    """the mean row over WHOLE, then the flat divergence at the 160 noncentral sites"""
    rows = [{l: c for l, c in enumerate(mean) if c}]
    for x in SITES:
        if x == centre(x):
            continue
        row = {}
        for a in AX:
            for z, s in ((x, 1), (move(x, a, -1), -1)):
                if (z, a) in AT and not CROSS[AT[z, a]]:
                    row[AT[z, a]] = s
        rows.append(row)
    return rows


def row_action(group, rows):
    where = {frozenset(r.items()): k for k, r in enumerate(rows)}
    out = []
    for p, s in group:
        q, t = [], []
        for r in rows:
            image = {p[l]: c * s[l] for l, c in r.items()}
            k = where.get(frozenset(image.items()))
            if k is None:
                k = where[frozenset((l, -c) for l, c in image.items())]
                t.append(-1)
            else:
                t.append(1)
            q.append(k)
        out.append((tuple(q), tuple(t)))
    return out


def square_action(group):
    where = {frozenset(r): k for k, r in enumerate(RING)}
    out = []
    for p, s in group:
        q, t = [], []
        for r in RING:
            k = where[frozenset(p[l] for l in r)]
            sign = {l: c for l, c in zip(RING[k], SIGN)}
            o = {sign[p[l]] * s[l] * c for l, c in zip(r, SIGN)}
            need(len(o) == 1, "oriented square")
            q.append(k)
            t.append(o.pop())
        out.append((q, t))
    return out


def block_group():
    """symmetries of one block, as signed permutations of its internal links"""
    index = {LINKS[i]: k for k, i in enumerate(BLOCK)}
    gens = []
    for j in AX:
        p, s = [], []
        for x, a in (LINKS[i] for i in BLOCK):
            y = x[:j] + (-x[j],) + x[j + 1:]
            p.append(index[(move(y, a, -1) if a == j else y), a])
            s.append(-1 if a == j else 1)
        gens.append((tuple(p), tuple(s)))
    for j in (0, 1, 2):
        p = []
        for x, a in (LINKS[i] for i in BLOCK):
            y = x[:j] + (x[j + 1], x[j]) + x[j + 2:]
            p.append(index[y, j + 1 if a == j else j if a == j + 1 else a])
        gens.append((tuple(p), (1,) * len(BLOCK)))
    group = [(tuple(range(len(BLOCK))), (1,) * len(BLOCK))]
    seen = set(group)
    for p, s in group:
        for q, t in gens:
            new = tuple(q[i] for i in p), tuple(a * t[i] for a, i in zip(s, p))
            if new not in seen:
                seen.add(new)
                group.append(new)
    need(len(group) == 384, "block group")
    ends = (index[(0, 0, 0, 0), 0], index[(-1, 0, 0, 0), 0])
    small = [g for g in group if all(g[0][e] == e for e in ends)]
    need(len(small) == 48, "transverse group")
    return group, small


BLOCK = [i for i, (x, a) in enumerate(LINKS) if not CROSS[i] and x[0] <= 1]


def mirror_block():
    p, s = [], []
    for x, a in (LINKS[i] for i in BLOCK):
        y = (3 - x[0],) + x[1:]
        p.append(AT[(move(y, 0, -1) if a == 0 else y), a])
        s.append(-1 if a == 0 else 1)
    return p, s


# ------------------------------------------------------------------ tables: one number per orbit
def orbit_matrix(size, group, numbers, height=None, left=None):
    """symmetric matrix (left is None) or rectangular matrix with left action, constant on orbits of a signed action"""
    rows = size if left is None else height
    m = [[None] * size for _ in range(rows)]
    for i in range(rows):
        for j in range(i if left is None else 0, size):
            if m[i][j] is not None:
                continue
            image, clash = {}, False
            for k, (p, s) in enumerate(group):
                q, t = (p, s) if left is None else left[k]
                a, b, c = q[i], p[j], t[i] * s[j]
                if left is None and a > b:
                    a, b = b, a
                if image.setdefault((a, b), c) != c:
                    clash = True
            v = 0 if clash else next(numbers)
            for (a, b), c in image.items():
                m[a][b] = v * c
                if left is None:
                    m[b][a] = v * c
    return m


def unpack(text):
    """three digits per entry, shifted by half the range"""
    value = {c: k for k, c in enumerate(DIG)}
    t = [value[c] for c in text]
    need(len(t) % 3 == 0, "table row")
    for k in range(0, len(t), 3):
        yield (t[k] * ROW + t[k + 1]) * ROW + t[k + 2] - ROW * ROW * ROW // 2


def splitting(group, scale, text):
    """S_ij = d_i d_j r_ij // 100000 with |r_ij| <= 100000; scale lists d_i"""
    r = orbit_matrix(N, group, unpack(text))
    return [[scale[i] * scale[j] * r[i][j] // 100000 for j in range(i + 1)] for i in range(N)]


# ------------------------------------------------------------------ positivity by an integer square root with controlled remainder
def isqrt(v):
    need(v > 0, "pivot")
    x = 1 << ((v.bit_length() + 1) // 2)
    while True:
        y = (x + v // x) // 2
        if y >= x:
            return x
        x = y


def hermitian(real, imag, slack, less_by=0):
    """real[i][j], imag[i][j] for j <= i.  True only if real + i imag - less_by - slack is positive semidefinite."""
    n = len(real)
    lr, li, piv = [], [], []
    room = [0] * n
    spare = slack * LIFT
    for i in range(n):
        a, b, ri, ii = [], [], real[i], imag[i]
        for j in range(i):
            c, d = lr[j], li[j]
            x = ri[j] * LIFT - sum(map(mul, a, c)) - sum(map(mul, b, d))
            y = ii[j] * LIFT - sum(map(mul, b, c)) + sum(map(mul, a, d))
            q = piv[j]
            u, v = near(x, q), near(y, q)
            a.append(u)
            b.append(v)
            e = abs(x - u * q) + abs(y - v * q)
            room[i] += e
            room[j] += e
        t = (ri[i] - less_by) * LIFT - 2 * spare - sum(map(mul, a, a)) - sum(map(mul, b, b))
        if t <= 0:
            return False
        piv.append(isqrt(t))
        lr.append(a)
        li.append(b)
    return max(room) <= spare


def factor(m, sign, other, spare, room, offset):
    """lower square root of (m + sign * other), a real symmetric matrix given by rows j <= i"""
    rows, piv = [], []
    for i in range(len(m)):
        a, mi, oi = [], m[i], other[i]
        for j in range(i):
            x = (mi[j] + sign * oi[j]) * LIFT - sum(map(mul, a, rows[j]))
            u = near(x, piv[j])
            a.append(u)
            e = abs(x - u * piv[j])
            room[offset + i] += e
            room[offset + j] += e
        t = (mi[i] + sign * oi[i]) * LIFT - 2 * spare - sum(map(mul, a, a))
        if t <= 0:
            return None
        piv.append(isqrt(t))
        rows.append(a)
    return rows, piv


def solve(rows, piv, line, room, here, offset):
    a = []
    for j, v in enumerate(line):
        x = v * LIFT - sum(map(mul, a, rows[j]))
        u = near(x, piv[j])
        a.append(u)
        e = abs(x - u * piv[j])
        room[here] += e
        room[offset + j] += e
    return a


def sector(s, m1, m2, kz, ny, t, slack):
    """[[S - t M1, 0, *], [0, S - t M2, *], [K/2 row, N row, S + t M2]] - slack >= 0; kz, ny hold the rows of the third block"""
    n = len(s)
    room = [0] * (3 * n)
    spare = slack * LIFT
    top = factor(s, -t, m1, spare, room, 0)
    mid = top and factor(s, -t, m2, spare, room, n)
    if not mid:
        return False
    whole, piv = [], []
    for i in range(n):
        a = solve(top[0], top[1], kz[i], room, 2 * n + i, 0) + solve(mid[0], mid[1], ny[i], room, 2 * n + i, n)
        si, mi = s[i], m2[i]
        for j in range(i):
            x = (si[j] + t * mi[j]) * LIFT - sum(map(mul, a, whole[j]))
            u = near(x, piv[j])
            a.append(u)
            e = abs(x - u * piv[j])
            room[2 * n + i] += e
            room[2 * n + j] += e
        v = (si[i] + t * mi[i]) * LIFT - 2 * spare - sum(map(mul, a, a))
        if v <= 0:
            return False
        piv.append(isqrt(v))
        whole.append(a)
    return max(room) <= spare


# ------------------------------------------------------------------ the free parameters
def read_table(path):
    table = {}
    with open(path, "r", encoding="ascii") as f:
        for line in f:
            if line[0] == "#":
                continue
            name, _, rest = line.rstrip("\n").partition("|")
            table[name] = rest
    return table


def ints(text):
    return [int(t) for t in text.split()]


def shares(table):
    """square and link shares over 10^6: every square inside a block lies in eight windows and its shares add up to one"""
    out = []
    for name, width in (("squares", 2), ("links", 1)):
        keys = sorted({key(x, (a, b)) for x, a, b in SQUARES}) if width == 2 else sorted({key(x, (a,)) for x, a in LINKS})
        t = dict(zip(keys, ints(table[name])))
        need(len(t) == len(keys), name)
        want = 10 ** 6 if width == 2 else 0
        for x in product((-1, 0, 1), repeat=4):
            for axes in combinations(AX, width):
                if any(x[a] == 1 for a in axes):
                    continue
                c = [2 * x[j] + (1 if j in axes else 0) for j in AX]
                tot = 0
                for m in AX:
                    rest = tuple(sorted(abs(c[j]) for j in AX if j != m))
                    tot += t[abs(c[m] - 3), rest] + t[abs(c[m] + 3), rest]
                need(tot == want if width == 2 else tot >= want, "partition of " + name)
        for k, v in t.items():
            if k[0] == 0:
                need(v == want if width == 2 else v >= 0, "face share")
            need(width == 1 or v >= 0, "square share")
        out.append(t)
    return out


def lending(numbers):
    """a form on the internal links of a block, invariant under the transverse group, whose eight images add up to zero"""
    group, small = block_group()
    n = len(BLOCK)
    base = orbit_matrix(n, small, numbers)
    seen, images = set(), []
    for p, s in group:
        k = (p[group_probe(0)], p[group_probe(1)])
        if k not in seen:
            seen.add(k)
            images.append((p, s))
    need(len(images) == 8, "eight windows")
    out = [[8 * v for v in r] for r in base]
    for p, s in images:
        for i in range(n):
            bi, pi, si = base[i], p[i], s[i]
            row = out[pi]
            for j in range(n):
                row[p[j]] -= si * s[j] * bi[j]
    tot = [[0] * n for _ in range(n)]
    for p, s in images:
        for i in range(n):
            oi, pi, si = out[i], p[i], s[i]
            row = tot[pi]
            for j in range(n):
                row[p[j]] += si * s[j] * oi[j]
    need(all(v == 0 for r in tot for v in r), "lending adds up to zero")
    full = [[0] * N for _ in range(N)]
    mp, ms = mirror_block()
    for i in range(n):
        for j in range(n):
            full[BLOCK[i]][BLOCK[j]] += out[i][j]
            full[mp[i]][mp[j]] += ms[i] * ms[j] * out[i][j]
    return full


def group_probe(k):
    """the two links of the window axis next to the centre, as positions inside the block"""
    return BLOCK.index(AT[((0, 0, 0, 0), 0) if k == 0 else ((-1, 0, 0, 0), 0)])


# ------------------------------------------------------------------ first-order forms
def curl_tensor():
    """over 4: coefficient of h_m . (a_i x a_j) in 2 (flat curl) . (first-order change), averaged over the four corners"""
    t = [[[0] * 4 for _ in range(4)] for _ in range(4)]
    src, tgt = (0, 1, 3, 0), (1, 2, 2, 3)
    for o in range(4):
        close = [i for i in range(4) if o in (src[i], tgt[i])]
        for i in range(4):
            if i in close:
                way = {i: 1 if tgt[i] == o else -1}
            else:
                k = [q for q in close if {src[q], tgt[q]} & {src[i], tgt[i]}][0]
                m = ({src[k], tgt[k]} & {src[i], tgt[i]}).pop()
                way = {i: 1 if tgt[i] == m else -1, k: 2 if tgt[k] == o else -2}
            for m, c in way.items():
                for j in range(4):
                    if j != i:
                        v = -c * SIGN[i] * SIGN[j]
                        t[m][i][j] += v
                        t[m][j][i] -= v
    return t


class Model:
    def __init__(s, table):
        s.rows, cost = strips()
        s.e = link_errors(cost)
        s.theta, tc = block_strips()
        s.turn, s.ee, s.ze = block_errors(s.theta, tc)
        s.group = symmetries()
        keys = [key(x, (a,)) for x, a in LINKS]
        order = sorted(set(keys))

        def spread(name):
            t = dict(zip(order, ints(table[name])))
            need(len(t) == len(order) and min(t.values()) > 0, name)
            return [t[k] for k in keys]
        s.amp, s.edge, s.lend = spread("amplitudes"), spread("edges"), spread("lends")
        s.words = list(paths())
        s.mean, s.shift, s.pair, s.square, s.taylor, s.scalar, s.quart, s.third = path_data(s.words, s.e, s.amp)
        s.lam = constraint_rows(s.mean)
        s.rowact = row_action(s.group, s.lam)
        s.sqact = square_action(s.group)
        s.check_symmetry()
        s.share, s.tau = shares(table)
        s.sq = [s.share[key(x, (a, b))] for x, a, b in SQUARES]
        s.y = orbit_matrix(N, s.group, iter(ints(table["multipliers"])), len(s.lam), s.rowact)
        s.q = lending(iter(ints(table["lending"])))
        s.de = [[0] * N for _ in range(N)]
        for k in range(1, len(s.lam)):
            for i, c in s.lam[k].items():
                yk, row = s.y[k], s.de[i]
                for j in range(N):
                    row[j] += c * yk[j]
        s.kk = [[a + b for a, b in zip(u, v)] for u, v in zip(s.de, s.q)]
        r = ints(table["reference"])                     # r = numerator, denominator
        s.r = rat(r[0], r[1])
        goal = rat(1, 100)
        need(less(goal, s.r), "reference share")
        kappa = rat(113, 100)                            # second reading of Review 131, section 1: valid through 1/30
        need(INV >= 30, "return constant")
        s.f = plus(rat(1), (-s.r[0], s.r[1]), rat(-1, 2 * INV * INV))
        need(s.f[0] > 0, "form share")
        s.m = times(goal, s.r, inverse(plus(s.r, (-goal[0], goal[1]))), rat(24, INV * INV), kappa, kappa)
        # sharper bound of the multiplier (SHARPER-MULTIPLIER.md, read by nobody else yet):
        # (54 d + 99 d D + 24 d D^2) / (1 - (2 e + 2 e q + q^2 / 2)),  D = 101 d / 100,  e = 1057 D^2 / 54,  q = 2 e / (2 - 3 e)
        big = rat(101, 100 * INV)
        e = times(rat(1057, 54), big, big)
        q = times(rat(2), e, inverse(plus(rat(2), times(rat(-3), e))))
        lose = plus(times(rat(2), e), times(rat(2), e, q), times(rat(1, 2), q, q))
        s.mu = times(rat(1, INV), plus(rat(54), times(rat(99), big), times(rat(24), big, big)), inverse(plus(rat(1), (-lose[0], lose[1]))))
        s.delta = rat(1, INV)
        s.face = rat(INV + 2, INV * INV)                   # delta + 2 delta^2
        s.step = rat(101, 100 * INV)
        classes, s.orbits = {}, []
        for r in range(P):
            if r in classes:
                continue
            image = {}
            for g, (q, t) in enumerate(s.sqact):
                image.setdefault(q[r], g)
            for k in image:
                classes[k] = len(s.orbits)
            s.orbits.append((r, sorted(image.values()), [g for g, (q, _) in enumerate(s.sqact) if q[r] == r]))
        need(len(s.orbits) == 15 and sum(len(o[1]) for o in s.orbits) == P, "square classes")
        s.cls = [classes[r] for r in range(P)]
        s.uu = ints(table["curls"])
        s.root = ints(table["mean amplitude"])[0]
        need(len(s.uu) == 15 and min(s.uu) > 0 and s.root > 0, "curl amplitudes")

    def check_symmetry(s):
        for (p, g), (q, t), (rq, rt) in zip(s.group, s.sqact, s.rowact):
            for i in range(N):
                need({q[r]: c * t[r] * g[i] for r, c in s.rows[i].items()} == s.rows[p[i]], "strip symmetry")
                need({q[r]: c * t[r] for r, c in s.turn[i].items()} == s.turn[p[i]], "rotation symmetry")
                a = {p[l]: c * g[l] * g[i] * rt[0] for l, c in s.shift[i].items() if c}
                need(a == {l: c for l, c in s.shift[p[i]].items() if c}, "transport symmetry")
                need(s.e[p[i]] == s.e[i] and s.ee[p[i]] == s.ee[i] and s.ze[p[i]] == s.ze[i], "allowance symmetry")

    def plaquette(s, r):
        """the antisymmetric form multiplied by F_r, over UNIT, lower triangle"""
        fn, fd = s.f
        t4 = curl_tensor()
        col = [row.get(r, 0) for row in s.rows]
        num = {}
        for k, ring in enumerate(RING):
            for m in range(4):
                c = col[ring[m]]
                if c:
                    c *= s.sq[k]
                    for i in range(4):
                        for j in range(4):
                            v = t4[m][i][j]
                            if v and ring[i] > ring[j]:
                                e = ring[i], ring[j]
                                num[e] = num.get(e, 0) + c * v
        den = fd * 10 ** 6 * WS * 4
        a = [[0] * (i + 1) for i in range(N)]
        for (i, j), v in num.items():
            a[i][j] += near(v * fn * UNIT, den)
        ring = RING[r]
        for i in range(4):
            j = (i + 1) % 4
            v = SIGN[i] * SIGN[j] * s.sq[r] * (UNIT // (2 * 10 ** 6))
            x, y = ring[i], ring[j]
            if x > y:
                a[x][y] += v
            else:
                a[y][x] -= v
        e0 = [sum(c * col[l] for l, c in s.shift[i].items() if col[l]) for i in range(N)]
        tt = [t.get(r, 0) for t in s.turn]
        y0, d0, d1 = s.y[0], WS * WHOLE * 10 ** 6, WS * 10 ** 6
        for i in range(N):
            ai, ei, ti, yi, ki = a[i], e0[i], tt[i], y0[i], s.kk[i]
            for j in range(i):
                v = ei * y0[j] - yi * e0[j]
                if v:
                    ai[j] += near(v * UNIT, d0)
                v = 0
                if ti:
                    v = ti * ki[j]
                if tt[j]:
                    v -= tt[j] * s.kk[j][i]
                if v:
                    ai[j] += near(v * UNIT, d1)
        return a

    def multiplier(s):
        p, q = times(s.mu, rat(UNIT, WHOLE))
        return [[near(s.pair.get((i, j), 0) * p, q) for j in range(i)] + [0] for i in range(N)]

    def insertion(s, r):
        """mu delta times the pair-insertion map for unit F_r along e_3: M1, M2 (lower), K/2 and N as rows of the third block"""
        col = [row.get(r, 0) for row in s.rows]
        m1, m2, k2, nn = {}, {}, {}, {}
        for word, w, _ in s.words:
            c = [0] * (len(word) + 1)                    # weight of an insertion after j letters, over 2 WS
            for i, (l, t) in enumerate(word):
                if col[l]:
                    c[i] += t * col[l]
                    c[i + 1] += t * col[l]
            if not any(c):
                continue
            run = [0]
            for v in c:
                run.append(run[-1] + v)
            tot = run[-1]
            for i, (l, t) in enumerate(word):
                for j in range(i, len(word)):
                    m, o = word[j]
                    g = t * o * w
                    if i == j:
                        m1[l, l] = m1.get((l, l), 0) - 2 * tot * g
                        m2[l, l] = m2.get((l, l), 0) - 2 * tot * g
                        continue
                    suf, pre = run[i + 1], tot - run[j + 1]
                    spl = tot - suf - pre
                    for e in ((l, m), (m, l)):
                        m1[e] = m1.get(e, 0) - 2 * tot * g
                        m2[e] = m2.get(e, 0) - 2 * (pre + suf - spl) * g
                    nn[l, m] = nn.get((l, m), 0) - 2 * (pre + suf - spl) * g
                    nn[m, l] = nn.get((m, l), 0) + 2 * (pre + suf - spl) * g
                    k2[l, m] = k2.get((l, m), 0) + 4 * (pre - spl - suf) * g
                    k2[m, l] = k2.get((m, l), 0) + 4 * (suf - spl - pre) * g
        # all over 4 WS WHOLE; add (sum_l m_l s_l) E|W|^2, which is over WS WHOLE WHOLE
        mr = sum(c * col[l] for l, c in enumerate(s.mean))
        p, q = times(s.mu, s.delta, rat(UNIT, 4 * WS * WHOLE))
        p2, q2 = times(s.mu, s.delta, rat(UNIT, WS * WHOLE * WHOLE))

        def low(t):
            return [[near(t.get((i, j), 0) * p, q) + near(mr * s.square.get((i, j), 0) * p2, q2) for j in range(i + 1)] for i in range(N)]
        # third block rows: x-z entries are K_{z x}/2, x-y entries are N_{x y}
        kz = [[near(k2.get((j, i), 0) * p, 2 * q) for j in range(N)] for i in range(N)]
        ny = [[near(nn.get((i, j), 0) * p, q) for j in range(N)] for i in range(N)]
        return low(m1), low(m2), kz, ny

    # -------------------------------------------------------------- everything of second order, and the returns
    def corner(s, r):
        """error of F at the four corners shared by ring links (0,1), (1,2), (2,3), (3,0), over 8"""
        x, a, b = SQUARES[r]
        dv = [D4[l] for l in RING[r]]
        two = [2 * (dv[i] + dv[(i + 1) % 4]) for i in range(4)]
        if a == 0 and x[0] == 1:
            return [t + middle4(r) for t in two]
        at = [move(x, a), move(move(x, a), b), move(x, b), x]
        far = [min(abs(y[0] - 1), abs(y[0] - 2)) + sum(abs(t) for t in y[1:]) for y in at]
        c = far.index(min(far))
        m = [(c + 1) % 4, (c + 3) % 4]
        least = min(two[m[0]], two[m[1]])
        return [two[i] if i in m else least for i in range(4)]

    def charges(s):
        """returns G0 = all other charges, over BIG, as (diagonal, list of coefficient * row * row)"""
        diag = [0] * N
        ones = []
        v = s.amp
        d2, dd, ds = times(s.delta, s.delta), times(s.step, s.step), times(s.delta, s.step)
        fn, fd = s.f

        def put(i, coef, num, den):
            """coef (rational) * num / den, rounded up"""
            diag[i] += up(coef[0] * num * BIG, coef[1] * den)
        for r, ring in enumerate(RING):
            share = rat(s.sq[r], 10 ** 6)
            dv, u, tot = [D4[l] for l in ring], s.uu[s.cls[r]], 0
            for i in range(4):
                j, k, l = (i + 1) % 4, (i + 3) % 4, ring[i]
                c = up((2 * dv[i] * dv[i] + (dv[i] + 2 * dv[j]) * (dv[i] + 2 * dv[j]) + (dv[i] + 2 * dv[k]) * (dv[i] + 2 * dv[k])) * dd[0] * BIG, 128 * dd[1])
                c += up(s.e[ring[j]] + s.e[ring[k]], 2)
                tot += c * v[l]
                put(l, times(share, (fn, fd), rat(c, BIG)), u, v[l])
            ones.append((up(tot * fn * s.sq[r], u * fd * 10 ** 6), {l: t for l, t in zip(ring, SIGN)}, 1))
            cor = s.corner(r)
            for i in range(4):
                j, o = (i + 1) % 4, (i + 2) % 4
                a = times(share, plus(times(ds, rat(2 * dv[i] + 2 * dv[j] + cor[i], 8)), d2), rat(1, 2))
                put(ring[i], a, v[ring[j]], v[ring[i]])
                put(ring[j], a, v[ring[i]], v[ring[j]])
                put(ring[i], times(share, d2), v[ring[o]], v[ring[i]])
        # pair term beyond first order
        for i in range(N):
            put(i, times(s.mu, dd, rat(1, 32 * WHOLE)), s.quart[i], v[i])
            put(i, times(s.mu, rat(1, BIG * WHOLE)), s.third[i], v[i])
        loose = rat(sum(abs(c) * e for c, e in zip(s.mean, s.e)), WHOLE * BIG)
        w = times(s.mu, plus(times(rat(2942, 81), dd), loose))
        s.wide = up(w[0] * BIG, w[1])                      # times E|W|^2
        # mean row
        low = plus(rat(1), times(rat(-2556288, 2 * WHOLE), d2))
        tot = 0
        for i in range(N):
            a = plus(times(rat(s.taylor[i], 32 * WHOLE), dd), rat(sum(abs(c) * s.e[l] for l, c in s.shift[i].items()), WHOLE * BIG),
                     times(rat(20, 3), d2, inverse(low), rat(s.scalar[i], 400 * WHOLE)))
            a = up(a[0] * BIG, a[1])
            tot += a * v[i]
            put(i, rat(a, BIG), s.root, v[i])
        ones.append((up(tot, s.root), {j: t for j, t in enumerate(s.y[0]) if t}, 10 ** 12))
        # block rows, lending, return, corner squares
        for i, (x, a) in enumerate(LINKS):
            if CROSS[i]:
                c = sum(1 for j in (1, 2, 3) if abs(x[j]) == 1)
                put(i, s.face, c, 1)                       # squares across two faces, Theorem W+ of Review 130 for one square
                continue
            put(i, s.m, 1, 8)
            put(i, rat(s.ee[i], BIG), s.edge[i] + s.lend[i], v[i])
            diag[i] += up(s.ze[i] * sum(abs(q) * z * t for q, z, t in zip(s.q[i], s.ze, v) if q), BIG * v[i] * 10 ** 6)
        s.quad = []                                        # dense rows: coefficient over BIG, row over 10^6
        for i in range(N):
            if not CROSS[i]:
                s.quad.append((up(s.ee[i] * v[i], s.edge[i]), s.de[i]))
                s.quad.append((up(s.ee[i] * v[i], s.lend[i]), s.q[i]))
        return diag, ones

    def window(s, plaquettes, multiplier, pairs):
        """lower triangle of the final matrix over UNIT; rounding stays far below the reserve of the last test"""
        g = [[0] * (i + 1) for i in range(N)]
        fn, fd = s.f
        for r, ring in enumerate(RING):
            for a, x in zip(SIGN, ring):
                for b, y in zip(SIGN, ring):
                    if y <= x:
                        g[x][y] += a * b * s.sq[r]
        g = [[near(t * fn * UNIT, fd * 10 ** 6) if t else 0 for t in row] for row in g]
        tau = [s.tau[key(x, (a,))] for x, a in LINKS]
        y0 = s.y[0]
        for i in range(N):
            gi, qi, di, mi = g[i], s.q[i], s.de[i], s.mean[i]
            for j in range(i + 1):
                gi[j] += (qi[j] + di[j] + s.de[j][i]) * (UNIT // 10 ** 6)
                t = mi * y0[j] + s.mean[j] * y0[i]
                if t:
                    gi[j] += near(t * UNIT, WHOLE * 10 ** 6)
            gi[i] -= tau[i] * (UNIT // 10 ** 6)
        diag, ones = s.charges()
        big = [[0] * (i + 1) for i in range(N)]
        for c, row, den in ones:
            items = sorted(row.items())
            for i, a in items:
                for j, b in items:
                    if j <= i:
                        big[i][j] += c * a * b // den if den == 1 else near(c * a * b, den)
        for (i, j), t in s.square.items():
            if j <= i:
                big[i][j] += near(s.wide * t, WHOLE)
        cols = list(zip(*[row for _, row in s.quad]))
        coef = [c for c, _ in s.quad]
        for i in range(N):
            left = list(map(mul, coef, cols[i]))
            for j in range(i + 1):
                big[i][j] += near(sum(map(mul, left, cols[j])), 10 ** 12)
        for i in range(N):
            for j in range(i + 1):
                g[i][j] -= near(big[i][j] * UNIT, BIG)
            g[i][i] -= up(diag[i] * UNIT, BIG)
        acc = [[0] * N for _ in range(N)]
        for (r, images, _), a, b in zip(s.orbits, plaquettes, pairs):
            for i in range(N):
                a[i] = [x + INV * y for x, y in zip(a[i], b[i])]       # plaquette splittings carry the factor 1/INV
            for k in images:
                p, t = s.group[k]
                for i in range(N):
                    pi, ti, ai = p[i], t[i], a[i]
                    row = acc[pi]
                    for j in range(i + 1):
                        row[p[j]] += ti * t[j] * ai[j]
        for i in range(N):
            for j in range(i + 1):
                t = acc[i][i] if i == j else acc[i][j] + acc[j][i]
                g[i][j] -= near(t, INV) + multiplier[i][j]
        return g


def main(path, quick=False):
    """quick skips the splittings; it exists for damage tests only and never prints PASS"""
    table = read_table(path)
    model = Model(table)
    print("GEOMETRY links=%d squares=%d classes=%d words=%d" % (N, P, len(model.orbits), len(model.words)))
    zero = [[0] * (i + 1) for i in range(N)]
    plaq, pairs = [], []
    need(4 * N < min(ROOM.values()), "rounding of one row of a first-order form")
    for k, (r, images, stab) in enumerate(model.orbits):
        group = [model.group[g] for g in stab]
        s = splitting(group, ints(table["scale plaquette %d" % k]), table["plaquette %d" % k])
        if not quick:
            need(hermitian(s, model.plaquette(r), ROOM["plaquette"]), "plaquette splitting %d" % k)
        plaq.append(s)
        s = splitting(group, ints(table["scale pair %d" % k]), table["pair %d" % k])
        if not quick:
            m1, m2, kz, ny = model.insertion(r)
            need(sector(s, m1, m2, kz, ny, 1, ROOM["pair"]) and sector(s, m1, m2, kz, ny, -1, ROOM["pair"]), "pair splitting %d" % k)
        pairs.append(s)
        if not quick:
            print("CLASS %d squares=%d splittings accepted" % (k, len(images)))
    m = splitting(model.group, ints(table["scale multiplier"]), table["multiplier"])
    need(quick or hermitian(m, model.multiplier(), ROOM["plaquette"]), "multiplier splitting")
    if not quick:
        print("MULTIPLIER splitting accepted")
    g = model.window(plaq, m, pairs)
    surplus = ints(table["surplus"])[0]                    # over UNIT, per |a|^2 on every window link
    need(hermitian(g, zero, ROOM["window"], surplus), "window")
    print("WINDOW positive with surplus %d/%d on every link of every window" % (surplus, UNIT))
    if quick:
        print("NOT A CERTIFICATE: the splittings were not tested")
        return
    print("PASS angle 1/%d, reference share %d/%d, return charge %d/%d, two-face charge %d/%d, target 1/100" % ((INV,) + model.r + model.m + model.face))


if __name__ == "__main__":
    sys.stdout.reconfigure(line_buffering=True)
    main(sys.argv[1], sys.argv[2:] == ["--window-only"])
