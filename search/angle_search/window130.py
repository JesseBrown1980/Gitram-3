#!/usr/bin/env python3
"""Review 130: the window inequality of Review 129, carried to delta = 1/90 by cancelling retraced links first.

A path that passes a link and at once returns over it contributes the factor U(t) U(t)^-1 = 1 for every value
of the variation parameter t.  Deleting such pairs changes neither the holonomy nor its first two derivatives,
but it shortens the words to which the transport error bounds are applied.  The idea and the table of parameters
are the second reader's.  This program is the one of Review 129 with that change; the certificate is

    (1 - delta^2/2 - rho) * shares of |curl a|^2  +  KG |div a|^2  +  KL |mean a|^2
        -  explicit error terms  -  shares of the Wilson loss  -  (multiplier bound) * |pair form|  >  0

for every complex vector a on the 459 links of two neighbouring blocks, with delta = 1/90 and rho = 2/5.
Integers only; standard library only; run with -I -B.
"""
import hashlib
import struct
from itertools import combinations, permutations, product

AX = (0, 1, 2, 3)
BOX = list(product((-1, 0, 1), repeat=4))
WHOLE = 46656                                  # 81 * 24 * 24, common denominator of the path weights
DELTA = (1, 90)
STRETCH = (101, 100)                           # frame angles are at most dev * delta * 101/100
SCALE = 10 ** 7                                # matrix entries are rounded to integers over SCALE

# Squares and links are named by twice their centre: distance to the mid-plane along the window axis,
# then the sorted transverse distances.  Every share is an integer over 10000.
UNIT = 10000
FULL = {
    "margin": 1,
    "mean": 744,
    "squares": {
        (0, (0, 0, 1)): (10000, 12),
        (0, (0, 1, 2)): (10000, 4),
        (0, (1, 2, 2)): (10000, 2),
        (1, (0, 1, 1)): (2412, 20),
        (1, (1, 1, 2)): (3028, 20),
        (2, (0, 0, 1)): (1834, 20),
        (2, (0, 1, 2)): (1755, 20),
        (2, (1, 2, 2)): (1320, 10),
        (3, (0, 1, 1)): (1294, 20),
        (3, (1, 1, 2)): (1189, 10),
        (4, (0, 0, 1)): (578, 20),
        (4, (0, 1, 2)): (526, 20),
        (4, (1, 2, 2)): (274, 10),
        (5, (0, 1, 1)): (648, 10),
        (5, (1, 1, 2)): (378, 10),
    },
    "links": {
        (0, (0, 0, 0)): 691,
        (0, (0, 0, 2)): 691,
        (0, (0, 2, 2)): 691,
        (0, (2, 2, 2)): 691,
        (1, (0, 0, 1)): 2237,
        (1, (0, 1, 2)): 2157,
        (1, (1, 2, 2)): 2652,
        (2, (0, 0, 0)): 3256,
        (2, (0, 0, 2)): -2080,
        (2, (0, 2, 2)): -3033,
        (2, (2, 2, 2)): -4289,
        (3, (0, 0, 1)): -494,
        (3, (0, 1, 2)): 537,
        (3, (1, 2, 2)): 429,
        (4, (0, 0, 0)): 398,
        (4, (0, 0, 2)): -1089,
        (4, (0, 2, 2)): -1345,
        (4, (2, 2, 2)): -1768,
        (5, (0, 0, 1)): -526,
        (5, (0, 1, 2)): -52,
        (5, (1, 2, 2)): -403,
    },
    "divergence": {
        (1, (0, 0, 0)): 11124,
        (1, (0, 0, 2)): 4361,
        (1, (0, 2, 2)): 3028,
        (1, (2, 2, 2)): 2806,
        (3, (0, 0, 2)): 2162,
        (3, (0, 2, 2)): 1805,
        (3, (2, 2, 2)): 1599,
        (5, (0, 0, 0)): 1851,
        (5, (0, 0, 2)): 1492,
        (5, (0, 2, 2)): 1299,
        (5, (2, 2, 2)): 1335,
    },
}


def need(ok, what):
    if not ok:
        raise ValueError(what)


def shift(x, a, n=1):
    y = list(x)
    y[a] += n
    return tuple(y)


def up(p, q):
    return -((-p) // q)


def near(p, q):
    """p/q to the nearest integer, odd under change of sign."""
    s = 1 if p >= 0 else -1
    return s * ((2 * abs(p) + q) // (2 * q))


def common(numbers):
    out = 1
    for n in numbers:
        a, b = out, n
        while b:
            a, b = b, a % b
        out = out * n // a
    return out


# ------------------------------------------------------------------ the window: blocks at 0 and 3 e_0
SITES = [(s + 3 * b,) + r for b in (0, 1) for s in (-1, 0, 1) for r in product((-1, 0, 1), repeat=3)]
INSIDE = set(SITES)
LINKS = [(x, a) for x in SITES for a in AX if shift(x, a) in INSIDE]
AT = {l: n for n, l in enumerate(LINKS)}
N = len(LINKS)
SQUARES = [(x, a, b) for x in SITES for a, b in combinations(AX, 2) if shift(shift(x, a), b) in INSIDE]


def key(x, axes):
    c = [2 * x[j] + (1 if j in axes else 0) for j in AX]
    return abs(c[0] - 3), tuple(sorted(abs(t) for t in c[1:]))


def crosses(x, a):
    return a == 0 and x[0] == 1


def quarter(x, a):
    """Four times the frame deviation of a link, in units of the angle: twice the transverse distance to the midpoint."""
    return (0 if a == 0 else abs(2 * x[0] - 3)) + sum(abs(2 * x[j]) for j in (1, 2, 3) if j != a)


DEV = [quarter(x, a) for x, a in LINKS]


# ------------------------------------------------------------------ rows with their error terms
def curl_rows():
    """Per square: the signed row and the diagonal error bound, times 64."""
    out = []
    for x, a, b in SQUARES:
        ring = [AT[x, a], AT[shift(x, a), b], AT[shift(x, b), a], AT[x, b]]
        row = dict(zip(ring, (1, 1, -1, -1)))
        error = {l: 0 for l in ring}
        for c in range(4):
            # reference corner c: ring[c-1], ring[c] touch it, ring[c-2], ring[c+1] continue them
            size = {}
            for close, far in ((ring[c - 1], ring[c - 2]), (ring[c], ring[(c + 1) % 4])):
                size[close] = DEV[close]
                size[far] = 2 * DEV[close] + DEV[far]
            total = sum(size.values())
            for l, v in size.items():
                error[l] += total * v
        out.append((key(x, (a, b)), row, error))
    return out


def divergence_rows():
    """Per noncentral site: the signed row over internal links and the diagonal error bound, times 16."""
    out = []
    for x in SITES:
        if x in ((0, 0, 0, 0), (3, 0, 0, 0)):
            continue
        row = {}
        for a in AX:
            if (x, a) in AT and not crosses(x, a):
                row[AT[x, a]] = 1
            back = shift(x, a, -1)
            if (back, a) in AT and not crosses(back, a):
                row[AT[back, a]] = -1
        total = sum(DEV[l] for l in row)
        out.append((key(x, ()), row, {l: total * DEV[l] for l in row}))
    return out


def paths():
    """Every sampled path centre -> centre: links, signs, weight over 46656, number of squares to the straight path."""
    for z in BOX:
        orders = list(permutations([a for a in AX if z[a]]))
        w = 24 // len(orders)
        w *= w
        side = [b for b in (1, 2, 3) if z[b]]

        def height(order, b):
            return z[0] if z[0] and order.index(0) < order.index(b) else 0
        for left in orders:
            for right in orders:
                x, word = (0, 0, 0, 0), []
                for a, s in [(a, z[a]) for a in left] + [(0, 1)] * 3 + [(a, -z[a]) for a in reversed(right)]:
                    if s == 1:
                        word.append((AT[x, a], 1))
                        x = shift(x, a)
                    else:
                        x = shift(x, a, -1)
                        word.append((AT[x, a], -1))
                need(x == (3, 0, 0, 0), "path endpoint")
                swaps = sum(1 for b, c in combinations(side, 2)
                            if (left.index(b) < left.index(c)) != (right.index(b) < right.index(c)))
                area = swaps + sum(abs(3 + height(right, b) - height(left, b)) for b in side)
                yield word, w, area


def cancelled(word):
    """Delete neighbouring passages of one link in opposite directions until none is left."""
    out = []
    for l, s in word:
        if out and out[-1] == (l, -s):
            out.pop()
        else:
            out.append((l, s))
    return out


def path_forms(cancel=True):
    """Mean row, link errors of the mean constraint, pair form and its error, all from the full path list."""
    mean = [0] * N                               # over WHOLE
    carry = [0] * N                              # over 8 * WHOLE
    second = [0] * N                             # over 3 * WHOLE
    pair = {}                                    # antisymmetric, over WHOLE
    rough = {}                                   # symmetric, over 24 * WHOLE
    mass = first = square = count = changed = dropped = 0
    for word, w, area in paths():
        mass += w
        count += 1
        first += w * area
        square += w * area * area
        if cancel:
            short = cancelled(word)
            changed += len(short) != len(word)
            dropped += len(word) - len(short)
            word = short
        dev = [DEV[l] for l, _ in word]
        whole = 2 * sum(dev)
        before, run = [], 0
        for d in dev:
            before.append(2 * run + d)
            run += d
        cost = [min(p, whole - p) for p in before]
        for i, (l, s) in enumerate(word):
            mean[l] += s * w
            carry[l] += w * min(whole, 2 * cost[i] + 8 * area)
            second[l] += w * (3 * area + 20)
            rough[l, l] = rough.get((l, l), 0) + w * (24 * area + 160)
            for j in range(i + 1, len(word)):
                m, t = word[j]
                pair[l, m] = pair.get((l, m), 0) + s * t * w
                pair[m, l] = pair.get((m, l), 0) - s * t * w
                r = w * (160 + min(3 * whole, 24 * area + 6 * cost[i] + 6 * cost[j]))
                rough[l, m] = rough.get((l, m), 0) + r
                rough[m, l] = rough.get((m, l), 0) + r
    need(mass == WHOLE and count == 10473, "path weights")
    need(3 * first == 20 * WHOLE and square == 2556288, "loop areas")
    pair = {k: v for k, v in pair.items() if v}
    return (mean, carry, second, pair, rough), (changed, dropped)


CURL = curl_rows()
DIVERGENCE = divergence_rows()
FORMS, CHANGED = path_forms()
PLAIN, _ = path_forms(False)


# ------------------------------------------------------------------ scalar constants
def scalars(delta):
    p, q = delta
    a, b = STRETCH
    # products in the frame mean differ by at most 12 swaps, so |M| >= 1 - 72 delta^2 =: r/q^2
    r = q * q - 72 * p * p
    need(r > 0, "frame mean")
    # deviations are at most 9/4.  chord c <= (9/4) delta q^2/r <= 1/20 and angle <= c (1 + c^2/12) <= c * 4801/4800
    need(9 * p * q * 20 <= 4 * r, "small chord")
    need(q * q * 4801 * b <= r * 4800 * a, "frame stretch")
    # |V| >= 1 - E n^2 delta^2 / 2, and |C - 1| <= |V - 1| / sqrt|V|
    v = 2 * WHOLE * q * q - 2556288 * p * p
    need(2 * WHOLE * q * q * b * b <= v * a * a, "mean stretch")
    # multiplier: (54 d + 180 d^2) / (1 - 7225 d^2 / 72)
    top, low = (54 * p * q + 180 * p * p) * 72, 72 * q * q - 7225 * p * p
    need(low > 0 and 30 * p <= q, "face estimate")
    return (top, low), (6 * p * q + 18 * p * p, q * q)


def face_counts():
    """Uniform variation of one face: 54 squares with one link of the face, and the transport loss of the other 54."""
    face = [t for t in product((-1, 0, 1), repeat=3)]
    outer = sum(1 for t in face for j in range(3) for s in (-1, 1) if not -1 <= t[j] + s <= 1)
    worst = 0
    for mu in AX:                                 # tree letters are taken in axis order; the mu letter is always present
        side = [a for a in AX if a != mu]
        loss = 0
        for t in face:
            for j in range(3):
                if t[j] < 1:
                    loss += 2 * (sum(1 for k in range(j + 1, 3) if t[k]) + (1 if mu > side[j] else 0))
        worst = max(worst, loss)
    need(outer == 54 and worst == 180, "face counts")


# ------------------------------------------------------------------ partition of unity
def partition(table, wanted, width):
    """Every internal square or link of a block lies in eight windows; its shares there must add up to at least wanted."""
    seen = set()
    for x in BOX:
        for axes in combinations(AX, width):
            if any(x[a] == 1 for a in axes):
                continue
            c = [2 * x[j] + (1 if j in axes else 0) for j in AX]
            total = 0
            for mu in AX:
                rest = tuple(sorted(abs(c[j]) for j in AX if j != mu))
                for d in (abs(c[mu] - 3), abs(c[mu] + 3)):
                    total += table[d, rest]
                    seen.add((d, rest))
            if width == 2:
                need(total == wanted, "square shares")
            else:
                need(total >= wanted, "link shares")
    for k, v in table.items():
        if k[0] == 0:
            need(v == wanted if width == 2 else v >= wanted, "face shares")
            seen.add(k)
    need(seen == set(table), "unused share")


# ------------------------------------------------------------------ the matrix
def assemble(spec, delta, rho, forms=FORMS):
    """Integer matrices X, Y with  window form >= (X + i Y) / SCALE  as quadratic forms."""
    mean, carry, second, pair, rough = forms
    p, q = delta
    a, b = STRETCH
    bent = (p * a, q * b)                         # the stretched angle
    bent2 = (bent[0] * bent[0], bent[1] * bent[1])
    multiplier, wilson = scalars(delta)
    front = (2 * q * q * rho[1] - p * p * rho[1] - 2 * q * q * rho[0], 2 * q * q * rho[1])
    need(front[0] > 0, "front factor")
    squares = {k: v[0] for k, v in spec["squares"].items()}
    need(all(v >= 0 for v in squares.values()), "negative share")
    partition(squares, UNIT, 2)
    mass = up(wilson[0] * UNIT, wilson[1])
    partition(spec["links"], mass + spec["margin"], 1)
    terms = []                                    # (numerator, denominator, i, j) contributions
    for k, row, error in CURL:
        share, inverse = spec["squares"][k]       # eta = 1/inverse
        need(inverse >= 2, "eta")
        if share == 0:
            continue
        lead = (front[0] * share * (inverse - 1), front[1] * UNIT * inverse)
        for l, s in row.items():
            for m, t in row.items():
                terms.append((lead[0] * s * t, lead[1], l, m))
            terms.append((-front[0] * share * (inverse - 1) * bent2[0] * error[l], front[1] * UNIT * 64 * bent2[1], l, l))
    for k, row, error in DIVERGENCE:
        weight = spec["divergence"][k]            # over 100
        need(weight >= 0, "divergence weight")
        for l, s in row.items():
            for m, t in row.items():
                terms.append((weight * s * t, 100, l, m))
            terms.append((-weight * bent2[0] * error[l], 1600 * bent2[1], l, l))
    # mean constraint: |mean a| <= angle * sum g |a|, g rounded up to 1/10000; crossing links get a third of the weight
    g = [up(carry[l] * UNIT, 8 * WHOLE) + up(20 * bent[0] * second[l] * UNIT, 9 * bent[1] * WHOLE) for l in range(N)]
    tilt = [g[l] if crosses(*LINKS[l]) else 3 * g[l] for l in range(N)]          # three times the weight
    need(all(t > 0 for t in tilt), "mean weights")
    rows = [l for l in range(N) if mean[l]]
    k = spec["mean"]                              # over 100
    need(k >= 0, "mean weight")
    for l in rows:
        for m in rows:
            terms.append((k * mean[l] * mean[m], 100 * WHOLE * WHOLE, l, m))
    # sum g^2/t = 3 * sum over crossing g + sum over the others g, for t = tilt/3
    size = sum(3 * g[l] if crosses(*LINKS[l]) else g[l] for l in range(N))
    for l in range(N):
        terms.append((-k * bent2[0] * size * tilt[l], 300 * bent2[1] * UNIT * UNIT, l, l))
        terms.append((-spec["links"][key(LINKS[l][0], (LINKS[l][1],))], UNIT, l, l))
    # row sums of the pair error with weight 2 on crossing links, rounded up to 1/1000
    load = [0] * N
    for (l, m), v in rough.items():
        load[l] += v * (2 if crosses(*LINKS[m]) else 1)
    for l in range(N):
        bound = up(load[l] * 1000, 24 * WHOLE * (2 if crosses(*LINKS[l]) else 1))
        terms.append((-multiplier[0] * bent[0] * bound, multiplier[1] * bent[1] * 1000, l, l))
    pairs = [(multiplier[0] * v, multiplier[1] * WHOLE, l, m) for (l, m), v in pair.items()]
    out = []
    for part in (terms, pairs):
        base = common({t[1] for t in part}) if part else 1
        table = [[0] * N for _ in range(N)]
        lift = {t[1]: base // t[1] for t in part}
        for num, den, l, m in part:
            table[l][m] += num * lift[den]
        out.append([[near(v * SCALE, base) if v else 0 for v in r] for r in table])
    # each entry moved by at most 1/2, so either matrix moved by at most N/2 in operator norm
    for l in range(N):
        out[0][l][l] -= N
    return out


# ------------------------------------------------------------------ reflections and elimination
def reflection(j):
    """x_j -> -x_j on variations: the image link and its sign."""
    out = []
    for x, a in LINKS:
        y = list(x)
        y[j] = -y[j]
        if a == j:
            y[j] -= 1
        out.append((AT[tuple(y), a], -1 if a == j else 1))
    return out


MIRRORS = [reflection(j) for j in (1, 2, 3)]


def sectors():
    """Integer bases of the eight joint parity classes of the three transverse reflections."""
    out = []
    for parity in product((1, -1), repeat=3):
        basis, done = [], set()
        for start in range(N):
            if start in done:
                continue
            vector = {}
            for use in product((0, 1), repeat=3):
                l, s = start, 1
                for u, mirror, sign in zip(use, MIRRORS, parity):
                    if u:
                        l, t = mirror[l]
                        s *= t * sign
                vector[l] = vector.get(l, 0) + s
            done |= set(vector)
            vector = {l: v for l, v in vector.items() if v}
            if vector:
                basis.append(vector)
        out.append(basis)
    need(sum(len(b) for b in out) == N, "parity classes are not complete")
    return out


SECTORS = sectors()


def positive(real, imaginary):
    """Fraction-free elimination over the Gaussian integers: all pivots of a Hermitian matrix are positive."""
    n = len(real)
    re = [r[:] for r in real]
    im = [r[:] for r in imaginary]
    last = 1
    for k in range(n):
        p = re[k][k]
        need(p > 0 and im[k][k] == 0, "pivot not positive")
        rk, ik = re[k], im[k]
        for r in range(k + 1, n):
            # work on the upper triangle; entry (r,k) is the conjugate of (k,r)
            u, v = rk[r], -ik[r]
            rr, ir = re[r], im[r]
            for c in range(r, n):
                x, y = rk[c], ik[c]
                s, e = divmod(p * rr[c] - u * x + v * y, last)
                t, f = divmod(p * ir[c] - u * y - v * x, last)
                need(e == 0 and f == 0, "elimination not exact")
                rr[c], ir[c] = s, t
        last = p
    return n


def certify(real, pairs):
    for mirror in MIRRORS:
        for l in range(N):
            a, s = mirror[l]
            for m in range(N):
                b, t = mirror[m]
                need(real[a][b] == s * t * real[l][m] and pairs[a][b] == s * t * pairs[l][m], "reflection symmetry")
    sizes = []
    for basis in SECTORS:
        def block(matrix):
            half = [{} for _ in basis]
            for i, v in enumerate(basis):
                acc = [0] * N
                for l, s in v.items():
                    row = matrix[l]
                    for m in range(N):
                        if row[m]:
                            acc[m] += s * row[m]
                half[i] = [sum(acc[m] * t for m, t in w.items()) for w in basis]
            return half
        sizes.append(positive(block(real), block(pairs)))
    return sizes


def digest(real, pairs):
    """SHA-256 of both arrays, row by row, as signed big-endian 64-bit integers."""
    out = hashlib.sha256()
    for table in (real, pairs):
        for row in table:
            out.update(struct.pack(">459q", *row))
    return out.hexdigest()


def check(spec, delta, rho, forms=FORMS):
    real, pairs = assemble(spec, delta, rho, forms)
    certify(real, pairs)
    return digest(real, pairs)


def must_fail(name, act, reason):
    try:
        act()
    except ValueError as problem:
        need(str(problem) == reason, "control %s failed for another reason: %s" % (name, problem))
        print("CONTROL %s | false as required | %s" % (name, reason))
        return 1
    raise ValueError("control survived: " + name)


def main():
    need(N == 459 and len(CURL) == 486 and len(DIVERGENCE) == 160, "window size")
    need(all(len(d) == 4 for _, d, _ in CURL) and max(DEV) == 9, "window rows")
    face_counts()
    need(FORMS[0] == PLAIN[0] and FORMS[3] == PLAIN[3], "cancellation changed the mean or the pair form")
    need(all(x <= y for x, y in zip(FORMS[1], PLAIN[1])) and all(x <= y for x, y in zip(FORMS[2], PLAIN[2])), "mean errors grew")
    need(all(v <= PLAIN[4][k] for k, v in FORMS[4].items()), "pair errors grew")
    need(CHANGED == (2618, 5236), "cancellation counts")
    print("WINDOW links=459 squares=486 noncentral_sites=160 paths=10473")
    print("CANCELLATION words_changed=2618 passages_deleted=5236 | mean row and pair form unchanged | no error bound larger")
    sums = [sum(FORMS[4].values()), sum(PLAIN[4].values())]
    print("PAIR_ERROR total %d before, %d after, over 24*46656" % (sums[1], sums[0]))
    print("SECTORS sizes=%s total=459" % "/".join(str(len(b)) for b in SECTORS))
    seal = check(FULL, DELTA, (2, 5))
    print("CERTIFICATE full form positive | delta=1/90 rho=2/5 | sectors=8 pivots=459 | surplus 690/10000-(6d+18d^2)=1/9000")
    print("ARRAYS sha256=%s" % seal)
    count = 0
    count += must_fail("retraced_links_kept", lambda: check(FULL, DELTA, (2, 5), PLAIN), "pivot not positive")
    count += must_fail("mean_constraint_removed", lambda: check(dict(FULL, mean=0), DELTA, (2, 5)), "pivot not positive")
    count += must_fail("shares_asked_for_2/10000", lambda: check(dict(FULL, margin=2), DELTA, (2, 5)), "link shares")
    count += must_fail("same_table_with_rho_9_over_20", lambda: check(FULL, DELTA, (9, 20)), "pivot not positive")
    count += must_fail("angle_1_over_80", lambda: scalars((1, 80)), "frame stretch")
    print("PASS controls=%d" % count)


if __name__ == "__main__":
    main()
