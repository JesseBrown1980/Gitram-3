#!/usr/bin/env python3
"""Decay of correlations of the full measure, second program, derived again from the text of Draft 9.  Whole numbers only; no code of decay146.py or full144.py.
The price of a bad block comes from own144.py (the second program of Review 144) with other constants.
Here every constant is an exact fraction over one large unit; links are treated kind by kind: for each kind the six squares are found by looking at a piece of the lattice.
usage: python3 -I -B own146.py"""
import hashlib
import subprocess
import sys
import tempfile
from itertools import permutations, product
from pathlib import Path

FOLDER = Path(__file__).resolve().parent.parent.joinpath("full")
SHA = "48e7cbc71580a07586acb38c1682e20f4a544e3b3c62aef894aae512125b1535"
N = 10 ** 27


def halt(ok, text):
    if not ok:
        raise SystemExit("REFUSED: " + text)


def fr(a, b=1):
    return -((-a * N) // b)


def mul(a, *more):
    for b in more:
        a = -((-a * b) // N)
    return a


def div(a, b):
    halt(b > 0, "division")
    return -((-a * N) // b)


def sci(v, low=False):
    k = len(str(v)) - 1
    cut = k - 3
    if cut > 0:
        z = int("1" + "0" * cut)
        v = v // z if low else -(-v // z)
    else:
        v = v * int("1" + "0" * -cut)
    w = str(v)
    return "%s.%s*10^%d" % (w[0], w[1:4], k - 27 + len(w) - 4)


def dec(v, low=False):
    v = v * 10000 // N if low else -(-v * 10000 // N)
    return "%d.%s" % (v // 10000, str(v % 10000).zfill(4))


# ------------------------------------------------------------------ constants of the text
BAD, ROUGH, SMEAR, NINES, LENGTH, PRICE, STOP = 10 ** 5, 10 ** 10, 10 ** 12, 22, 25, 3 * 10 ** 10, 1500
beta = 1
for _ in range(NINES):
    beta *= 9
bad, rough, smear = fr(1, BAD), fr(1, ROUGH), fr(1, SMEAR)
inner, outer = fr(16, 10 ** 6), fr(63, 10 ** 6)                       # the walls of K
SHIFT = fr(1, 10 ** 7)


def price():
    data = FOLDER.joinpath("own144.py").read_bytes()
    halt(hashlib.sha256(data).hexdigest() == SHA, "digest of own144.py")
    s = data.decode()
    for a, b in (("ANGLE, COARSE_NUM, COARSE_DEN, STEP, CAP = 2800, 3, 10 ** 9, 35, 1300", "ANGLE, COARSE_NUM, COARSE_DEN, STEP, CAP = %d, 1, %d, %d, 1300" % (BAD, ROUGH, LENGTH)),
                 ("ETA_DEN, LOG_ETA, NINES, PRICE = 10 ** 11, 10 ** 6, 19, 3 * 10 ** 7", "ETA_DEN, LOG_ETA, NINES, PRICE = %d, 10 ** 6, %d, %d" % (SMEAR, NINES, PRICE)),
                 ("way = b_cr + 10 * b_in + fr(1, 5000)", "way = b_cr + 10 * b_in + fr(1, 10 ** 6)")):
        halt(s.count(a) == 1, "constants of own144.py")
        s = s.replace(a, b)
    with tempfile.TemporaryDirectory() as tmp:
        p = Path(tmp).joinpath("own.py")
        p.write_text(s)
        r = subprocess.run([sys.executable, "-I", "-B", str(p)], capture_output=True, text=True)
    halt(r.returncode == 0 and r.stdout.endswith("ACCEPTED\n"), "own144.py: " + r.stderr[-200:])
    rows = r.stdout.split("\n")
    print("\n".join("  " + t for t in rows[1:-2]))
    return [t for t in rows if t.startswith("exponent")][0].split()[-1]


print("price of a bad block:")
exponent = price()

# ------------------------------------------------------------------ lattice: squares at a link, by the number of blocks they touch
go = lambda p, a, n=1: p[:a] + (p[a] + n,) + p[a + 1:]
block = lambda p: tuple((t + 1) // 3 for t in p)


def types(p, a):
    """for the six squares at the link (p, a): number of blocks they touch"""
    out = []
    for b in range(4):
        if b != a:
            for q in (p, go(p, b, -1)):
                corners = {block(q), block(go(q, a)), block(go(q, b)), block(go(go(q, a), b))}
                out.append(len(corners))
    return sorted(out)


INTERNAL = {}
for p in product((-1, 0, 1), repeat=4):
    for a in range(4):
        if p[a] < 1:
            n = sum(t != 0 for j, t in enumerate(p) if j != a)
            halt(types(p, a) == [1] * (6 - n) + [2] * n, "internal link")
            INTERNAL[n] = INTERNAL.get(n, 0) + 1
CROSSING = [types((1,) + t, 0) for t in product((-1, 0, 1), repeat=3)]
halt(sum(INTERNAL.values()) == 216 and max(c.count(4) for c in CROSSING) == 3 and all(len(c) == 6 and c.count(1) == 0 for c in CROSSING), "links")

# ------------------------------------------------------------------ paths: every pair of orders, weights 1/46656
visits, long_ = {}, {}
for z in product((-1, 0, 1), repeat=4):
    half = []
    for p in permutations(range(4)):
        at, w = (0, 0, 0, 0), []
        for a in p:
            if z[a]:
                new = go(at, a, z[a])
                w.append((min(at, new), a))
                at = new
        half.append(w)
    axis = [(go(z, 0, i), 0) for i in range(3)]
    for one in half:
        for two in half:
            word = one + axis + [((p[0] + 3,) + p[1:], a) for p, a in reversed(two)]
            odd = {}
            for e in word:
                odd[e] = odd.get(e, 0) + 1
            word = [e for e, k in odd.items() if k % 2]               # a link passed there and back drops out
            for e in word:
                visits[e] = visits.get(e, 0) + 1
                long_[e] = long_.get(e, 0) + len(word)
halt(sum(visits.values()) * 81 == 635 * 46656, "mean length 635/81")
cross = [e for e in visits if e[1] == 0 and e[0][0] == 1]
load = {}
for (p, a), v in long_.items():
    if (p, a) not in cross:
        for d in range(4):
            t = list(p)
            t[0], t[d] = t[d], t[0]
            e = (tuple((c + 1) % 3 - 1 for c in t), d if a == 0 else (0 if a == d else a))
            load[e] = load.get(e, 0) + v
LOAD_IN, LOAD_CR, SQUARES = fr(max(load.values()), 46656), fr(max(long_[e] for e in cross), 46656), fr(sum(v * v for v in visits.values()), 46656 ** 2)

# ------------------------------------------------------------------ K
link = outer + SHIFT
path = link + 10 * inner + smear
halt(mul(fr(101, 100), smear) + mul(fr(56, 100), path, path) <= SHIFT, "shift")
a_in, a_cr = 30 * bad, 30 * bad
for _ in range(8):
    small = bad + rough + 6 * mul(fr(11, 10), a_in, a_in)
    large = bad + rough + mul(fr(11, 10), mul(a_in, a_in) + mul(a_cr, a_cr) + 4 * mul(a_in, a_cr))
    way = a_cr + 10 * a_in
    a_in, a_cr = mul(fr(1500001, 10 ** 6), small), mul(fr(6000001, 10 ** 6), max(small, large)) + mul(fr(101, 100), smear) + mul(fr(11, 20), way, way) + mul(way, way, way) // 6 + 1
halt(a_in <= inner and a_cr + SHIFT <= outer, "good blocks are not in K")
print("links near good blocks %s %s, walls of K %s %s; turn along a path %s" % (sci(a_in), sci(a_cr), sci(inner), sci(outer), sci(path)))

# ------------------------------------------------------------------ the cut and the clusters, by counting distances
ratio = div(path, N - path)
speed = link + mul(ratio, path)
step_up = fr(1, LENGTH << 40)
fall = N - step_up + mul(step_up, step_up)                            # e^(-h) <= 1 - h + h^2
for _ in range(40):
    fall = mul(fall, fall)                                            # e^(-1/LENGTH), upper bound
far = N
for _ in range(STOP - 1):
    far = mul(far, fall)
count = [1] + [2] * (STOP + 2)
for _ in range(3):
    run, new = 0, []
    for n in range(STOP + 3):
        new.append(count[n] + 2 * run)
        run += count[n]
    count = new
near = sum(count[STOP - 1:STOP + 3]) * 486
square = mul(bad, 4 * speed) + 8 * mul(speed, speed)
cut = near * mul(far, mul(fr(101, 100), square)) + near
act = (bad - 1) * (bad - 1) // (2 * N) * 999999 // 10 ** 6
halt(10 ** 6 * cut <= act * 1000, "cut")
print("cut: %d squares, e^(-%d/%d) <= %s" % (near, STOP - 1, LENGTH, sci(far)))
many = 6 * (4 * STOP + 1) ** 4
print("blocks within twice this distance: fewer than %d" % (many // 6))
bits = 0
while many >> bits:
    bits += 1
halt(bits * 7 <= 10 * (beta // PRICE), "clusters")                    # ln 2 < 7/10

# ------------------------------------------------------------------ curvature on K with weights
IN, IN_SIDE, FACE, FACE_IN = fr(100, 199), fr(5, 4), fr(27, 10), fr(51, 100)
mix = 21 * 27 * mul(ratio, ratio, SQUARES)
Q_BETWEEN = mul(fr(101, 100), fr(105, 100) + mix, FACE)
Q_INSIDE = mul(fr(101, 100), mul(fr(105, 100) + mix, FACE_IN) + mul(mix, IN))
bound = {1: 4 * inner, 2: 2 * inner + 2 * link, 4: 4 * link + rough}
mu = fr(1, LENGTH)
SINH = {}                                                             # 2 sinh(s)^2 = cosh(2s) - 1 = sum (2s)^(2k)/(2k)!
for blocks, s in ((1, 0), (2, mu // 2 + 1), (4, mu)):
    total, term = 0, N
    for k in range(1, 12):
        term = mul(term, 2 * s, 2 * s) // ((2 * k - 1) * 2 * k) + 1
        total += term
    SINH[blocks] = total + 2 if s else 0


def spend(four, bend):
    """four, bend: for squares that touch 1, 2, 4 blocks; the loss as multiples of the curl inside and between"""
    crossing = max(4 * sum(four[t] for t in c) for c in CROSSING)
    flat = 4 * (6 * mul(four[1], IN) + mul(four[2] - four[1], IN_SIDE))
    push = mul(54 * bend[4] + 108 * bend[2], div(fr(101, 100), N - path))
    c = crossing + mul(push, LOAD_CR)
    return flat + mul(push, LOAD_IN, IN) + 8 * mul(c, Q_INSIDE), mul(c, Q_BETWEEN)


sine = spend(bound, bound)
weight = spend(SINH, {t: mul(SINH[t], bound[t]) for t in SINH})
tilt = mul(99 * 9 * N, link, link)
turn = spend({1: tilt, 2: tilt, 4: tilt}, {2: 0, 4: 0})
have = fr(99, 100) - mul(bound[4], bound[4]) - 1
left = [have - a - b - c for a, b, c in zip(sine, weight, turn)]
print("lost: bending %s %s; weights %s %s; left %s %s; turning %s %s" % tuple([dec(v) for v in sine + weight] + [dec(v, True) for v in left] + [sci(v) for v in turn]))
floor = min(left[0] * N // (IN + 8 * FACE_IN), left[1] * N // FACE)
halt(1000 * floor >= 101 * N, "floor 1/10 and one part in a hundred")
# densities: second derivative of log|det| of a matrix with r rows, whose inverse, first and second derivative have the norms i, a, b: at most r (i b + i^2 a^2)
logdet = lambda r, i, a, b: r * (mul(i, b) + mul(i, i, a, a))
halt(45 ** 2 > 20 * 100, "inverse of the anchored gradient")           # sqrt 20 < 4.5
start = fr(45, 10)
inverse = div(start, N - mul(start, 5 * inner))                        # the matrix differs from its value at b = 0 by at most 5 max|b|
block_part = logdet(648, inverse, 2 * 2 * N + N, 4 * 2 * N + fr(4, 3))  # a site is the end of at most four links, so a factor 2
steps = (10 + 1 + 1) * N                                               # internal links, crossing link, v
near_one = div(N, N - 5 * path)                                        # inverse of ds -> d(mean)
quick = steps + mul(near_one, steps)
curved = mul(near_one, quick, quick)
face_part = 2 * logdet(3, near_one, quick, mul(quick, quick) + curved) + 27 * (2 * mul(quick - 11 * N, quick - 11 * N) + curved) + 2 * N
halt(2 * (block_part + 8 * face_part) <= 10 ** 12 * N and beta >= 10 ** 15, "densities")
print("densities: at most %d for a block, %d for a face" % (block_part // N + 1, face_part // N + 1))
# directions v': one face moves 27 links; a square of a sum is at most 1.01 a^2 + 101 b^2
moved = 27 * 101 * div(N, N - path) * div(N, N - path) // N + 1
kink = sum(k * mul(bound[t], 101 * N + moved) for k, t in ((54, 4), (108, 2)))
needs = mul(24 * moved + kink, N + SINH[4])
halt(needs <= 10 ** 7 * N, "directions v'")
print("directions v': %s of beta" % sci(needs))
print("floor %s" % dec(floor, True))
high = mul(24 * N + mul(54 * bound[4] + 108 * bound[2], LOAD_IN + LOAD_CR), mul(fr(101, 100), fr(105, 100) + 9 * mix))
halt(10 * high <= 299 * N, "upper bound 30")
print("upper bound %s" % dec(high))
frozen = (216 * mul(inner, inner) + 108 * mul(outer, outer)) // 10 + 1
halt(frozen * 2 * 10 ** 7 <= N, "frozen blocks")
print("frozen block %s beta + 10^4" % sci(frozen))
halt((2 * 300 * 300) ** 2 <= 41 * 41 * 2 * 10 ** 7 and 2 * 300 * 300 * 100 <= 2 * 10 ** 7, "constant")
print("exponent of a bad block", exponent)
print("ACCEPTED")
