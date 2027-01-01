#!/usr/bin/env python3
"""Review 142, first program for sections 3 to 5: the averages when the walls of any links and squares are moved inwards, and what follows for all of them at once.  Whole numbers only.
average141.py, whose digest is tested, runs on the frozen responses of Review 141 as a child process with three lines changed: the coupling, the density at the walls, the limits.
usage: python3 -I -B joint142.py REPOSITORY"""
import hashlib
import subprocess
import sys
import tempfile
from itertools import permutations, product
from math import isqrt
from pathlib import Path

ROOT = Path(sys.argv[1]).resolve()
ATLAS = ROOT / "docs" / "certificate-atlas"
INPUT = (("average141.py", ROOT / "tests" / "review141" / "average141.py", "9a863b88c517b858258584ca81dfb54280e27ee424d63329fd1e86a9b3a691fb"),
         ("constants", ATLAS / "EXPECTED-YM4-R141-CONSTANTS-20270101.hbp", "44cbbf7d1f1ae8065e82d2e950c3cd81b458e9adcfa32381f0a7ad0fcb0a24d1"),
         ("responses", ATLAS / "EXPECTED-YM4-R141-RESPONSES-20270101.hbp", "f1163f81cda2f6205a16e05868958d0ea95995eda9f0cbadb700b08df9fc9165"))
U = 10 ** 30
RR, RS = 173, 205
NAMES = ["i0", "i1", "i2", "i3", "c0", "c1", "c2", "c3", "s0", "s1", "s2", "f0", "f1", "f2", "k0", "k1", "k2"]
COUNT = [8, 48, 96, 64, 4, 24, 48, 32, 24, 96, 96, 24, 96, 96, 6, 24, 24]                       # links and squares of every kind per block


def need(ok, what):
    if not ok:
        raise ValueError(what)


def fr(p, q=1):
    """p/q over U, rounded up"""
    need(p >= 0 and q > 0, "sign")
    return -((-p * U) // q)


def mul(a, b):
    return -((-a * b) // U)


def root(a):
    return isqrt(a * U) + 1


def exp_below(x):
    """a lower bound of e^x for x >= 0 over U: the first terms of the series, rounded down"""
    total, term, k = 0, U, 0
    while term:
        total += term
        k += 1
        term = term * x // (U * k)
    return total


def tail(t2):
    """P(|f - E f| > t sigma) <= (t^2/3)^(3/2) e^(3/2 - t^2/2) for a vector of three components; t2 a lower bound of t^2 over U, t^2 >= 3"""
    need(t2 >= 3 * U, "the tail needs t^2 >= 3")
    a = t2 // 3 + 1
    return -((-mul(a, root(a)) * U) // exp_below(t2 // 2 - 3 * U // 2))


def show(v, digits=3):
    """a positive number over U in the form d.ddde-k, rounded up"""
    k = 0
    while v * 10 ** k < U:
        k += 1
    ten = int("1" + "0" * digits)
    d = -((-v * 10 ** k * ten) // U)
    return str(d // ten) + "." + str(d % ten).zfill(digits) + ("e-" + str(k) if k else "")


TEXT = {}
for name, path, digest in INPUT:
    data = path.read_bytes()
    need(hashlib.sha256(data).hexdigest() == digest, "digest of " + name)
    TEXT[name] = data.decode()
CONST = {t.split()[0]: fr(int(t.split()[1]), 10 ** 12) for t in TEXT["constants"].split("\n") if t}
need(sum(COUNT[:8]) == 324 and sum(COUNT[8:]) == 486, "81 sites, 4 links and 6 squares each")


def averages(beta, limits, walls):
    """bounds of the averages by kind as shares of R or r, over U, for the coupling beta; limits: denominators of the shares asked for; walls: density of |z_l| and of |Phi_p| at their walls, over 10^4"""
    source = TEXT["average141.py"]
    for old, new in (("BETA, RR, RS = 9 ** 7, 173, 205", "BETA, RR, RS = %d, 173, 205" % beta),
                     ("EDGE_L, EDGE_S = fr(34, 10 ** 4), fr(40, 10 ** 4)", "EDGE_L, EDGE_S = fr(%d, 10 ** 4), fr(%d, 10 ** 4)" % walls),
                     ("LIMIT = [fr(1, 15 * RR)] * 8 + [fr(1, 20 * RS)] * 9", "LIMIT = [fr(1, %d * RR)] * 8 + [fr(1, %d * RS)] * 9" % limits),
                     ('print("PASS")', 'print("PASS")\nfor name, a in zip(NAMES, v):\n    print("SHARE", name, a * (RR if name[0] in "ic" else RS))')):
        need(source.count(old) == 1, "line to be changed: " + old)
        source = source.replace(old, new)
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        (folder / "average.py").write_text(source)
        (folder / "constants").write_text(TEXT["constants"])
        (folder / "responses").mkdir()
        parts = TEXT["responses"].split("NAME ")[1:]
        need([t.split()[0] for t in parts] == ["c3", "c2", "c1", "c0", "k2", "k1", "k0", "f2", "f1", "f0", "s2", "s1", "s0", "i3", "i2", "i1", "i0"], "responses")
        for t in parts:
            (folder / "responses" / (t.split()[0] + ".txt")).write_text("NAME " + t)
        run = subprocess.run([sys.executable, "-I", "-B", str(folder / "average.py"), str(folder / "constants"), str(folder / "responses")], capture_output=True, text=True)
    need(run.returncode == 0 and "\nPASS\n" in run.stdout, "the averages do not close: " + run.stderr[-200:])
    rows = [t.split() for t in run.stdout.split("\n") if t.startswith("SHARE ")]
    need([t[1] for t in rows] == NAMES, "kinds")
    return [int(t[2]) for t in rows]


def density(limit, wall, s0, scale):
    """density of the length of a link or a square at a wall at the share `wall` (a pair p, q) of its bound 1/scale, eight standard deviations to the bound, average at most 1/limit:
    G(s) = P(length <= s) is log-concave, so the density is at most -log G(s0) / (wall - s0); -log(1 - p) <= p/(1-p)"""
    need(s0[0] * wall[1] < wall[0] * s0[1], "s0 inside the wall")
    t = 8 * ((s0[0] * U) // s0[1] - fr(1, limit))
    p = tail(t * t // U)
    need(2 * p < U, "tail")
    gap = (wall[0] * U) // wall[1] - fr(*s0)
    return -((-p * U) // (U - p)) * U * scale // gap + 1


# ---------------------------------------------------------------- section 3: every wall anywhere between 4/5 and 1 of its bound, beta = 9^7
BETA = 9 ** 7
WALL = (4, 5)
LIMITS, WALLS = (15, 20), (1200, 700)
d_l, d_s = density(LIMITS[0], WALL, (776, 1000), RR), density(LIMITS[1], WALL, (776, 1000), RS)
need(d_l <= fr(WALLS[0], 10 ** 4) and d_s <= fr(WALLS[1], 10 ** 4), "densities at the walls")
print("walls at 4/5 or further out, beta 9^7: density at a wall of a link <= %s, of a square <= %s; used %d/10^4 and %d/10^4" % (show(d_l), show(d_s), *WALLS))
M = averages(BETA, LIMITS, WALLS)
print("kind, number per block, bound of the average as a share of R = 1/173 or r = 1/205")
for name, n, a in zip(NAMES, COUNT, M):
    print(name, n, show(a, 4))


# ---------------------------------------------------------------- section 4: probability that one link or square is beyond the share p/q of its bound, whatever walls the others have
def beyond(beta, m, p, q):
    out = []
    for name, a in zip(NAMES, m):
        scale = RR if name[0] in "ic" else RS
        gap = (p * U) // q - a
        need(gap > 0, "average inside")
        out.append(tail(gap * gap // U * beta // (scale * scale) * U // CONST[name]))
    return out


print("share of the bound; largest probability for a link, for a square; sum over one block; one link or square in the worst kind")
for (p, q), (link_, square_, block_) in (((4, 5), ((11, 10 ** 7), (4, 10 ** 7), (7, 10 ** 5))), ((17, 20), ((9, 10 ** 8), (3, 10 ** 8), (6, 10 ** 6))),
                                         ((9, 10), ((6, 10 ** 9), (2, 10 ** 9), (4, 10 ** 7))), ((19, 20), ((4, 10 ** 10), (1, 10 ** 10), (2, 10 ** 8)))):
    e = beyond(BETA, M, p, q)
    block = sum(n * t for n, t in zip(COUNT, e))
    print("%d/%d" % (p, q), show(max(e[:8])), show(max(e[8:])), show(block), NAMES[e.index(max(e))])
    need(max(e[:8]) <= fr(*link_) and max(e[8:]) <= fr(*square_) and 1001 * block <= 1000 * fr(*block_), "the numbers of the theorem at %d/%d" % (p, q))      # -log(1-e) <= 1001 e/1000


# ---------------------------------------------------------------- section 8: the set K at beta >= 9^10
def visits():
    """mean number of visits of the links of the window of one face, over 46656; the 27 crossing links apart; and the largest sum over the eight windows of an internal link"""
    m, across = {}, 0
    for z in product((-1, 0, 1), repeat=4):
        orders = list(permutations([a for a in range(4) if z[a]]))
        w = 46656 // (81 * len(orders) ** 2)
        for left in orders:
            for right in orders:
                x, path = (0, 0, 0, 0), []
                for a, s in [(a, z[a]) for a in left] + [(0, 1)] * 3 + [(a, -z[a]) for a in reversed(right)]:
                    y = tuple(t + (s if j == a else 0) for j, t in enumerate(x))
                    e = (min(x, y), a)
                    if path and path[-1] == e:
                        path.pop()
                    else:
                        path.append(e)
                    x = y
                for e in path:
                    m[e] = m.get(e, 0) + w
    need(all(m[(1,) + t, 0] * 27 == 46656 for t in product((-1, 0, 1), repeat=3)), "every crossing link with weight 1/27")
    inside = {e: v for e, v in m.items() if not (e[1] == 0 and e[0][0] == 1)}
    near = {e: v for e, v in inside.items() if e[0][0] <= 1}
    need(2 * sum(near.values()) == sum(inside.values()), "both blocks alike")
    load = {}
    for (x, b), v in inside.items():
        for a in range(4):
            order = [a if k == 0 else (0 if k == a else k) for k in range(4)]
            e = tuple((x[order[k]] + 1) % 3 - 1 for k in range(4)), order[b]
            load[e] = load.get(e, 0) + v
    kinds = [0] * 4
    for (x, a), v in near.items():
        kinds[sum(x[j] != 0 for j in range(4) if j != a)] += v
    return kinds, sum(v * v for v in near.values()), max(load.values())


HIGH = 9 ** 10
KX, KC, KI = 1700, 3200, 820                                          # |x_l| <= 1/1700, |c_{f,B}| <= 1/3200, internal links <= 1/820
need(820 * (KC + 2 * KX) <= KX * KC, "K lies in the set where links are at most 1/820")
I0 = fr(228404294929877259390180624000000, 228404294929877259390180624000000 - 70394202044283837748625197993)       # 1/(1 - Lambda), printed by decay142.py
mk, m2, load = visits()
LIMITS, WALLS = (1000, 1000), (1, 1)
H = averages(HIGH, LIMITS, WALLS)
sq = [root(CONST[n]) for n in NAMES[:8]]
ring = (1, 6, 12, 8)                                                  # crossing links of one face by kind
mean = lambda v: -((-sum(n * t for n, t in zip(ring, v[4:8]))) // 27)
link = [-((-a) // RR) for a in H[:8]]
rc_x = [t + mul(I0, mean(sq)) for t in sq[4:]]
rc_c = mul(I0, root(-((-fr(m2, 46656 * 46656) * 10000) // 900)))
av_x = [t + mul(I0, mean(link)) for t in link[4:]]
av_c = mul(I0, -((-sum(a * b for a, b in zip(mk, link))) // 46656))


def far(wall, average, r, share=(1, 1)):
    """lower bound of t^2, t the distance from the average to the share of the wall in standard deviations"""
    gap = (U * share[0]) // (share[1] * wall) - average
    need(gap > 0, "average inside the wall")
    return gap * gap // U * HIGH * U // r * U // r


def at_wall(wall, average, r):
    """density at the wall, by the values at nine tenths"""
    p = tail(far(wall, average, r, (9, 10)))
    return 11 * p * wall


top = lambda f, *v: max(f(*t) for t in zip(*v))
edge = max(at_wall(KI, a, r) for a, r in zip(link[:4], sq)) + 3 * max(at_wall(KX, a, r) for a, r in zip(av_x, rc_x)) + 2 * load * at_wall(KC, av_c, rc_c) // 46656 + 1 + density(LIMITS[0], (1, 1), (9, 10), RR)
need(edge <= fr(WALLS[0], 10 ** 4) and density(LIMITS[1], (1, 1), (9, 10), RS) <= fr(WALLS[1], 10 ** 4), "densities at the walls of K")
e_i = [tail(far(KI, a, r)) for a, r in zip(link[:4], sq)]
e_x = [tail(far(KX, a, r)) for a, r in zip(av_x, rc_x)]
e_c = tail(far(KC, av_c, rc_c))
block = sum(n * t for n, t in zip(COUNT, e_i)) + 4 * sum(n * t for n, t in zip(ring, e_x)) + 8 * e_c
print("beta 9^10: averages of links at most %s of R; roots of the constants: x_f %s, c_fB %s; standard deviations to the wall: %d, %d" % (
    show(max(H[:8])), show(max(rc_x)), show(rc_c), isqrt(min(far(KX, a, r) for a, r in zip(av_x, rc_x)) // U), isqrt(far(KC, av_c, rc_c) // U)))
print("probability beyond a wall of K: x_f %s, c_fB %s; sum over one block %s" % (show(max(e_x)), show(e_c), show(block)))
need(block * 10 ** 27 <= U, "the number of the theorem")
print("PASS")
