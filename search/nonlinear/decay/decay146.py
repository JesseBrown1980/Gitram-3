#!/usr/bin/env python3
"""Decay of correlations of the full measure, first program of Draft 9.  Whole numbers only.
1. the price of a bad block with the threshold 1/100000: full144.py (Draft 7, Review 144), run as a child process with its table of constants changed
2. the cut of the repair at the distance CUT, and the number of clusters (section 3)
3. the curvature with weights on the product set K (section 4)
4. the numbers of the theorem (section 5)
usage: python3 -I -B decay146.py"""
import hashlib
import subprocess
import sys
import tempfile
from itertools import permutations, product
from pathlib import Path

HERE = Path(__file__).resolve().parent
FULL = HERE.parent.joinpath("full", "full144.py")
COVER = HERE.parent.joinpath("coverage", "cover143.py")
DIGEST = "97eb76f44172facbe5caa2a8c2563cbea2ba4661ce1a964993558a68285fb349"
T = 10 ** 30                                                          # unit of all estimates, rounded up

# ---------------------------------------------------------------- the choice of the constants
BENT = 10 ** 5                                                        # a block is bad if it owns a square with an angle above 10^-5
COARSE = 10 ** 10                                                     # squares of the coarse field at most 10^-10
ETA = 10 ** 12                                                        # the averages are within 10^-12
POWER = 22
RATE = 25                                                             # weight of the repair e^(-1/25) per block, and the decay length
SHARE = 3 * 10 ** 10                                                  # a bad block costs e^(-beta/SHARE)
CUT = 1500                                                            # the repair of a cluster stops at this distance
WALL_IN, WALL_CROSS = (16, 10 ** 6), (63, 10 ** 6)                    # K: internal links, and x on the crossing links
FLOOR = (1, 10)                                                       # the curvature left, times beta, on every link
TIMES = 300                                                           # upper bound of the curvature in the same norm


def need(ok, what):
    if not ok:
        raise ValueError(what)


def q(a, b=1):
    return -((-a * T) // b)


def x(*v):
    o = v[0]
    for t in v[1:]:
        o = -((-o * t) // T)
    return o


def over(a, b):
    need(b > 0, "division")
    return -((-a * T) // b)


def exp(a):
    """upper bound of e^a for 0 <= a <= 1"""
    need(0 <= a <= T, "exponential")
    total, term = T, T
    for k in range(1, 40):
        term = -((-term * a) // (T * k))
        total += term
    return total + 2 * term


def exp_minus(a):
    """upper bound of e^(-a)"""
    k = 0
    while a > T:
        a //= 2
        k += 1
    low, term = T, T
    for j in range(1, 40):
        term = term * a // (T * j)
        low += term
    v = -((-T * T) // low)
    for _ in range(k):
        v = x(v, v)
    return v


def text(v, k=4):
    ten = int("1" + "0" * k)
    t = -((-v * ten) // T)
    return "%d.%s" % (t // ten, str(t % ten).zfill(k))


def power(v, down=False):
    """v over T as d.ddd*10^k, rounded up or down"""
    k = len(str(v)) - len(str(T))
    ten = int("1" + "0" * (abs(k) + 3))
    a, b = (v * 1000, T * (ten // 1000)) if k >= 0 else (v * ten, T)
    d = a // b if down else -(-a // b)
    return "%d.%s*10^%d" % (d // 1000, str(d % 1000).zfill(3), k)


# ---------------------------------------------------------------- 1. the price of a bad block
def child():
    data = FULL.read_bytes()
    need(hashlib.sha256(data).hexdigest() == DIGEST, "digest of full144.py")
    s = data.decode()
    for old, new in (("BENT = 2800 ", "BENT = %d " % BENT), ("COARSE = 333333333 ", "COARSE = %d " % COARSE), ("ETA = 10 ** 11 ", "ETA = %d " % ETA), ("RATE = 35 ", "RATE = %d " % RATE),
                     ("POWER = 19\n", "POWER = %d\n" % POWER), ("SHARE = 3 * 10 ** 7 ", "SHARE = %d " % SHARE), ("e^(-beta/(3*10^7))", "e^(-beta/(3*10^10))"),
                     ("shift = q(1, 20000) ", "shift = q(1, 10 ** 7) "), ("COVER = Path(__file__).resolve().parent.parent / \"coverage\" / \"cover143.py\"", "COVER = Path(%s)" % repr(str(COVER)))):
        need(s.count(old) == 1, "constant of full144.py: " + old)
        s = s.replace(old, new)
    with tempfile.TemporaryDirectory() as tmp:
        p = Path(tmp).joinpath("price.py")
        p.write_text(s)
        run = subprocess.run([sys.executable, "-I", "-B", str(p)], capture_output=True, text=True)
    need(run.returncode == 0 and run.stdout.endswith("PASS\n"), "full144.py: " + run.stderr[-200:])
    lines = run.stdout.split("\n")
    print("\n".join("  " + t for t in lines[2:-2]))
    return [t for t in lines if t.startswith("so for beta")][0].split("the exponent is ")[1]


print("price of a bad block, threshold 1/%d:" % BENT)
EXPONENT = child()

# ---------------------------------------------------------------- paths of a face
def paths():
    """sum of (mean visits)^2; mean of (length; visits) summed over the eight faces of a block, for internal links; the same for a crossing link"""
    visits, long_ = {}, {}
    for z in product((-1, 0, 1), repeat=4):
        orders = list(permutations([a for a in range(4) if z[a]]))
        w = 46656 // (81 * len(orders) ** 2)
        for left in orders:
            for right in orders:
                p, walk = (0, 0, 0, 0), []
                for a, s in [(a, z[a]) for a in left] + [(0, 1)] * 3 + [(a, -z[a]) for a in reversed(right)]:
                    y = tuple(p[j] + (s if j == a else 0) for j in range(4))
                    e = (min(p, y), a)
                    if walk and walk[-1] == e:
                        walk.pop()
                    else:
                        walk.append(e)
                    p = y
                need(len(walk) <= 11, "longest path")
                for e in walk:
                    visits[e] = visits.get(e, 0) + w
                    long_[e] = long_.get(e, 0) + w * len(walk)
    across = {e for e in visits if e[1] == 0 and e[0][0] == 1}
    load = {}
    for (p, b), v in long_.items():
        if (p, b) not in across:
            for a in range(4):
                order = [a if k == 0 else (0 if k == a else k) for k in range(4)]
                e = tuple((p[order[k]] + 1) % 3 - 1 for k in range(4)), order[b]
                load[e] = load.get(e, 0) + v
    return q(sum(v * v for v in visits.values()), 46656 * 46656), q(max(load.values()), 46656), q(max(long_[e] for e in across), 46656)


MEAN2, LOAD, LOAD_X = paths()
beta = 9 ** POWER
d1, dC, eta, mu = q(1, BENT), q(1, COARSE), q(1, ETA), q(1, RATE)
li, lc = q(*WALL_IN), q(*WALL_CROSS)
shift = q(1, 10 ** 7)                                                 # |s_f| on K, checked
bc = lc + shift
K0 = bc + 10 * li + eta                                               # lengths along a path on K
need(x(q(101, 100), eta) + x(q(56, 100), K0, K0) <= shift, "the shift on K")
# good blocks lie in K: Lemma 1 of Review 143 with products of two lengths; the first bound of a link is below 30/BENT (Review 143, section 4, steps 1 and 2)
bi, bx = 30 * d1, 30 * d1
for _ in range(6):
    flux_in = d1 + dC + x(q(66, 10), bi, bi)
    flux = d1 + dC + x(q(11, 10), x(bi, bi) + x(bx, bx) + 4 * x(bi, bx))
    way = bx + 10 * bi
    bi, bx = x(q(1500001, 10 ** 6), flux_in), x(q(6000001, 10 ** 6), max(flux, flux_in)) + x(q(101, 100), eta) + x(q(56, 100), way, way)
need(bi <= li and bx + shift <= lc, "good blocks lie in K")
print("K: internal links <= %s, x <= %s, v <= %s; turn along a path <= %s; links near good blocks <= %s and %s" % (power(li), power(lc), power(eta), power(K0), power(bi), power(bx)))

# ---------------------------------------------------------------- 2. the cut of the repair, and the clusters
reach = exp_minus((CUT - 1) * T // RATE)
speed = bc + x(over(K0, T - K0), K0)                                  # velocity of a crossing link
need(speed >= li, "crossing links are the longer ones")
one = x(d1, 4 * speed) + 8 * x(speed, speed)                          # change of one good square per unit of the weight
# squares near the cut, for one bad block: the owner is at one of the distances CUT-1 to CUT+2; at the distance n there are 8 n (n^2 + 2) / 3 blocks
shell = 486 * sum(8 * n * (n * n + 2) // 3 for n in range(CUT - 1, CUT + 3))
cutcost = x(shell * reach, x(q(101, 100), one))
t_low = T // BENT * (T // BENT) // (2 * T) * 999999 // 10 ** 6
need(10 ** 6 * cutcost <= t_low, "the cut costs less than a millionth of a bad square")
NEAR = (4 * CUT + 1) ** 4                                             # blocks within 2 CUT
# e * NEAR * q <= 1/2 with q = e^(-beta/SHARE): ln(2 e NEAR) <= (number of digits of 2 e NEAR) * 2.303
need(23026 * len(str(6 * NEAR)) <= 10000 * (beta // SHARE), "clusters")
print("the cut at distance %d: %d squares, costs %s for each bad block; clusters: at most (3*%d)^(k-1) of k blocks through one block" % (CUT, shell, power(cutcost), NEAR))

# ---------------------------------------------------------------- 3. curvature with weights
SQ_IN, SQ_SIDE, SQ_FACE, SQ_BLOCK = q(100, 199), q(5, 4), q(27, 10), q(51, 100)     # Review 144, section 4
KP = over(K0, T - K0)
extra = x(21 * 27 * T, KP, KP, MEAN2)
part = q(101, 100)                                                    # (a + b)^2 <= 1.01 a^2 + 101 b^2 splits off the directions v
A1 = x(part, q(21, 20) + extra, SQ_FACE)                              # sum over a face of the squared velocities <= A1 between + A2 inside + 2800 |v'|^2
A2 = x(part, x(q(21, 20) + extra, SQ_BLOCK) + x(extra, SQ_IN))
need(x(27 * 101 * T, over(T, T - K0), over(T, T - K0)) <= 2800 * T, "directions v")
th_s, th_f, th_k = 4 * li, 2 * li + 2 * bc, 4 * bc + dC               # angles on K: sums of four lengths
grow = exp(mu)
g2 = exp(mu // 2 + 1)
low = lambda a: T - a                                                 # e^(-a) >= 1 - a
sh_c = x(grow - low(mu), grow - low(mu)) // 2 + 1                     # 2 sinh(mu)^2 <= (e^mu - (1 - mu))^2 / 2
sh_f = x(g2 - low(mu // 2 + 1), g2 - low(mu // 2 + 1)) // 2 + 1


def loss(four_s, four_f, four_k, bend_f, bend_k):
    """sum over the squares of four (sum of the four velocities)^2 + bend (sum of |s''|) <= first * (curl inside)^2 + second * (curl between)^2"""
    need(four_s <= four_f <= four_k, "order")
    c = 12 * (four_k + four_f)
    inside, between = 4 * (6 * x(four_s, SQ_IN) + x(four_f - four_s, SQ_SIDE)) + 8 * x(c, A2), x(c, A1)
    push = x(54 * bend_k + 108 * bend_f, over(part, T - K0))
    return inside + x(push, x(LOAD, SQ_IN) + 8 * x(LOAD_X, A2)), between + x(push, LOAD_X, A1)


n_in, n_be = loss(th_s, th_f, th_k, th_f, th_k)                       # second derivative of a square along a line: at least |velocity|^2 cos - sin * (...)
w_in, w_be = loss(0, sh_f, sh_c, x(sh_f, th_f), x(sh_c, th_k))        # weights that differ by at most mu at a corner, mu/2 at a face
turned = x(99 * 9 * T, bc, bc)                                        # the velocities are turned on the way around the square: |a|^2 >= 0.99 |D|^2 - 99 |a - D|^2
r_in, r_be = 24 * x(turned, SQ_IN + 8 * A2), 24 * x(turned, A1)
have = q(99, 100) - x(th_k, th_k)                                     # 0.99 cos
left_in, left_be = have - n_in - w_in - r_in, have - n_be - w_be - r_be
print("curvature: lost by bending %s and %s, by the weights %s and %s; left %s and %s of the curl inside and between; by turning %s and %s" % tuple(list(map(text, (n_in, n_be, w_in, w_be, left_in, left_be))) + [power(r_in), power(r_be)]))
# sum |b'|^2 + sum |x'|^2 <= (SQ_IN + 8 SQ_BLOCK) inside + SQ_FACE between
floor = min(left_in * T // (SQ_IN + 8 * SQ_BLOCK), left_be * T // SQ_FACE)
print("floor: %s of beta on every link; used %s" % (text(floor), text(q(*FLOOR))))
need(floor * 100 >= 101 * q(*FLOOR), "floor, with one part in a hundred for the densities")
# densities (section 4): |(log|det M|)''| <= rows (|M^-1| |M''| + |M^-1|^2 |M'|^2) along a unit line
PER_BLOCK = 648 * (5 * 10 + (5 * 5) ** 2)                             # |M^-1| <= 5, |M'| <= 5, |M''| <= 10
SPEED, BENDING = 25, 700                                              # one path: 10 internal links, one crossing link, v, and the shift with |s'| <= 13; |s''|
need(x(over(T, T - 5 * K0), 12 * T) <= 13 * T and x(over(T, T - 5 * K0), SPEED ** 2 * T) <= BENDING * T, "the shift moves too fast")
PER_FACE = 2 * 3 * (2 * (SPEED ** 2 + BENDING) + (2 * SPEED) ** 2) + 27 * (2 * 14 ** 2 + BENDING) + 2
need(2 * (PER_BLOCK + 8 * PER_FACE) <= 10 ** 12 <= beta // 1000, "the densities are bounded by 10^12")
print("densities: second derivatives of the logarithms at most %d for a block and %d for a face" % (PER_BLOCK, PER_FACE))
# directions v: the Gaussian weight gives 1/tau^2 >= 10^8 beta, of which a quarter is used; the action takes 24 times the squared velocities and sin times the terms |v'|^2 along the paths, both once more with the weights
split = x(27 * 101 * T, over(T, T - K0), over(T, T - K0))
along = x(T + sh_c, 24 * split + x(54 * th_k + 108 * th_f, 101 * T + split))
need(along <= 10 ** 7 * T and 4 * 10 ** 7 <= 3 * 10 ** 8, "directions v")
print("directions v: the action takes at most %s of beta" % power(along))
top = x(24 * T + x(54 * th_k + 108 * th_f, 2 * LOAD), x(part, q(21, 20) + 9 * extra)) + q(1, 10)
print("upper bound of the curvature: %s of beta on every link" % text(top))
need(top <= TIMES * q(*FLOOR), "ratio of the curvatures")

# ---------------------------------------------------------------- 4. the theorem
# |xi|^2 for one frozen block with its four faces: FLOOR beta (216 li^2 + 108 lc^2) + 4 faces, |v|^2/(4 tau^2) <= 100^2/4
one_block = x(q(*FLOOR), 216 * x(li, li) + 108 * x(lc, lc))
print("one frozen block: |xi|^2 <= %s beta + 10^4" % power(one_block))
need(one_block * 2 * 10 ** 7 <= T, "|xi|^2 <= beta/(2*10^7) + 10^4 for a block")
# 2 TIMES^2 sqrt(beta/(2*10^7) + 10^4) <= 41 sqrt(beta) + 2*10^7:  2*300^2/sqrt(2*10^7) <= 41 and 2*300^2*100 <= 2*10^7
need(4 * TIMES ** 4 <= 41 ** 2 * 2 * 10 ** 7 and 2 * TIMES ** 2 * 100 <= 2 * 10 ** 7, "constant of the theorem")
print("exponent of a bad block at beta = 9^%d: %s; used beta/(3*10^10)" % (POWER, EXPONENT))
print("PASS")
