#!/usr/bin/env python3
"""A convex set that is cut out by single links and by squares: do eight standard deviations fit into it at a given coupling?  Whole numbers only.

The set is { z in Z : |z_l| <= R on every link, |Phi_p(z)| <= r on every square }, Phi_p the first variation of the square at the background.
Input: the constants of kappa.py for the window table (their budgets are read from the file).  The estimates are proved in DRAFT-3.md; the formulas here follow it.
Taken over from radius139.py: the class of rational numbers, the geometry of the paths and of a block, and the grounded block operator.
usage: python3 -I -B check_set.py KAPPA A ROOM1000 B 1/R 1/r FI FC BETA     (floors FI, FC in units of 10^-4)"""
from itertools import permutations, product
from math import gcd, isqrt
import sys

KAPPA = sys.argv[1]
A_, ROOM, B_, RR, RS, FI4, FC4, BETA = map(int, sys.argv[2:4] + sys.argv[4:])
AX = (0, 1, 2, 3)
UNIT = 10 ** 9
TEN12 = 10 ** 12


def need(ok, what):
    if not ok:
        raise ValueError(what)


class Q:
    """an exact rational number"""
    __slots__ = ("p", "q")

    def __init__(s, p, q=1):
        need(q > 0, "denominator")
        g = gcd(p, q)
        s.p, s.q = p // g, q // g

    def __add__(s, o):
        o = o if isinstance(o, Q) else Q(o)
        return Q(s.p * o.q + o.p * s.q, s.q * o.q)
    __radd__ = __add__

    def __neg__(s):
        return Q(-s.p, s.q)

    def __sub__(s, o):
        return s + (-o if isinstance(o, Q) else -Q(o))

    def __rsub__(s, o):
        return -s + o

    def __mul__(s, o):
        o = o if isinstance(o, Q) else Q(o)
        return Q(s.p * o.p, s.q * o.q)
    __rmul__ = __mul__

    def over(s, o):
        o = o if isinstance(o, Q) else Q(o)
        need(o.p != 0, "division by zero")
        return Q(s.p * o.q, s.q * o.p) if o.p > 0 else Q(-s.p * o.q, -s.q * o.p)

    def sign(s, o):
        o = o if isinstance(o, Q) else Q(o)
        return s.p * o.q - o.p * s.q

    def __lt__(s, o): return s.sign(o) < 0

    def __le__(s, o): return s.sign(o) <= 0

    def __gt__(s, o): return s.sign(o) > 0

    def __ge__(s, o): return s.sign(o) >= 0

    def __eq__(s, o): return s.sign(o) == 0

    def __abs__(s): return Q(abs(s.p), s.q)

    def up(s, unit=UNIT):
        return -((-s.p * unit) // s.q)

    def down(s, unit=UNIT):
        return (s.p * unit) // s.q


def root_up(x):
    return Q(isqrt(x.down(TEN12 * TEN12)) + 1, TEN12)


def root_down(x):
    return Q(isqrt(x.down(TEN12 * TEN12)), TEN12)


def dec(x, k=6, lower=False):
    """decimal text of a nonnegative rational, rounded up, or down for a lower bound"""
    ten = int("1" + "0" * k)
    t = x.down(ten) if lower else x.up(ten)
    return str(t // ten) + "." + str(t % ten).zfill(k)


def move(x, a, k=1):
    y = list(x)
    y[a] += k
    return tuple(y)


def shell(v):
    return sum(abs(t) for t in v)


# ---------------------------------------------------------------- the path mean of one face
def reduced_words():
    """weight and links (link, sign) of every path from the centre 0 to the centre 3 e_0, retraced links cancelled"""
    out = []
    for z in product((-1, 0, 1), repeat=4):
        orders = list(permutations([a for a in AX if z[a]]))
        for left in orders:
            for right in orders:
                x, word = (0, 0, 0, 0), []
                for a, s in [(a, z[a]) for a in left] + [(0, 1)] * 3 + [(a, -z[a]) for a in reversed(right)]:
                    y = move(x, a, s)
                    e = (min(x, y), a)
                    if word and word[-1] == (e, -s):
                        word.pop()
                    else:
                        word.append((e, s))
                    x = y
                need(x == (3, 0, 0, 0), "path end")
                out.append((Q(1, 81 * len(orders) * len(orders)), word))
    return out


def crossing(e):
    return e[1] == 0 and e[0][0] == 1


WORDS = reduced_words()
need(sum((w for w, _ in WORDS), Q(0)) == 1, "weights")
need(all(sum(crossing(e) for e, _ in p) == 1 for _, p in WORDS), "every path crosses the face once")
need(all(len({e for e, _ in p}) == len(p) for _, p in WORDS), "no link twice in a word")
LEN1 = sum((w * len(p) for w, p in WORDS), Q(0))                      # E|P|
LEN2 = sum((w * (len(p) * len(p)) for w, p in WORDS), Q(0))           # E|P|^2
M_, N_ = {}, {}                                                       # E[l in P] and E[|P| ; l in P]
for w, p in WORDS:
    for e, _ in p:
        M_[e] = M_.get(e, Q(0)) + w
        N_[e] = N_.get(e, Q(0)) + w * len(p)
print("words", len(WORDS), "longest", max(len(p) for _, p in WORDS), "E|P| %d/%d" % (LEN1.p, LEN1.q), "E|P|^2 %d/%d" % (LEN2.p, LEN2.q), "links", len(M_))


# ---------------------------------------------------------------- one block: 80 sites, 216 internal links, eight faces
ORIGIN = (0, 0, 0, 0)
BLOCK = list(product((-1, 0, 1), repeat=4))
SITES = [v for v in BLOCK if v != ORIGIN]
AT = {v: i for i, v in enumerate(SITES)}
LINKS = [(v, a) for v in BLOCK for a in AX if v[a] < 1]
FACES = [(a, side) for a in AX for side in (0, 1)]
FAR = [max(shell(v), shell(move(v, a))) for v, a in LINKS]
ENDS = [[AT[p] for p in (v, move(v, a)) if p != ORIGIN] for v, a in LINKS]


def in_window(link, a, side):
    """a link of the block, seen in the window of its face in direction a; side 0: the block is the source, side 1: the target"""
    x, b = link

    def swap(k):
        return a if k == 0 else (0 if k == a else k)
    y = [x[swap(k)] for k in AX]
    if side:
        y[0] += 3
    return tuple(y), swap(b)


need((len(SITES), len(LINKS)) == (80, 216), "block")
MB = [sum((M_.get(in_window(l, a, s), Q(0)) for a, s in FACES), Q(0)) for l in LINKS]
NB = [sum((N_.get(in_window(l, a, s), Q(0)) for a, s in FACES), Q(0)) for l in LINKS]
MC = max((v for e, v in M_.items() if crossing(e)), key=lambda t: t.up())
NC = max((v for e, v in N_.items() if crossing(e)), key=lambda t: t.up())
need(sum(MB, Q(0)) + 4 * sum((v for e, v in M_.items() if crossing(e)), Q(0)) == 4 * LEN1, "every letter counted once per block")
for j in (1, 2, 3, 4):
    print("shell", j, "links", FAR.count(j), "occurrences <=", dec(max((t for t, f in zip(MB, FAR) if f == j), key=lambda t: t.up())),
          "weighted <=", dec(max((t for t, f in zip(NB, FAR) if f == j), key=lambda t: t.up())))
print("crossing link", "occurrences", dec(MC), "weighted <=", dec(NC))


# ---------------------------------------------------------------- squares at a face and deviations in the window with midpoint 3/2
def deviation(x, a):
    return Q(sum(abs(2 * x[j] - (3 if j == 0 else 0)) for j in AX if j != a), 4)


ACROSS = [(1,) + t for t in product((-1, 0, 1), repeat=3)]
PAIRS = [(x, j) for x in ACROSS for j in (1, 2, 3) if x[j] < 1]
SINGLE = sum(1 for x in ACROSS for j in (1, 2, 3) for k in (-1, 1) if abs(x[j] + k) > 1)
SIDES = sum((deviation(x, j) + deviation(move(x, 0), j) for x, j in PAIRS), Q(0))
TOPS = sum((deviation(x, 0) + deviation(move(x, j), 0) for x, j in PAIRS), Q(0))
TOPS2 = sum((deviation(x, 0) * deviation(move(x, j), 0) for x, j in PAIRS), Q(0))
HALF = Q(0)
for w, p in WORDS:
    t = Q(0)
    for e, _ in p:
        if crossing(e):
            t = t + deviation(*e).over(2)
            break
        t = t + deviation(*e)
    HALF = HALF + w * t * t
print("squares with one crossing link", SINGLE, "with two", len(PAIRS), "sums %d %d %d" % (SIDES.p, TOPS.p, TOPS2.p), "half word %d/%d" % (HALF.p, HALF.q))
need((SINGLE, len(PAIRS)) == (54, 54) and SIDES == 99 and TOPS == 99 and TOPS2 == 48 and HALF == Q(1057, 54), "counts of the sharper bound")

# ---------------------------------------------------------------- constants at the angle 1/A of the table and at the angle 1/B of the background
need(A_ >= 36 and B_ > A_, "angles")


def small(D):
    """1 - (lowest value of the pairing of the multiplier test) at the frame step D"""
    eps = HALF * D * D
    ex = 1 - eps
    eq = (2 * eps).over(2 * ex - eps)
    return eps, 2 * eps + (1 - ex + eps) * eq + (eq * eq).over(2)


def sharp(t):
    """bound of the multiplier of a field with angles at most t"""
    D = Q(101, 100) * t
    return (SINGLE * t + SIDES * t * D + TOPS2.over(2) * t * D * D).over(1 - small(D)[1])


d, dB = Q(1, A_), Q(1, B_)
DB = Q(101, 100) * dB
LAMBDA = small(DB)[1]
MU_CERT = Q(ROOM, 1000) * sharp(d)
MU_U = sharp(dB)
TOP2 = max((deviation(x, 0) + deviation(move(x, j), 0) + 2 * min(deviation(x, j), deviation(move(x, 0), j)) for x, j in PAIRS), key=lambda t: t.up())
print("multiplier of the background <=", dec(MU_U), "; covered by the certificate", dec(MU_CERT, lower=True), "; difference of two crossing velocities <= %d/%d D" % (TOP2.p, TOP2.q))


def invert(rows):
    n = len(rows)
    m = [r[:] + [Q(1 if i == j else 0) for j in range(n)] for i, r in enumerate(rows)]
    for i in range(n):
        p = Q(1).over(m[i][i])
        m[i] = [t * p if t.p else t for t in m[i]]
        for k in range(n):
            f = m[k][i]
            if k != i and f.p:
                m[k] = [s - f * t if t.p else s for s, t in zip(m[k], m[i])]
    return [r[n:] for r in m]


def bound(m, rounds=50):
    """upper bound of the spectral radius of a nonnegative matrix over UNIT: the largest (m v)_i / v_i, v positive"""
    v = [UNIT] * len(m)
    for _ in range(rounds):
        w = [sum(a * b for a, b in zip(r, v)) for r in m]
        top = max(w)
        v = [t * UNIT // top + 1000 for t in w]
    return max((Q(sum(a * b for a, b in zip(r, v)), v[i] * UNIT) for i, r in enumerate(m)), key=lambda t: t.up(TEN12))


def gram(m):
    return [[-((-sum(a * b for a, b in zip(r, s))) // UNIT) for s in m] for r in m]


def norm(m):
    return root_up(bound(gram(m)))


# the grounded block: K = (B*B)^-1 B*
SQ = [[Q(0)] * 80 for _ in range(80)]
for ends in ENDS:
    for i in ends:
        for j in ends:
            SQ[i][j] = SQ[i][j] + (1 if i == j else -1)
GREEN = invert(SQ)


def green(i, p):
    return GREEN[i][AT[p]] if p != ORIGIN else Q(0)


ABSK = [[abs(green(i, v) - green(i, move(v, a))).up() for v, a in LINKS] for i in range(80)]
FRAME = [d * Q(250, 249) * Q(f - 1, 2) for f in FAR]                  # |G_W - B| on each end of a link
MOVE = [(2 * (Q(250, 249) * (2 * f - 1) + 1).over(root_down(Q(3998, 1000))) + 1).up() for f in FAR]      # change of the frame of a link, per X
KE = [[0] * 80 for _ in range(80)]
KP = [[0] * 80 for _ in range(80)]
for i in range(80):
    for l in range(216):
        t = (FRAME[l] * ABSK[i][l]).up(1)
        for p in ENDS[l]:
            KE[i][p] += t
            KP[i][p] += ABSK[i][l]
RADIUS = bound(KE)
need(RADIUS < 1, "frame equation")
KC = [[-((-ABSK[i][l] * MOVE[l]) // UNIT) for l in range(216)] for i in range(80)]
OMEGA = [r[:] for r in KC]                                            # iterate w = KC + KE w, then add a little and test the inequality
for _ in range(30):
    cols = list(zip(*OMEGA))
    OMEGA = [[KC[i][l] - ((-sum(a * b for a, b in zip(KE[i], cols[l]))) // UNIT) for l in range(216)] for i in range(80)]
OMEGA = [[t + 1000 for t in r] for r in OMEGA]
for l in range(216):
    col = [OMEGA[p][l] for p in range(80)]
    need(all(UNIT * (col[i] - KC[i][l]) >= sum(a * b for a, b in zip(KE[i], col)) for i in range(80)), "bound of the generator")
print("frame equation contracts by", dec(RADIUS), "; |omega| <= X |w| times", dec(norm(OMEGA)))

# ---------------------------------------------------------------- the field U exp a(z) for z in the set
R, r = Q(1, RR), Q(1, RS)
XA = R
for _ in range(60):                                                   # the lift: |a| <= XA with XA = R + LEN2 R^2 / (2 alpha(XA)), rounded up at every step
    alpha = Q((1 - LAMBDA - LEN1 * XA).down(TEN12), TEN12)
    need(alpha > 0, "lift")
    XA = Q((R + (LEN2 * R * R).over(2 * alpha)).up(TEN12), TEN12)
XA = Q(XA.up(TEN12) + 1, TEN12)
alpha = 1 - LAMBDA - LEN1 * XA
Y = (LEN2 * R * R).over(2 * alpha)
need(alpha > 0 and R + Y < XA, "the lift stays inside")
X = XA
SEC = 2 * X * X
ANG_FACE = dB + r + SEC + TOP2 * DB * Y                               # angles of the squares: without or with two crossing links of one face
ANG_CORNER = dB + r + SEC + 4 * Y                                     # with four crossing links of four faces
need(ANG_FACE <= d and ANG_CORNER <= d, "angles stay below the angle of the table")
MOVE_FACE = r + SEC + 4 * dB * X + TOP2 * DB * Y                      # change of a square, seen from any corner
MOVE_CORNER = r + SEC + 4 * dB * X + 4 * Y
print("lift <=", dec(XA), "; angles <=", dec(ANG_FACE), dec(ANG_CORNER), "of", dec(d, lower=True), "; alpha >=", dec(alpha, lower=True))
MU_W = (SINGLE * ANG_CORNER + ANG_FACE * ((SIDES + TOPS) * DB + 4 * len(PAIRS) * X)).over(alpha)
need(MU_W <= MU_CERT, "multiplier")
DMU = (SINGLE * (MOVE_CORNER + dB * X) + MOVE_FACE * (SIDES + TOPS) * DB + ANG_FACE * 4 * len(PAIRS) * X + MU_U * LEN1 * X).over(alpha)
ONE = 1 + X * X
GRAD = [(6 * (MOVE_FACE + dB * X) + MU_U * n * X + DMU * m) * ONE for m, n in zip(MB, NB)]
GRAD_CR = (6 * (MOVE_CORNER + dB * X) + MU_U * NC * X + DMU * MC) * ONE
print("multiplier <=", dec(MU_W), "; its change <=", dec(DMU), "; gradient <=", dec(max(GRAD, key=lambda t: t.up())), "inside,", dec(GRAD_CR), "on crossing links")

# ---------------------------------------------------------------- conditions that the note of Review 137 states without a program, at this cap
def conditions():
    """(name, left side, right side): left <= right in exact numbers; series are cut with an upper bound of the rest"""
    x2 = X * X
    series = X                                                        # |R| <= c |a| |a'|^2, c = sum over k >= 2 of (k-1) 2^k X^(k-2) / (k+1)!; the rest is below X
    fact, power = 6, Q(4)
    for k in range(2, 14):
        series = series + ((k - 1) * power).over(fact)
        power = power * 2 * X
        fact = fact * (k + 2)
    u = 4 * X
    turn = 2 * u * (1 + (u * u).over(6) * (1 + u * u))                # the angle of a gauge transformation from its chord 4X
    longest = X + Q(81, 10) * X                                       # |a(s)| along the path of a gauge transformation: ends at most X, length at most 16.2 X

    def inverse2(t):
        """square of |J^-1(+-a) - 1| for |a| = t: t^2 + (1 - t cot t)^2, 1 - t cot t <= (t^2/3)(1 + t^2/5)"""
        c = (t * t).over(3) * (1 + (t * t).over(5))
        return t * t + c * c
    first = 2 * (Q(1, 3) * 2 * X + Q(8, 45) * X * x2)
    q_ = Q(250, 249) * d * Q(3, 2)
    return [("|R| 7/10", series, Q(7, 10)), ("1/J", Q(1).over(1 - x2.over(6)), 1 + x2), ("J", x2.over(3), 2 * x2), ("frame of a link", Q(3998, 1000), 4 - q_ * q_),
            ("mean over a block", Q(67, 12) * d * d, 1 - Q(249, 250) * Q(249, 250)), ("turn 81/10", turn, Q(81, 10) * X), ("frame along the path", inverse2(longest), Q(101, 100) * Q(101, 100) * longest * longest),
            ("frame 11/10", inverse2(X), Q(121, 100) * x2), ("block, first derivative", (1 + first) * (1 + first), Q(11, 10)), ("block, second derivative", 1 + Q(6, 5) * x2, Q(11, 10)),
            ("gradient of log det J", Q(2, 3) * (1 + x2), Q(1))]


LIST = conditions()
for name, left, right in LIST:
    need(left <= right, "condition: " + name)
print("conditions of the text", len(LIST), "hold")

# ---------------------------------------------------------------- losses
SUM2 = [[sum(OMEGA[p][k] for p in ends) for k in range(216)] for ends in ENDS]                          # |omega_x| + |omega_y|, per X
SHIFT = [[(FRAME[l] * SUM2[l][k]).up(1) for k in range(216)] for l in range(216)]
SLIDE = Q(max(MOVE), UNIT) + norm(SHIFT)                              # |D omega| <= SLIDE X |w| in the Euclidean norm of a block
LOSS = [[0] * 216 for _ in range(216)]
for l in range(216):
    c = 2 * GRAD[l] * X
    for k in range(216):
        LOSS[l][k] = (c * SUM2[l][k]).up(1)
QUAD = [[0] * 216 for _ in range(216)]
for l in range(216):
    c = (3 * GRAD[l] * X * X).up()
    row_ = SUM2[l]
    q = [c * t for t in row_]
    for i in range(216):
        f, row = row_[i], QUAD[i]
        for k in range(216):
            row[k] += f * q[k]
TOTAL = [[(LOSS[i][k] + LOSS[k][i] + 1) // 2 + QUAD[i][k] // (UNIT * UNIT) + 1 + ((Q(7, 10) * X * GRAD[i]).up() if i == k else 0) for k in range(216)] for i in range(216)]
LAM = bound(TOTAL, 40)
AT_FACES = [[(Q(OMEGA[i][l] * root_up(Q(shell(v))).up(), UNIT)).up(1) for l in range(216)] for i, v in enumerate(SITES)]
OM_CR = norm(AT_FACES)
PER_FACE = [[N_.get(in_window(l, a, s), Q(0)).up() for l in LINKS] for a, s in FACES]
N_IN = root_up(2 * bound(gram(PER_FACE)))
N_CR = root_up(sum((v * v for e, v in N_.items() if crossing(e)), Q(0)))
R27, R2 = root_up(Q(27)), root_up(Q(2))
LIFT_IN, LIFT_CR = (R27 * X * N_IN).over(alpha), (R27 * X * N_CR).over(alpha)

# ---------------------------------------------------------------- the density: the map is injective, and an upper bound of the second derivative of its logarithm
MEAN_MOVE = X + Q(81, 10) * X.over(2)                                 # mean over s of |a(s)|: ends at most X apart from 1, speed at most 16.2 X
ONCE = bound([[KE[i][p] + (Q(101, 100) * MEAN_MOVE * KP[i][p]).up(1) for p in range(80)] for i in range(80)])
need(ONCE < 1, "injective")
K_NORM = Q(1).over(root_down(Q(8521, 100000)))                        # lowest eigenvalue of B*B: Reading of 28 December, section 2
BLOCK_INV = K_NORM.over(1 - norm(KE) - norm(KP) * X * Q(11, 10))
need(BLOCK_INV > 0, "block operator")
GROW = 1 + root_up(LIFT_IN * LIFT_IN + LIFT_CR * LIFT_CR)
GROW = GROW * GROW                                                    # |a'|^2 <= GROW |w|^2
TOPN = max(NB, key=lambda t: t.up())
IA = Q(1).over(alpha)
D_BLOCK = 4 * BLOCK_INV * BLOCK_INV * Q(11, 10) + 2 * BLOCK_INV * R2 * Q(4, 6) * Q(11, 10)
D_FACE = 3 * TOPN * ((1 + IA) * IA + IA * IA) * GROW
D_MEAN = (3 * TOPN * (1 + IA) * GROW).over(1 - 2 * small(Q(101, 100) * d)[0])
D_LINK = 27 * X * TOPN * IA * GROW
DENS = D_BLOCK + D_FACE + D_MEAN + D_LINK
print("injective: contraction", dec(ONCE), "; D^2 log J <=", dec(DENS, 2))

# ---------------------------------------------------------------- the form T = D^2 F - D^2 log J / beta
KAPPAS, SQUARES = {}, {}
for text in open(KAPPA, encoding="utf-8"):
    part = text.rstrip("\n").split("|")
    if part[0] == "budgets":
        BI, BC = [Q(int(t), 10 ** 4) for t in part[1].split()]
    elif part[0] == "link":
        KAPPAS[tuple(map(int, part[1].split())), int(part[2])] = Q(int(part[3]), 10 ** 6)
    elif part[0] == "square":
        SQUARES[(tuple(map(int, part[1].split())),) + tuple(map(int, part[2].split()))] = Q(int(part[3]), 10 ** 6)
    elif part[0] == "end":
        need((len(KAPPAS), len(SQUARES)) == tuple(map(int, part[1].split())), "constants of the window")
need((len(KAPPAS), len(SQUARES)) == (459, 486), "constants of the window")
S_IN, S_CR = 8 * BI, BC                                               # kept back: eight windows for an internal link, one for a crossing link
F_IN, F_CR = Q(FI4, 10 ** 4), Q(FC4, 10 ** 4)
EXTRA = DENS.over(BETA)
KEEP_IN = S_IN * (1 - 2 * X * X - 2 * SLIDE * X) - LAM - 6 * GRAD_CR * X * X * OM_CR * OM_CR
KEEP_CR = S_CR * (1 - 2 * X * X) - Q(7, 10) * X * GRAD_CR
MIXED = 2 * (S_CR + GRAD_CR) * R2 * X * OM_CR
k = (F_CR + EXTRA).over((1 - LIFT_CR) * (1 - LIFT_CR))
AA, BB, OFF = KEEP_IN - F_IN - EXTRA - k * LIFT_IN * LIFT_IN, KEEP_CR - k, MIXED.over(2) + k * LIFT_IN
print("losses inside a block <=", dec(LAM), "and", dec(2 * SLIDE * X * S_IN), "of", dec(S_IN, lower=True), "; test", dec(AA, 6, True) if AA > 0 else "NEGATIVE", dec(BB, 6, True) if BB > 0 else "NEGATIVE", "against", dec(OFF, 6))
need(AA > 0 and BB > 0 and AA * BB >= OFF * OFF, "floors")

# ---------------------------------------------------------------- one link:  (n.w_l)^2 <= C T
FACE_ROW = [[N_.get(in_window(l, a, s), Q(0)) for l in LINKS] for a, s in FACES]


def size(v):
    return sum((t * t for t in v), Q(0))


def most(v):
    return max(v, key=lambda t: t.up(TEN12))


C_IN, C_CR = [], []
for l, link in enumerate(LINKS):
    one = Q(1).over(sum((Q(1).over(KAPPAS[in_window(link, a, s)]) for a, s in FACES), Q(0)))
    C_IN.append(one * ONE * ONE + (X * X * ONE * ONE * size([Q(t, UNIT) for t in SUM2[l]])).over(F_IN))
for (x, a), kap in KAPPAS.items():
    if a == 0 and x[0] == 1:
        i = AT[(1,) + x[1:]]
        row = [Q(t, UNIT) * ONE for t in OMEGA[i]]
        far_ = [Q(t, UNIT) * ONE for t in OMEGA[AT[(-1,) + x[1:]]]]
        s1 = size([p + q_.over(alpha) for p, q_ in zip(row, FACE_ROW[0])]) + size([p + q_.over(alpha) for p, q_ in zip(far_, FACE_ROW[1])])
        C_CR.append(kap * ONE * ONE + (X * X * s1).over(F_IN) + (X * X * N_CR * N_CR).over(alpha * alpha * F_CR))
need((len(C_IN), len(C_CR)) == (216, 27) and FACES[0] == (0, 0) and FACES[1] == (0, 1), "links")
CI, CC = most(C_IN), most(C_CR)
SI, SC = root_up(CI), root_up(CC)
print("one component on a link: internal <=", dec(CI), "crossing <=", dec(CC))

# ---------------------------------------------------------------- one square:  (n.Phi_p(w))^2 <= C T
TWO = most([size([p + q_ for p, q_ in zip(FACE_ROW[i], FACE_ROW[j])]) for i in range(8) for j in range(i) if FACES[i][0] != FACES[j][0]])
YF = root_up((X * X * 2 * most([size(t) for t in FACE_ROW])).over(alpha * alpha * F_IN) + (X * X * N_CR * N_CR).over(alpha * alpha * F_CR))      # |y'_f|
Y4 = root_up((X * X * 4 * TWO).over(alpha * alpha * F_IN) + (X * X * 4 * N_CR * N_CR).over(alpha * alpha * F_CR))                               # sum over the four faces of a corner
SITE = [root_up((X * X * size([Q(t, UNIT) for t in row])).over(F_IN)) for row in OMEGA]                  # |omega_c|
CORNER = 1 + (8 * X + 4 * dB) * (SC + YF) + Y4 + 2 * d * most(SITE)
DW = Q(101, 100) * d
ROOT = {e: root_up(v) for e, v in KAPPAS.items()}


def centre(x):
    return (0, 0, 0, 0) if x[0] <= 1 else (3, 0, 0, 0)


def frame_loss(x, a, b):
    """root of the bound of the flat curl, plus the turn of the velocities to one corner, best corner"""
    xa, xb = move(x, a), move(x, b)
    links = ((x, a), (xa, b), (xb, a), (x, b))
    best = None
    for c in (x, xa, xb, move(xa, b)):
        total = Q(0)
        for u, v in ((0, 1), (3, 2), (1, 0), (2, 3)) if c in (x, move(xa, b)) else ((0, 3), (1, 2), (3, 0), (2, 1)):
            e, f = links[u], links[v]                                 # e and f follow each other on one side of the square
            first = c in (e[0], move(*e))                             # e starts at the corner c and is carried through f
            total = total + ((deviation(*e) + 2 * deviation(*f)) if first else deviation(*e)) * DW * ROOT[e]
        site = tuple(p - q_ for p, q_ in zip(c, centre(c)))
        total = total + 2 * d * (SITE[AT[site]] if site != ORIGIN else Q(0))
        best = total if best is None or total < best else best
    return best


FACE_SQ, BLOCK_SQ = [], []
for (x, a, b), kap in SQUARES.items():
    if a == 0 and x[0] == 1:                                          # two links cross the face
        FACE_SQ.append(root_up(kap) + frame_loss(x, a, b) + X * (4 * SC + 4 * SI + 4 * YF) + 4 * dB * (SC + YF) + (TOP2 * DB + 4 * dB) * YF)


def seen(x, a, b, face):
    e, f = in_window((x, a), *face), in_window((x, b), *face)
    y, p, q_ = e[0], e[1], f[1]
    return (y, p, q_) if p < q_ else (y, q_, p)


for x in BLOCK:
    for a in AX:
        for b in range(a + 1, 4):
            if x[a] < 1 and x[b] < 1:
                views = [seen(x, a, b, f) for f in FACES]
                one = Q(1).over(sum((Q(1).over(SQUARES[v]) for v in views), Q(0)))
                BLOCK_SQ.append(root_up(one) + most([frame_loss(*v) for v in views]) + (8 * X + 4 * dB) * SI)
need((len(FACE_SQ), len(BLOCK_SQ)) == (54, 216), "squares")
CS = [t * t for t in (CORNER, most(FACE_SQ), most(BLOCK_SQ))]
print("one component on a square: at a corner <=", dec(CS[0]), "at a face <=", dec(CS[1]), "inside <=", dec(CS[2]))
CL, CQ = max(CI, CC, key=lambda t: t.up(TEN12)), most(CS)
print("eight standard deviations at beta %d: links %s of %s, squares %s of %s" % (BETA, dec(8 * root_up(CL.over(BETA))), dec(R, lower=True), dec(8 * root_up(CQ.over(BETA))), dec(r, lower=True)))
need(64 * CL <= BETA * R * R and 64 * CQ <= BETA * r * r, "eight standard deviations")
print("PASS")
