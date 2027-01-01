#!/usr/bin/env python3
"""The full measure of one blocking step: bad blocks cost action.  First program: the constants of Draft 7.  Whole numbers only.
1. three inequalities for fields without divergence on a block or on two neighbouring blocks, by elimination (section 4)
2. bounds of single links from cover143.py (Draft 6), run as a child process with its table of cases changed (section 2)
3. the repair inequality (section 5), the largest square of the repaired field, the densities, the Jacobian and the sum (sections 6, 7)
usage: python3 -I -B full144.py"""
import hashlib
import subprocess
import sys
import tempfile
from itertools import permutations, product
from pathlib import Path

COVER = Path(__file__).resolve().parent.parent / "coverage" / "cover143.py"
DIGEST = "82fe18ed9fb9869f439c3fc047ae5aa5b88e4ae1a4250360a6056760a6c6fc8f"
AX = (0, 1, 2, 3)
U = 10 ** 30                                                          # unit of all estimates, rounded up
F = 1 << 80                                                           # unit of the eliminations

# ---------------------------------------------------------------- the choice of the constants
BENT = 2800                                                           # a block is bad if it owns a square with an angle above 1/2800
COARSE = 333333333                                                    # the squares of the coarse field have angles at most 3*10^-9
ETA = 10 ** 11                                                        # the averages are fixed up to eta, e^(-10^6) <= eta <= 10^-11
LOG_ETA = 10 ** 6
RATE = 35                                                             # the weight falls by e^(-1/35) from block to block
GOOD = 1300                                                           # the repaired field has angles at most 1/1300
POWER = 19
BETA = 9 ** POWER
SHARE = 3 * 10 ** 7                                                   # a bad block costs e^(-beta/SHARE)


def need(ok, what):
    if not ok:
        raise ValueError(what)


def q(a, b=1):
    return -((-a * U) // b)


def x(*v):
    o = v[0]
    for t in v[1:]:
        o = -((-o * t) // U)
    return o


def over(a, b):
    """a / b rounded up, b > 0 a lower bound"""
    need(b > 0, "division")
    return -((-a * U) // b)


def root(a):
    """a number over U whose square is at least a"""
    lo, hi = 0, max(a, U) + 1
    while hi - lo > 1:
        m = (lo + hi) // 2
        lo, hi = (lo, m) if m * m >= a * U else (m, hi)
    return hi


def exp(a):
    """upper bound of e^a for 0 <= a <= 1"""
    need(0 <= a <= U, "exponential")
    total, term = U, U
    for k in range(1, 40):
        term = -((-term * a) // (U * k))
        total += term
    return total + 2 * term


def exp_minus(a):
    """upper bound of e^(-a), a >= 0"""
    k = 0
    while a > U:
        a = a // 2
        k += 1
    low, term = U, U                                                  # lower bound of e^a
    for j in range(1, 40):
        term = term * a // (U * j)
        low += term
    v = -((-U * U) // low)
    for _ in range(k):
        v = x(v, v)
    return v


def text(v, k=6):
    ten = int("1" + "0" * k)
    t = -((-v * ten) // U)
    return "%d.%s" % (t // ten, str(t % ten).zfill(k))


def power(v, down=False):
    """v over U as d.ddd*10^k, rounded up or down"""
    k = len(str(v)) - len(str(U))
    ten = int("1" + "0" * (abs(k) + 3))
    a, b = (v * 1000, U * (ten // 1000)) if k >= 0 else (v * ten, U)
    d = a // b if down else -(-a // b)
    return "%d.%s*10^%d" % (d // 1000, str(d % 1000).zfill(3), k)


# ---------------------------------------------------------------- section 4: three quadratic inequalities
def move(p, a, k=1):
    return tuple(p[j] + (k if j == a else 0) for j in AX)


def region(last):
    """the block with centre 0, or this block and its neighbour in direction 0: links, squares, divergences at the sites that are not centres"""
    sites = [(s,) + t for s in range(-1, last + 1) for t in product((-1, 0, 1), repeat=3)]
    have = set(sites)
    links = [(p, a) for p in sites for a in AX if move(p, a) in have]
    at = {e: i for i, e in enumerate(links)}
    squares = [((p, a), (move(p, a), b), (move(p, b), a), (p, b)) for p in sites for a in AX for b in range(a + 1, 4) if move(p, a) in have and move(p, b) in have]
    across = [e for e in links if e[1] == 0 and e[0][0] == 1]
    gone = set(across)
    rows = []
    for p in sites:
        if p not in ((0, 0, 0, 0), (3, 0, 0, 0)):
            rows.append([(at[p, a], 1) for a in AX if (p, a) in at and (p, a) not in gone] + [(at[move(p, a, -1), a], -1) for a in AX if (move(p, a, -1), a) in at and (move(p, a, -1), a) not in gone])
    return links, at, squares, across, rows


def positive(m):
    """is the symmetric matrix m (whole numbers over F) positive?  Elimination with rounding.  One step changes an entry by at most |s|/F + 1 too much, s an entry of the pivot row, so all steps together change the matrix by at most n * n * (largest |s|/F + 1) in norm.  That is taken from the diagonal first; the largest |s| is checked"""
    n = len(m)
    m = [[t for t in r] for r in m]
    for i in range(n):
        m[i][i] -= 400 * n * n
    for k in range(n):
        p = m[k][k]
        if p <= 0:
            return False
        row = [(j, t) for j, t in enumerate(m[k][k + 1:], k + 1) if t]
        need(all(abs(t) < 399 * F for j, t in row), "rounding errors")
        for i, t in row:
            c = t * F // p
            r = m[i]
            for j, s in row:
                if j >= i:
                    r[j] -= c * s // F
    return True


def form(links, at, squares, rows, weight, take):
    """sum of weight times curl^2 + 64 (divergences)^2 - sum of take times link^2, over F"""
    n = len(links)
    m = [[0] * n for _ in range(n)]
    for s in squares:
        w = weight(s)
        v = list(zip((at[e] for e in s), (1, 1, -1, -1)))
        for i, a in v:
            for j, b in v:
                m[i][j] += a * b * w
    for r in rows:
        for i, a in r:
            for j, b in r:
                m[i][j] += 64 * a * b * F
    for e, i in at.items():
        m[i][i] -= take(e)
    return m


def quadratic():
    links, at, squares, across, rows = region(1)
    need((len(links), len(squares), len(rows), len(across)) == (216, 216, 80, 0), "block")
    sides = lambda e: sum(e[0][j] != 0 for j in AX if j != e[1])
    need(positive(form(links, at, squares, rows, lambda s: F * 100 // 199, lambda e: F)), "sum |b|^2 <= (100/199) sum curl^2 on a block")
    need(positive(form(links, at, squares, rows, lambda s: F * 5 // 4, lambda e: F * sides(e))), "sum n |b|^2 <= (5/4) sum curl^2 on a block")
    n = len(rows)                                                     # the flat gradient B: sum |B eta|^2 >= sum |eta|^2 / 20 if eta = 0 at the centre
    vec = [dict(r) for r in rows]
    need(positive([[F * sum(a * vec[j].get(i, 0) for i, a in rows[k]) - (F // 20 if j == k else 0) for j in range(n)] for k in range(n)]), "lowest eigenvalue of the gradient")
    links, at, squares, across, rows = region(4)
    need((len(links), len(squares), len(rows), len(across)) == (459, 486, 160, 27), "two blocks")
    gone = set(across)
    between = lambda s: any(e in gone for e in s)
    need(sum(map(between, squares)) == 54, "squares between the blocks")
    m = form(links, at, squares, rows, lambda s: F * 27 // 10 if between(s) else F * 51 // 100, lambda e: F if e in gone else 0)
    for e in across:                                                  # the sum over the 27 crossing links is zero
        for f in across:
            m[at[e]][at[f]] += 64 * F
    need(positive(m), "sum |x|^2 <= (27/10) sum between + (51/100) sum inside on two blocks")


quadratic()
SQ_IN, SQ_SIDE, SQ_FACE, SQ_BLOCK = q(100, 199), q(5, 4), q(27, 10), q(51, 100)
print("on a block: sum |b|^2 <= (100/199) sum curl^2, sum n|b|^2 <= (5/4) sum curl^2; on two blocks: sum |x|^2 <= (27/10) sum between + (51/100) sum inside: proved by elimination")


# ---------------------------------------------------------------- paths of a face
def paths():
    """largest number of internal links on a path; sum over the links of (mean number of visits)^2; mean of (length of the path; visits) summed over the eight faces of a block for internal links, and for crossing links"""
    visits, long_, most = {}, {}, 0
    for z in product((-1, 0, 1), repeat=4):
        orders = list(permutations([a for a in AX if z[a]]))
        w = 46656 // (81 * len(orders) ** 2)
        for left in orders:
            for right in orders:
                p, walk = (0, 0, 0, 0), []
                for a, s in [(a, z[a]) for a in left] + [(0, 1)] * 3 + [(a, -z[a]) for a in reversed(right)]:
                    y = move(p, a, s)
                    e = (min(p, y), a)
                    if walk and walk[-1] == e:
                        walk.pop()
                    else:
                        walk.append(e)
                    p = y
                need(sum(e[1] == 0 and e[0][0] == 1 for e in walk) == 1, "one crossing link")
                most = max(most, len(walk) - 1)
                for e in walk:
                    visits[e] = visits.get(e, 0) + w
                    long_[e] = long_.get(e, 0) + w * len(walk)
    across = {e for e in visits if e[1] == 0 and e[0][0] == 1}
    need(len(across) == 27 and {visits[e] for e in across} == {1728}, "each crossing link has the weight 1/27")
    load = {}
    for (p, b), v in long_.items():
        if (p, b) not in across:
            for a in AX:
                order = [a if k == 0 else (0 if k == a else k) for k in AX]
                e = tuple((p[order[k]] + 1) % 3 - 1 for k in AX), order[b]
                load[e] = load.get(e, 0) + v
    return most, q(sum(v * v for v in visits.values()), 46656 * 46656), q(max(load.values()), 46656), q(max(long_[e] for e in across), 46656)


MOST, MEAN2, LOAD, LOAD_X = paths()
d1, dC, eta, r = q(1, BENT), q(1, COARSE), q(1, ETA), q(1, RATE)


def single_links():
    """bounds of the links by cover143.py for squares of U at most 1/COARSE and squares of W at most 1/BENT"""
    data = COVER.read_bytes()
    need(hashlib.sha256(data).hexdigest() == DIGEST, "digest of cover143.py")
    s = data.decode()
    i, j = s.index("SET = [  # background"), s.index("for nu, nw, rl, rs, wi, wc, wx in SET:")
    with tempfile.TemporaryDirectory() as tmp:
        p = Path(tmp).joinpath("cover.py")
        p.write_text(s[:i] + "SET = [(%d, %d, 173, 205, 0, 0, 0)]\n" % (COARSE, BENT) + s[j:])
        run = subprocess.run([sys.executable, "-I", "-B", str(p)], capture_output=True, text=True)
    need(run.returncode == 0 and run.stdout.endswith("PASS\n"), "cover143.py")
    row = [t for t in run.stdout.split("\n") if t.startswith("background")][0]
    a, b = row.split("links of z at most ")[1].split(" between blocks")[0].split(" inside, ")
    whole = lambda t: q(int(t.replace(".", "")), int("1" + "0" * len(t.split(".")[1])))
    return whole(a), whole(b)


bi, bc = single_links()
bc += 2 * eta                                                         # averages up to eta
shift = q(1, 20000)                                                   # bound of the shift s_f, checked below
bw = bc + 2 * shift                                                   # crossing links on all ways
K0 = bw + MOST * bi + eta                                             # largest turn along a path, on all ways
need(x(q(101, 100), eta) + x(q(56, 100), K0, K0) <= shift, "the shift")
KP = over(K0, U - K0)
ef = x(KP, bc + shift + MOST * bi)                                    # largest e_f
hat = bc + shift + ef                                                 # largest velocity of a crossing link
print("single links: inside %s, between %s; shift %s; turn along a path <= %s; at most %d internal links on a path" % (text(bi), text(bc), text(shift), text(K0), MOST))

# ---------------------------------------------------------------- section 5
rc, rf = exp(r) - U, exp(r // 2 + 1) - U                              # relative differences of the weights at a corner and at one face
cc = x(q(3, 2), rc, rc)
cf = max(x(q(3, 2), rf, rf), x(q(55, 100), r, r))                     # the second number belongs to face squares that touch a bad block, and it is the larger one
need(cc >= cf and 21 * cc >= x(q(44, 10), r, r) and x(q(21, 20), cc) >= x(q(11, 10), r, r), "corner")
far = exp(2 * r)                                                      # weights of a square and of a square that bounds it
extra = x(21 * 27 * U, KP, KP, MEAN2)
A1 = x(q(21, 20) + extra, SQ_FACE)                                    # sum of the q_l of a face <= A1 between + A2 inside
A2 = x(q(21, 20) + extra, SQ_BLOCK) + x(extra, SQ_IN)
top_sum = 4 * hat                                                     # largest sum of the four velocities of a square
pass_ = over(U, U - K0)
second = x(pass_, hat + MOST * bi, hat + MOST * bi)                   # second variation of the shift of one face
theta = top_sum + d1                                                  # a first bound of the angles between U and W; improved by near convexity
for _ in range(20):
    theta = min(theta, root(x(q(1001, 1000), d1, d1) + x(theta, x(top_sum, top_sum) + 4 * second) // 4 + 1))
turn2 = 2 * (2 * bw + 2 * bi)
both = q(54) + 54 * turn2
w_cross = 12 * (cc + cf)                                              # 4 (k cc + (6-k) cf) for k <= 3
half = q(1, 2)
sec_block = x(pass_, x(LOAD, SQ_IN) + 8 * x(LOAD_X, A2))
sec_face = x(pass_, LOAD_X, A1)
KB = 4 * x(cf, SQ_SIDE) + 8 * x(w_cross, A2) + x(half, theta, 24 * (SQ_IN + 8 * A2) + x(both, sec_block))
KF = x(w_cross, A1) + x(half, theta, 24 * A1 + x(both, sec_face))
KK = x(far, max(KB, KF))
lam = max(4 * bi, 2 * bi + 2 * bw)                                    # from the curl of b to the angles of W
KL = x(far, 24 * max(SQ_IN + 8 * A2, A1))
SIG = over(U, U - x(q(55, 100), lam, root(KL)))
LOSS = x(2 * U, q(1001, 1000), q(21, 20), KK, SIG, SIG)
print("repair: the weights cost %s of the action, one half is saved; largest angle on the way %s" % (text(LOSS), text(theta)))
need(2 * LOSS <= U, "the weights cost less than they save")


def edge(k):
    return exp_minus(k * U // RATE)                                   # e^(-k/RATE), upper bound


def coth(k):
    """(1 + t)/(1 - t), t = e^(-k/RATE)"""
    t = edge(k)
    return over(U + t, U - t)


c1 = coth(1)
SUM1 = x(c1, c1, c1, c1)                                              # sum over the blocks of e^(-distance/RATE)
e0 = dC + x(q(405, 100), eta)                                         # corner squares with z = 0
t_low = (U // BENT) * (U // BENT) // (2 * U) * 999999 // 10 ** 6      # lower bound of 1 - cos(1/BENT)
NEAR = x(864 * U, q(11, 2), e0, e0)                                   # the squares that touch a bad block
ADD = x(exp(r), 54 * SUM1, q(3, 4), e0, e0) + NEAR + x(x(KK, SIG, SIG, 21 * U), x(216 * SUM1, exp(r)), x(lam, 2 * eta), x(lam, 2 * eta))
print("action of one bad square >= %s; added by the coarse field and the averages <= %s, of this at squares that touch a bad block %s" % (power(t_low, True), power(ADD), power(NEAR)))
need(4 * ADD <= t_low, "a quarter of the action of one bad square")

# ---------------------------------------------------------------- the largest square of the repaired field
top = x(d1, d1) + 2 * (x(q(3, 4), e0, e0) + x(half, theta, x(top_sum, top_sum) + 4 * second) + x(cc, top_sum, top_sum))
near = x(r, top_sum + 4 * ef) + e0                                    # squares that touch a bad block
biggest = max(root(x(q(1001, 1000), top)), near) + q(1, 10 ** 7)
print("squares of the repaired field <= %s, allowed %s" % (text(biggest), text(q(1, GOOD))))
need(biggest * GOOD <= U, "nearly flat")

# ---------------------------------------------------------------- sections 6 and 7
part = x(q(448, 100), q(413, 100), bi)                                # |M0^-1 dE| <= sqrt(20) sqrt(17) |b|
need(448 ** 2 >= 200000 and 413 ** 2 >= 170000, "roots")
DENS_B = over(648 * part, U - part)                                   # log density of a block per unit of the weight
DENS_F = 6 * over(x(q(11, 10), K0), U - K0) + x(27 * U, hat, bw)
need(hat + MOST * bi <= x(q(11, 10), K0), "velocities along a path")
need(DENS_B <= 12 * U and DENS_F <= U // 10, "densities")
JAC = 0
for k in range(1, 4001):
    c = coth(k)
    c3 = x(c, c, c)
    c4 = x(c3, c)
    JAC += (408 * (c4 - U) + 78 * (4 * c4 + 4 * c3 - 8 * U)) // k + 1
JAC += 8000 * 41 * edge(4000)                                         # the terms after the last one: 408*8.01 t + 78*(4*8.01 + 4*6.01) t <= 8000 t
DENS = 12 * SUM1 + 8 * SUM1 // 10
ln9, ln10 = q(2197225, 10 ** 6), q(2302586, 10 ** 6)                  # upper bounds of ln 9 and ln 10
L = 4 * ln10 + POWER * ln9                                            # the inner links move by at most 1/(10^4 beta)
INSIDE = 136 * 3 * U + U + 408 * (L + 3 * U) + 8 * (27 * 3 * U + U + 78 * (L + 2 * U) + 3 * L + 3 * LOG_ETA * U + 3 * U) + U
GAIN = BETA * (t_low - ADD)
print("per bad block: beta times action >= %s; Jacobian <= %s, densities <= %s, the block itself <= %s" % (power(GAIN, True), power(JAC), power(DENS), power(INSIDE)))
need(GAIN - JAC - DENS - INSIDE >= BETA * U // SHARE, "the number of the theorem")
need((t_low - ADD) * SHARE - U >= 2 * 1100 * U * SHARE // BETA, "growth with beta")
print("so for beta >= 9^%d each bad block costs a factor of at most e^(-beta/(3*10^7)); at 9^%d the exponent is %s" % (POWER, POWER, power(GAIN - JAC - DENS - INSIDE, True)))
print("PASS")
