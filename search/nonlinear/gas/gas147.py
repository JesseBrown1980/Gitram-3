#!/usr/bin/env python3
"""Decay at every distance, first program of Draft 10.  Whole numbers only.
1. the set K and the curvature on it with weights that fall by 1/24 per block: decay146.py (Draft 9) as a child process with one constant changed
2. the price of a defect block: full144.py (Review 144) as a child process, with the walls of K in place of the links near good blocks
3. the cut of the repair
4. the gas of clusters: interaction of two clusters, influence on an observable, the three inequalities of section 5
usage: python3 -I -B gas147.py"""
import hashlib
import subprocess
import sys
import tempfile
from itertools import product
from math import isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
DECAY = HERE.parent.joinpath("decay", "decay146.py")
FULL = HERE.parent.joinpath("full", "full144.py")
SHA_DECAY = "37a129a83397e76f9a3b332f626b589b909fa400b65a449844d2bc0665683fad"
SHA_FULL = "97eb76f44172facbe5caa2a8c2563cbea2ba4661ce1a964993558a68285fb349"
T = 10 ** 30                                                          # unit, rounded up

# ---------------------------------------------------------------- the choice of the constants
POWER = 23
BETA = 9 ** POWER
COARSE = 25 * 10 ** 9                                                 # squares of the coarse field at most 4*10^-11
BENT = 10 ** 5                                                        # a field with smaller squares lies in K
BOUND = (26, 10 ** 5)                                                 # largest square on K
SHARED = 9                                                            # one bent square may have to pay for nine defect blocks
REPAIR = 28                                                           # rate of the repair
CUT = 1500                                                            # the repair stops here; clusters are separated by more than twice this
FAST, SLOW = 24, 25                                                   # rate of the decay on K; rate of the theorem
PRICE = 3 * 10 ** 11                                                  # q = e^(-beta/PRICE)
LEFT = 4 * 10 ** 11                                                   # the gas gives e^(-beta/LEFT)
TIMES = 300                                                           # upper bound of the curvature, Draft 9
PAIR, SEEN = 4, 604                                                   # interaction <= PAIR beta |g||g'| e^(-distance/24); influence <= SEEN sqrt(beta |g|) e^(-distance/24)
FIRST = 110000                                                        # constant of the theorem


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


def exp(a, b):
    """upper bound of e^(a/b), a/b <= 1"""
    need(0 <= a <= b, "exponential")
    v = q(a, b)
    total, term = T, T
    for k in range(1, 40):
        term = -((-term * v) // (T * k))
        total += term
    return total + 2 * term


def exp_minus(a, b):
    """upper bound of e^(-a/b)"""
    low, term = T, T
    for j in range(1, 40):
        term = term * T // (b * T * j)
        low += term                                                   # lower bound of e^(1/b)
    one, v = -((-T * T) // low), T
    while a:
        if a % 2:
            v = x(v, one)
        one, a = x(one, one), a // 2
    return v


def ln(n):
    """upper bound of ln n, in thousandths"""
    return 2303 * len(str(n))


def power(v):
    k = len(str(v)) - len(str(T))
    ten = int("1" + "0" * (abs(k) + 3))
    a, b = (v * 1000, T * (ten // 1000)) if k >= 0 else (v * ten, T)
    d = -(-a // b)
    return "%d.%s*10^%d" % (d // 1000, str(d % 1000).zfill(3), k)


def child(path, sha, pairs):
    data = path.read_bytes()
    need(hashlib.sha256(data).hexdigest() == sha, "digest of " + path.name)
    s = data.decode()
    for old, new in pairs:
        need(s.count(old) == 1, "constant of %s: %s" % (path.name, old))
        s = s.replace(old, new)
    with tempfile.TemporaryDirectory() as tmp:
        p = Path(tmp).joinpath("child.py")
        p.write_text(s)
        run = subprocess.run([sys.executable, "-I", "-B", str(p)], capture_output=True, text=True)
    need(run.returncode == 0 and run.stdout.endswith("PASS\n"), path.name + ": " + run.stderr[-300:])
    return run.stdout.split("\n")


# ---------------------------------------------------------------- 1. K and its curvature, rate 1/24
need(FAST < SLOW and COARSE >= 10 ** 10 and POWER >= 22, "stronger than the hypotheses of Draft 9")
rows = child(DECAY, SHA_DECAY, (("d1, dC, eta, mu = q(1, BENT), q(1, COARSE), q(1, ETA), q(1, RATE)", "d1, dC, eta, mu = q(1, BENT), q(1, COARSE), q(1, ETA), q(1, %d)" % FAST),
                                ("HERE = Path(__file__).resolve().parent\n", "HERE = Path(%s)\n" % repr(str(DECAY.parent)))))
print("the set K of Draft 9 with the rate 1/%d:" % FAST)
print("\n".join("  " + t for t in rows if t.startswith(("K:", "curvature", "floor", "upper", "one frozen"))))

# ---------------------------------------------------------------- 2. the price of a defect block
LI, LC = q(16, 10 ** 6), q(631, 10 ** 7)                              # links on K: internal, crossing (x and the shift)
need(4 * max(LI, LC) + q(1, COARSE) <= q(*BOUND), "squares on K")
rows = child(FULL, SHA_FULL, (("BENT = 2800 ", "BENT = %d " % BENT), ("COARSE = 333333333 ", "COARSE = %d " % COARSE), ("ETA = 10 ** 11 ", "ETA = 10 ** 12 "), ("RATE = 35 ", "RATE = %d " % REPAIR),
                              ("POWER = 19\n", "POWER = %d\n" % POWER), ("SHARE = 3 * 10 ** 7 ", "SHARE = %d " % PRICE), ("shift = q(1, 20000) ", "shift = q(1, 10 ** 7) "),
                              ("bi, bc = single_links()", "bi, bc = q(16, 10 ** 6), q(631, 10 ** 7)"), ("d1, dC, eta, r = q(1, BENT),", "d1, dC, eta, r = q(%d, %d)," % BOUND),
                              ("(2 * U) * 999999 // 10 ** 6", "(2 * U) * 999999 // 10 ** 6 // %d" % SHARED), ("e^(-beta/(3*10^7))", "e^(-beta/(3*10^11))")))
print("price of a defect block:")
print("\n".join("  " + t.replace("one bad square", "one bent square, shared by nine,").replace("bad block", "defect block") for t in rows[2:-2] if not t.startswith("squares of")))

# ---------------------------------------------------------------- 3. the cut
speed = x(q(1001, 1000), LC)
one = x(q(*BOUND), 4 * speed) + 8 * x(speed, speed)
reach = exp_minus(CUT - 1, REPAIR)
cutcost = x(4 * 8 * (CUT + 4) ** 3 * 486 * reach, x(q(101, 100), one))
need(10 ** 5 * cutcost <= q(1, 2 * BENT * BENT * SHARED), "the cut")
print("the cut at the distance %d costs %s for each defect block, less than a hundred-thousandth of its price" % (CUT, power(cutcost)))

# ---------------------------------------------------------------- 4. the gas
SEP = 2 * CUT                                                         # two clusters are more than this apart; a cluster of k blocks has a diameter of at most SEP (k - 1)
NEAR = (2 * SEP + 1) ** 4                                             # blocks within SEP
ball = {}
for k in range(6):
    ball[k] = sum(sum(map(abs, p)) <= k for p in product(range(-k, k + 1), repeat=4))
need([ball[k] for k in range(4)] == [1, 9, 41, 129], "blocks near a block")
frozen = x(q(1, 10), 216 * x(q(16, 10 ** 6), q(16, 10 ** 6)) + 108 * x(q(63, 10 ** 6), q(63, 10 ** 6))) + q(10 ** 4, BETA)      # |xi|^2/beta for a block with four faces
differ = 4 * ball[3] * frozen                                         # |xi - xi'|^2/beta for one block of a cluster
pair = x(TIMES ** 2 * differ, exp(10, FAST))
seen2 = x(TIMES ** 4 * differ, exp(7, FAST), exp(7, FAST))
need(pair <= PAIR * T and seen2 <= SEEN ** 2 * T, "interaction and influence")
need(SEEN ** 2 * BETA >= 16, "clusters near the observable: 2 <= SEEN sqrt(beta) e^(-2/24)")
need(x(TIMES ** 2 * T, exp(4, FAST)) <= FIRST * T, "constant of the theorem")
print("interaction of two clusters <= %s beta |g||g'| e^(-distance/24); influence <= %s sqrt(beta |g|) e^(-distance/24)" % (power(pair), power(q(isqrt(seen2 * T) + 1, T))))
TAIL = (2 * SLOW * FAST // (SLOW - FAST) + 1) ** 4                    # sum over Z^4 of e^(-|y|(1/24 - 1/25)) = coth(1/1200)^4 <= 1201^4
cost = BETA * 1000 // PRICE                                           # -ln q, in thousandths, rounded down
diam = -(-SEP * 1000 // SLOW)                                         # e^(SEP/25)
need(1000 + 693 + ln(NEAR) + 3000 + diam <= cost, "number of clusters")                   # e NEAR q e^(3 + SEP/25) <= 1/2
a = ln(8 * NEAR) + 2 * diam + 2000                                    # neighbours that are not separated: NEAR e^(SEP/25) 2 q e^(1 + SEP/25) <= 1/4
b = ln(8 * PAIR * TAIL) + ln(BETA) + diam + 3000                      # separated: PAIR beta TAIL 2 q e^(2 + SEP/25) <= 1/4
need(max(a, b) <= cost, "the influence of a cluster on other clusters is at most one half")
c = ln(4 * SEEN ** 2 * TAIL) + ln(BETA) + diam + 3000                 # 2 SEEN^2 beta n TAIL 2 q e^(2 + SEP/25) <= n e^(-beta/LEFT)
room = BETA * 1000 // PRICE - (BETA * 1000 // LEFT + 1) - 1
need(c <= room and LEFT > PRICE, "what the gas leaves")
need(ln(BETA) >= 2000 and room // 1000 > 2 * ln(BETA), "growth with beta")                # both sides of every inequality: ln beta against a multiple of beta
print("gas: -ln q >= %d; needed %d, %d and %d; left %d" % (cost // 1000, a // 1000 + 1, b // 1000 + 1, c // 1000 + 1, room // 1000))
# the blocked action: (162 beta)^2 (FIRST + 14) e^(2/25)
need(x(162 ** 2 * (FIRST + 14) * T, exp(2, SLOW)) <= 32 * 10 ** 8 * T, "blocked action")
print("|Cov(f,g)| <= sup|f| sup|g| (%d + n e^(-beta/(4*10^11))) e^(-d/%d) for beta >= 9^%d" % (FIRST, SLOW, POWER))
print("PASS")
