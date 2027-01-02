#!/usr/bin/env python3
"""Decay at every distance, second program, derived again from the text of Draft 10.  Whole numbers only; no code of gas147.py, decay146.py or full144.py.
K and its curvature come from own146.py (second program of Draft 9), the price of a defect block from own144.py (second program of Review 144), both with other constants.
The gas: everything in logarithms to base 2, rounded up; the lattice sums are added up distance by distance.
usage: python3 -I -B own147.py"""
import hashlib
import subprocess
import sys
import tempfile
from pathlib import Path

UP = Path(__file__).resolve().parent.parent
SHA = {"own146.py": "ef2b1005ff187e56f7385d03a23ffc6441ae964269af6e28dfbf0ad84882ad68", "own144.py": "48e7cbc71580a07586acb38c1682e20f4a544e3b3c62aef894aae512125b1535"}
N = 10 ** 27


def halt(ok, text):
    if not ok:
        raise SystemExit("REFUSED: " + text)


def run(folder, name, changes, head):
    data = UP.joinpath(folder, name).read_bytes()
    halt(hashlib.sha256(data).hexdigest() == SHA[name], "digest of " + name)
    s = data.decode()
    for a, b in changes:
        halt(s.count(a) == 1, "constants of " + name + ": " + a)
        s = s.replace(a, b)
    with tempfile.TemporaryDirectory() as tmp:
        p = Path(tmp).joinpath("own.py")
        p.write_text(s)
        r = subprocess.run([sys.executable, "-I", "-B", str(p)], capture_output=True, text=True)
    halt(r.returncode == 0 and r.stdout.endswith("ACCEPTED\n"), name + ": " + r.stderr[-300:])
    print("\n".join("  " + t for t in r.stdout.split("\n") if t.startswith(head)))
    return r.stdout.split("\n")


def mul(a, *more):
    for b in more:
        a = -((-a * b) // N)
    return a


def fr(a, b=1):
    return -((-a * N) // b)


def falling(a, b):
    """upper bound of e^(-a/b), a <= b: 1 - y + y^2/2 - y^3/6 + y^4/24, halved first"""
    y = a * N // (b << 12)
    v = N - y + mul(y, y) // 2 + 1
    for _ in range(12):
        v = mul(v, v)
    return v


def bits(n):
    """whole number k with n <= 2^k"""
    k = 0
    while (n - 1) >> k:
        k += 1
    return k


# ------------------------------------------------------------------ constants of the text
NINES, ROUGH, PRICE, LEFT, STEP, STOP = 23, 25 * 10 ** 9, 3 * 10 ** 11, 4 * 10 ** 11, 28, 1500
beta = 1
for _ in range(NINES):
    beta *= 9
print("curvature on K, rate 1/24:")
run("decay", "own146.py", (("BAD, ROUGH, SMEAR, NINES, LENGTH, PRICE, STOP = 10 ** 5, 10 ** 10, 10 ** 12, 22, 25, 3 * 10 ** 10, 1500\n", "BAD, ROUGH, SMEAR, NINES, LENGTH, PRICE, STOP = 10 ** 5, 10 ** 10, 10 ** 12, 22, 25, 3 * 10 ** 10, 1500\nWEIGHT = 24\n"),
                            ("mu = fr(1, LENGTH)\n", "mu = fr(1, WEIGHT)\n"), ("FOLDER = Path(__file__).resolve().parent.parent.joinpath(\"full\")", "FOLDER = Path(%s)" % repr(str(UP.joinpath("full"))))),
    ("lost", "floor", "upper", "frozen"))
print("price of a defect block:")
price_rows = run("full", "own144.py", (("ANGLE, COARSE_NUM, COARSE_DEN, STEP, CAP = 2800, 3, 10 ** 9, 35, 1300", "ANGLE, COARSE_NUM, COARSE_DEN, STEP, CAP = 10 ** 5, 1, %d, %d, 1300" % (ROUGH, STEP)),
                          ("ETA_DEN, LOG_ETA, NINES, PRICE = 10 ** 11, 10 ** 6, 19, 3 * 10 ** 7", "ETA_DEN, LOG_ETA, NINES, PRICE = 10 ** 12, 10 ** 6, %d, %d" % (NINES, PRICE)),
                          ("way = b_cr + 10 * b_in + fr(1, 5000)", "bent, delta, b_in, b_cr = delta, fr(26, 10 ** 5), fr(16, 10 ** 6), fr(631, 10 ** 7)     # from here on the walls of K\nway = b_cr + 10 * b_in + fr(1, 10 ** 6)"),
                          ("act = (delta - 1) * (delta - 1) // (2 * T) * 999999 // 10 ** 6", "act = (bent - 1) * (bent - 1) // (2 * T) * 999999 // 10 ** 6 // 9")),
    ("share", "action", "Jacobian", "exponent"))
own_left = [t.split()[-1] for t in price_rows if t.startswith("exponent")][0].split("*10^")
own_left = int(own_left[0].replace(".", "")) * 10 ** (int(own_left[1]) - 3)

# ------------------------------------------------------------------ the lattice: number of blocks at every distance, distance by distance
FAR = 60000
count = [1] + [2] * FAR
line = list(count)
for _ in range(3):
    total, new = 0, []
    for n in range(FAR + 1):
        new.append(count[n] + 2 * total)
        total += count[n]
    count = new
halt(count[:4] == [1, 8, 32, 88] and sum(count[:4]) == 129, "blocks at a distance")

# ------------------------------------------------------------------ the cut of the repair
fall = falling(1, STEP)
far = N
for _ in range(STOP - 1):
    far = mul(far, fall)
speed = fr(632, 10 ** 7)
square = mul(fr(26, 10 ** 5), 4 * speed) + 8 * mul(speed, speed)
cut = mul(486 * sum(count[STOP - 1:STOP + 3]) * far, mul(fr(101, 100), square))
halt(18 * 10 ** 15 * cut <= N, "the cut costs more than a hundred-thousandth of a defect block")
print("cut: %d squares, below a hundred-thousandth of the price" % (486 * sum(count[STOP - 1:STOP + 3])))

# ------------------------------------------------------------------ two clusters
wall = 216 * 16 * 16 + 108 * 63 * 63                                  # |xi|^2 of a block with four faces, times 10 * 10^12 / beta
halt(wall * 10 ** 5 <= 485 * 10 ** 8, "walls")                        # 4.84 * 10^-8 beta, and 10^4 of the averages is far less than the rest of 4.85
halt(10 ** 4 * 10 ** 14 <= beta, "averages")
differ = 4 * 129 * 486                                                # |xi - xi'|^2 <= differ * 10^-10 beta for one block of a cluster
rise = lambda k: mul(N, N * N // falling(k, 24) + 1)                  # e^(k/24), a little too large after the next line
halt(mul(falling(1, 24), falling(1, 24)) >= falling(2, 24) - 10 ** 20, "exponential")
slack = fr(1001, 1000)                                                # falling is an upper bound, within a thousandth of the truth
pair = mul(fr(300 ** 2 * differ, 10 ** 10), rise(10), slack)
seen2 = mul(fr(300 ** 4 * differ, 10 ** 10), rise(14), slack)
halt(pair <= 4 * N and seen2 <= 604 ** 2 * N, "interaction or influence")
print("interaction %d/1000, influence^2 %d/1000" % (-(-pair * 1000 // N), -(-seen2 * 1000 // N)))

# ------------------------------------------------------------------ the gas, logarithms to base 2; 1/ln 2 <= 1443/1000
cost = beta * 1442 // (1000 * PRICE)                                  # -log2 q, rounded down
near = bits(sum(count[:3001]))                                        # blocks that are not separated from a block
slow = falling(1, 600)
far, spread = N, 0
for n in range(FAR + 1):
    spread += count[n] * far
    far = mul(far, slow)
spread = bits(spread // N + 1)                                        # sum of e^(-|y|/600); what is left out beyond 60000 is far below 1
halt(count[FAR] * 1200 * far <= N // 2, "what is left out")
e = lambda k: k * 1443 // 1000 + 1
across = e(120)
halt(near + e(1) + e(3) + across + 1 <= cost, "number of clusters")
close = near + across + 1 + e(2) + across + 2
apart = 2 + bits(beta) + spread + 1 + e(3) + across + 2
halt(max(close, apart) <= cost, "influence of a cluster on the others above one half")
rest = 1 + bits(604 ** 2) + bits(beta) + spread + 1 + e(3) + across
left = beta * 1442 // (1000 * PRICE) - beta * 1443 // (1000 * LEFT) - 2
halt(rest <= left and left > 4 * bits(beta), "what the gas leaves")
nats = lambda k: k * 1000 // 1442 + 1
print("gas: -ln q >= %d; needed %d, %d, %d, %d; left %d" % ((cost * 1000 // 1443,) + tuple(map(nats, (near + e(1) + e(3) + across + 1, close, apart, rest))) + (left * 1000 // 1443,)))
halt(mul(fr(300 ** 2), rise(4), slack) <= 110000 * N, "constant of the theorem")

# ------------------------------------------------------------------ the blocked action (section 6)
# one square of the axial link: along X its action changes by at most |X| sin, |X| <= 27/h, h >= 99/100, sin^2 <= 2 s, s <= 10^-7
sq = 2 * 27 ** 2 * 100 ** 2                                           # (one square)^2 = sq / (99^2 * 10^7)
part = 0
step_ = N // 10 ** 6
while (part * part) * 99 ** 2 * 10 ** 7 < sq * N * N:
    part += step_
halt(26 ** 2 * 10 ** 8 <= 2 * 4 * 10 ** 10, "the cutoff is 1 on K")     # (2.6*10^-4)^2/2 <= 4*10^-8
slope = 3 * part * 10 ** 8 // (2 * 6)                                 # 3/2 over the width 6*10^-8
halt(6 * slope + 27 * 2 * 300 * N + 3000 * N <= 2 * 10 ** 6 * N, "divergence")
whole_ = 6 * part + fr(2 * 10 ** 6, beta)
halt(8 * 27 ** 2 * 10 <= 10 ** 12 and 54000 <= 10 ** 24 and 8 * 201 * 27 ** 3 * 100 * 100 <= 54000 * 200 * 96 * 314, "edge of the kernel")
spare = own_left - 10 ** 7 - beta // PRICE - 1
halt(spare >= 2 * (10 ** 6 + 3), "the changed weight at two faces")
constant = mul(4 * 110002 * N, mul(whole_, whole_), fr(1000, 998))
halt(constant <= 2500 * N, "blocked action")
print("blocked action: force %d/10000 beta, constant %d" % (-(-6 * part * 10000 // N), -(-constant // N)))
print("ACCEPTED")
