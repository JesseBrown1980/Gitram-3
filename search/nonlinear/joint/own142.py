#!/usr/bin/env python3
"""Review 142, second program for sections 3, 4 and 8, derived again from the text.  Whole numbers only, no code of joint142.py.
own141.py (digest tested) runs on the frozen sums of Review 141 as a child process, with the coupling, the two densities at the walls and the last test changed; its constants come from tables141.py (digest tested).
Numbers over 2^160.  Probabilities by the exponential moment itself: P(|z - E z| >= t s) <= (1-k)^(-3/2) e^(-k t^2/2), best k = j/64.
usage: python3 -I -B own142.py REPOSITORY"""
import hashlib
import subprocess
import sys
import tempfile
from math import isqrt
from pathlib import Path

HOME = Path(sys.argv[1]).resolve()
E = 1 << 160


def halt(ok, text):
    if not ok:
        raise SystemExit("REFUSED: " + text)


def merged(path, digest):
    data = (HOME / path).read_bytes()
    halt(hashlib.sha256(data).hexdigest() == digest, path)
    return data.decode()


OWN = merged("tests/review141/own141.py", "77bc1b48105a4c435550bd5bfe21b056ec985b688bd56b050d7b7f9fe3e7dee4")
TABLES = merged("tests/review141/tables141.py", "697e5e1e136a5091b6a6c881a5f0ec71a4bdd863d5d439854906c3ae8eaf63b8")
SUMS = merged("docs/certificate-atlas/EXPECTED-YM4-R141-SUMS-20270101.hbp", "22b238311e56979ff66f080ed8da2cb40d9bed3dc42aa56c1e890f9cd2382dea")
KINDS = ["i0", "i1", "i2", "i3", "c0", "c1", "c2", "c3", "s0", "s1", "s2", "f0", "f1", "f2", "k0", "k1", "k2"]


def child(source, *arguments):
    with tempfile.TemporaryDirectory() as tmp:
        box = Path(tmp)
        (box / "program.py").write_text(source)
        given = []
        for i, a in enumerate(arguments):
            if type(a) is dict:
                (box / str(i)).mkdir()
                for name, text in a.items():
                    (box / str(i) / name).write_text(text)
                given.append(str(box / str(i)))
            elif type(a) is bytes:
                (box / str(i)).write_bytes(a)
                given.append(str(box / str(i)))
            else:
                given.append(str(a))
        run = subprocess.run([sys.executable, "-I", "-B", str(box / "program.py"), *given], capture_output=True, text=True)
    halt(run.returncode == 0, "a child program: " + run.stderr[-200:])
    return run.stdout


table = child(TABLES, HOME)
CONST = {}
for line in table.split("\n"):
    w = line.split()
    if w and w[0] == "CONST":
        CONST[w[1]] = int(w[2])                                       # over 10^15, rounded up
parts = {}
for block in SUMS.split("CLASS ")[1:]:
    parts[block.split()[0] + ".txt"] = "CLASS " + block
halt(sorted(parts) == sorted(k + ".txt" for k in KINDS) and "ROUT" in CONST, "kinds")


def averages(beta, link_wall, square_wall, link_part, square_part):
    """averages over E as parts of R = 1/173 or r = 1/205"""
    t = OWN
    for old, new in (("BETA = 4782969", "BETA = %d" % beta), ("x(q(34, 10 ** 4), sum(w8)) + x(q(40, 10 ** 4), sum(sw))", "x(q(%d, 10 ** 4), sum(w8)) + x(q(%d, 10 ** 4), sum(sw))" % (link_wall, square_wall)),
                     ("all(15 * 173 * b <= G for b in bound[:8]) and all(20 * 205 * b <= G for b in bound[8:])", "all(%d * 173 * b <= G for b in bound[:8]) and all(%d * 205 * b <= G for b in bound[8:])" % (link_part, square_part)),
                     ('print("ACCEPTED")', 'print("ACCEPTED")\nprint("PARTS", *[b * u for b, u in zip(bound, unit)])')):
        halt(t.count(old) == 1, "a line to be changed: " + old)
        t = t.replace(old, new)
    out = child(t, table.encode(), parts).split("\n")
    halt(out[-3] == "ACCEPTED" and out[-2].startswith("PARTS "), "averages")
    return [int(v) * (E >> 80) for v in out[-2].split()[1:]]


def below_one(n):
    """upper bound of e^(-1/n) over E: 1 - a + a^2/2"""
    return E - E // n + -((-E) // (2 * n * n)) + 1


def power(b, k):
    """b^k over E, rounded up, for b < 1"""
    o = E
    while k:
        if k & 1:
            o = -((-o * b) // E)
        b = -((-b * b) // E)
        k >>= 1
    return o


TINY = below_one(1 << 20)


def chance(distance2):
    """bound of P(|z - E z| >= t s); distance2 = lower bound of t^2 over 2^20"""
    halt(distance2 >= 3 << 20, "distance")
    best = E
    for j in range(1, 64):
        keep = (64 * E * 64 * 64) // ((64 - j) ** 3)                  # ((1-k)^(-3)) over E
        front = isqrt(keep * E) + 1
        v = -((-front * power(TINY, j * distance2 // 128)) // E)
        best = min(best, v)
    return best


def text(v, digits=3):
    k = 0
    while v < E:
        v *= 10
        k += 1
    ten = int("1" + "0" * digits)
    d = -((-v * ten) // E)
    return "%d.%0*d" % (d // ten, digits, d % ten) + ("e-%d" % k if k else "")


def distance2(wall_p, wall_q, scale, average, constant, beta):
    """(wall/scale - average/scale)^2 beta / constant over 2^20, rounded down; average as a part over E, constant over 10^15"""
    gap = E * wall_p // wall_q - average
    halt(gap > 0, "the average lies inside")
    return (gap * gap * beta * 10 ** 15 << 20) // (E * E * scale * scale * constant)


# walls at four fifths or further out, 9^7: the density at a wall from the value at 78/100 of the bound; eight deviations to the bound
def wall_density(part, scale):
    gap = 78 * E // 100 - E // part - 1
    p = chance((64 * gap * gap << 20) // (E * E))
    return 50 * p * 1001 // 1000 * scale


BETA = 4782969
halt(10 ** 4 * wall_density(15, 173) <= 1200 * E and 10 ** 4 * wall_density(20, 205) <= 700 * E, "density at the walls")
print("density at a wall at 4/5: link %s square %s" % (text(wall_density(15, 173)), text(wall_density(20, 205))))
part = averages(BETA, 1200, 700, 15, 20)
print("averages as parts of the bounds:", " ".join("%s %s" % (k, text(v, 4)) for k, v in zip(KINDS, part)))
scales = [173] * 8 + [205] * 9


def number(kind):
    """links and squares of this kind in one block: free directions, then the nonzero ones among the others"""
    n, j = kind[0], int(kind[1])
    if n in "ic":
        return (8 if n == "i" else 4) * (1, 6, 12, 8)[j]
    return {"s": 24, "f": 24, "k": 6}[n] * (1, 4, 4)[j]


halt(sum(number(k) for k in KINDS) == 810, "links and squares of a block")
# shares of the bound: (link, square, one block), each as numerator and denominator
LIMIT = {(4, 5): (11, 10 ** 7, 4, 10 ** 7, 7, 10 ** 5), (17, 20): (9, 10 ** 8, 3, 10 ** 8, 6, 10 ** 6), (9, 10): (6, 10 ** 9, 2, 10 ** 9, 4, 10 ** 7), (19, 20): (4, 10 ** 10, 1, 10 ** 10, 2, 10 ** 8)}
for (p, q), (a, b, g, h, c, d) in LIMIT.items():
    each = [chance(distance2(p, q, s, m, CONST[k], BETA)) for k, s, m in zip(KINDS, scales, part)]
    whole = sum(number(k) * t for k, t in zip(KINDS, each))
    print("beyond %d/%d: link %s square %s block %s" % (p, q, text(max(each[:8])), text(max(each[8:])), text(whole)))
    halt(max(each[:8]) * b <= a * E and max(each[8:]) * h <= g * E and whole * 1001 * d <= 1000 * c * E, "numbers of the theorem")

# ---------------------------------------------------------------- the set K at 9^10
HIGH = 3486784401
XW, CW, IW = 1700, 3200, 820
halt(CW * IW + 2 * XW * IW <= XW * CW, "K inside")
seen = {}


def moves(z):
    """the 576 walks of one displacement"""
    from itertools import permutations
    for go in permutations(range(4)):
        for back in permutations(range(4)):
            yield [(a, z[a]) for a in go if z[a]] + [(0, 1)] * 3 + [(a, -z[a]) for a in back if z[a]]


from itertools import product
for z in product((-1, 0, 1), repeat=4):
    for walk in moves(z):
        p, count = [0, 0, 0, 0], {}
        for a, s in walk:
            if s < 0:
                p[a] -= 1
            e = tuple(p), a
            count[e] = count.get(e, 0) + s
            if s > 0:
                p[a] += 1
        for e, n in count.items():
            if n:
                halt(n in (1, -1), "a link twice")
                seen[e] = seen.get(e, 0) + 1
first = {e: n for e, n in seen.items() if max(e[0][0], e[0][0] + (e[1] == 0)) <= 1}
middle = [e for e in seen if e[1] == 0 and e[0][0] == 1]
halt(len(middle) == 27 and all(27 * seen[e] == 46656 for e in middle) and sum(first.values()) * 2 + 46656 == sum(seen.values()), "visits")
LAM = CONST["LAMBDA"]
inverse = -((-E * 10 ** 15) // (10 ** 15 - LAM))
up = lambda a, b: -((-a * b) // E)
root = lambda c: isqrt(c * E * E // 10 ** 15) + 1
kind = lambda e, skip: sum(e[0][j] % 3 != 0 for j in range(4) if j != skip)
part = averages(HIGH, 1, 1, 1000, 1000)
mean_root = -((-sum(root(CONST["c%d" % kind(e, 0)]) for e in middle)) // 27)
mean_part = -((-sum(part[4 + kind(e, 0)] for e in middle)) // 27)
root_x = [root(CONST["c%d" % j]) + up(inverse, mean_root) for j in range(4)]
part_x = [part[4 + j] + up(inverse, mean_part) for j in range(4)]                               # parts of 1/173
root_c = up(inverse, isqrt(-((-sum(n * n for n in first.values()) * E * E * 10 ** 4) // (900 * 46656 ** 2))) + 1)
part_c = up(inverse, -((-sum(n * part[kind(e, e[1])] for e, n in first.items())) // 46656))


def gap2(wall, average173, r, share=100):
    g = E * share // (100 * wall) - average173 // 173 - 1
    halt(g > 0, "average inside the wall")
    return (g * g * HIGH << 20) // (r * r)


links_in = [gap2(IW, part[j], root(CONST["i%d" % j])) for j in range(4)]
worst_x = [gap2(XW, a, r) for a, r in zip(part_x, root_x)]
worst_c = gap2(CW, part_c, root_c)
ends = [max(chance(gap2(IW, part[j], root(CONST["i%d" % j]), 95)) for j in range(4)) * 20 * IW, 3 * max(chance(gap2(XW, a, r, 95)) for a, r in zip(part_x, root_x)) * 20 * XW, 8 * chance(gap2(CW, part_c, root_c, 95)) * 20 * CW]
# the walls of Omega itself, links and all squares: eight deviations at 9^7 are 8 * 27 at 9^10; averages at most 1/1000 of the bound; value taken at one half
halt(27 * 27 * BETA == HIGH, "scale")
half = E // 2 - E // 1000 - 1
for scale in (173, 205):
    halt(10 ** 4 * 3 * scale * chance(((8 * 27 * half) ** 2 << 20) // (E * E)) <= E, "density at the walls of Omega")
halt(2 * 10 ** 4 * sum(ends) <= E, "density at the walls of K")          # a link lies in eight windows, its weights there add up to less than 8/(1-Lambda) - 1
total = sum(number("i%d" % j) * chance(links_in[j]) + number("c%d" % j) * chance(worst_x[j]) for j in range(4)) + 8 * chance(worst_c)
print("9^10: largest average %s of 1/173; deviations to the walls of K: %d and %d; leaving K in one block: %s" % (text(max(part[:8])), isqrt(min(worst_x) >> 20), isqrt(worst_c >> 20), text(total)))
halt(total * 10 ** 27 <= E, "the number of the theorem")
print("ACCEPTED")
