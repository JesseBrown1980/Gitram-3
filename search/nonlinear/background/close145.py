#!/usr/bin/env python3
"""The background exists, first closing program of Draft 8: the twenty inequalities of section 5, from the sums over the seventeen witnesses.  Whole numbers only.
A square is read from one fixed corner; seen from the position of the witness this may be any of 16 corners (one end for each axis).  Every bound is the largest of the sixteen.
usage: python3 -I -B close145.py TABLES          (TABLES: the outputs of sums145, one after the other)"""
import sys
from itertools import permutations, product
from pathlib import Path

SQUARES = ("s0", "s1", "s2", "f0", "f1", "f2", "k0", "k1", "k2")
LINKS = ("i0", "i1", "i2", "i3", "c0", "c1", "c2", "c3")
CORNERS = ("k0", "k1", "k2")
T = 10 ** 24                                                          # unit of all estimates, rounded up
S = 1 << 32                                                           # unit of the sums


def need(ok, what):
    if not ok:
        raise ValueError(what)


def read(path):
    """name -> key -> row of whole numbers over S"""
    out, now = {}, None
    for line in Path(path).read_text().split("\n"):
        w = line.split()
        if not w:
            continue
        if w[0] == "NAME":
            now = out.setdefault(w[1], {})
            need(not now, "one witness twice")
        elif w[0] == "END":
            now["END"] = ()
        elif w[0] == "WAY":
            now["WAY", int(w[1]), int(w[2])] = tuple(map(int, w[3:]))
        elif w[0] in ("PAIR", "TURNW", "TURNB"):
            now[w[0], int(w[1])] = tuple(map(int, w[2:]))
        else:
            now[w[0]] = tuple(map(int, w[1:]))
    need(sorted(out) == sorted(SQUARES + LINKS) and all("END" in t and ("DEFECT" in t) == (k in CORNERS) for k, t in out.items()), "seventeen witnesses")
    return out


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


def dot(row, v):
    """sum of row times v, row over S"""
    need(len(row) == len(v), "length")
    return -((-sum(a * b for a, b in zip(row, v))) // S)


def paths():
    """the paths of a face by the numbers of their links of each kind, with weights over 46656"""
    out = {}
    for z in product((-1, 0, 1), repeat=4):
        orders = list(permutations([a for a in range(4) if z[a]]))
        for left in orders:
            for right in orders:
                p, walk = [0, 0, 0, 0], []
                for a, s in [(a, z[a]) for a in left] + [(0, 1)] * 3 + [(a, -z[a]) for a in reversed(right)]:
                    low = list(p)
                    p[a] += s
                    if s < 0:
                        low[a] -= 1
                    e = (tuple(low), a)
                    if walk and walk[-1] == e:
                        walk.pop()
                    else:
                        walk.append(e)
                n = [0] * 8
                for e, a in walk:
                    n[4 * (e[a] % 3 == 1) + sum(e[j] % 3 != 0 for j in range(4) if j != a)] += 1
                out[tuple(n)] = out.get(tuple(n), 0) + 576 // len(orders) ** 2
    need(sum(out.values()) == 46656 and max(map(sum, out)) == 11, "paths")
    return out


PATHS = paths()
TABLE = None


def shift(b):
    """|s_f| <= mean over the paths of (11/10) sum_{i<j} |b_i||b_j| + (sum)^3/6; and the largest sum along a path"""
    total = most = 0
    for n, w in PATHS.items():
        k = sum(a * c for a, c in zip(n, b))
        most = max(most, k)
        total += w * (x(q(11, 20), x(k, k) - sum(a * (c * c // T) for a, c in zip(n, b)) + 11) + x(k, k, k) // 6 + 1)
    return -(-total // 46656), most


def step(d, rho, phi, sig):
    """from bounds of D_C b (nine kinds), of D_C b + F at corners (three) and of the links of (b, x) (eight) to the same for the solution of the linear problem; and the angles of the squares"""
    s = 0
    for _ in range(40):
        b = sig[:4] + [v + s for v in sig[4:]]
        new, most = shift(b)
        if new <= s:
            break
        s = new + new // 10 ** 6 + 1
    need(new <= s and 50 * most <= T, "the shift, lengths of the paths")
    bi, bc = max(b[:4]), max(b[4:])
    C = q(11, 10)
    extra = [x(C, 6 * x(bi, bi))] * 3 + [x(C, x(bi, bi) + x(bc, bc) + 4 * x(bi, bc))] * 3 + [x(C, 6 * x(bc, bc) + 4 * x(d, bc)) + 4 * s] * 3
    angle = [v + e for v, e in zip(rho[:6] + phi, extra)]
    size = max(angle + rho + phi)
    need(4 * bc + d <= q(15, 100), "lengths around a square")
    force = 54 * max(angle[6:]) + 108 * x(bc + bi, max(angle[3:6]))
    bent = [v + v // 1000 + 1 for v in angle]                         # the curl of the solution and, for the frames, the second order of the square and sine against angle
    turn = x(q(1005, 1000), d)
    need(1005 * x(216 * d, 216 * d) <= 8 * T, "the frames of the coarse lattice: (1001/1000)/(1 - (216 d)^2/2) <= 1005/1000")
    out, defect = [], []
    for name in SQUARES + LINKS:
        t = TABLE[name]
        corner = [(sum(x(angle[k], dot(t["WAY", o, k], b)) for k in range(9)),             # the velocities are turned on the way around the square
                   x(turn, dot(t["TURNW", o], bent) + dot(t["TURNB", o], sig))) for o in range(16)]     # the coarse field turns the frames
        way, frames = max(corner, key=sum)
        rest = [
            way,
            sum(-(-t["CURL"][k] * x(angle[k], angle[k], angle[k]) // (6 * S)) for k in range(9)),   # sine against angle
            x(C, sum(x(b[i], dot(t["PAIR", i], b)) for i in range(8))) + x(C, d, dot(t["EDGE"], b)) - (-4 * s * sum(t["CURL"][6:]) // S),   # the logarithm of the square
            x(over(dot(t["WORD"], b), T - most), force),                                   # the shift moves with the test field
            frames,
            dot(t["REST"], sig),                                                           # remainder of the witness
            30 * x(size, -(-(6 * t["DIVERGENCE"][0] + t["FACESUM"][0]) * T // S)),         # the witness is put into the slice
        ]
        out.append(-(-t["GROUP"][0] * d // S) + sum(rest))
        if name in CORNERS:
            defect.append(-(-t["DEFECT"][0] * d // S) + sum(rest))
            if name == "k2":
                show = rest
    return out[:9], defect, out[9:], angle, show, s


def text(v, k=3):
    ten = int("1" + "0" * k)
    t = -((-v * ten) // T)
    return "%d.%s" % (t // ten, str(t % ten).zfill(k))


def solve(inverse):
    """for coarse squares up to 1/inverse: bounds that are mapped into themselves"""
    d = q(1, inverse)
    lin = lambda key, names: [-(-TABLE[k][key][0] * d // S) for k in names]
    rho, phi, sig = lin("GROUP", SQUARES), lin("DEFECT", CORNERS), lin("GROUP", LINKS)
    for _ in range(400):
        a, b, c, angle, parts, s = step(d, rho, phi, sig)
        if all(u <= v for u, v in zip(a + b + c, rho + phi + sig)):
            break
        need(max(a + b + c) < T // 100, "no bound: the coarse field is too rough")
        rho, phi, sig = [[max(u + u // 10 ** 7 + 1, v) for u, v in zip(p, r)] for p, r in ((a, rho), (b, phi), (c, sig))]
    a, b, c, angle, parts, s = step(d, rho, phi, sig)
    need(all(u <= v for u, v in zip(a + b + c, rho + phi + sig)), "no bound after 400 rounds")
    ratio = lambda v: text(over(v, d))
    worst = max(angle)
    print("coarse squares <= 1/%d: fine squares inside %s %s %s, at faces %s %s %s, at corners %s %s %s times this; the largest is at most 1/%d" % ((inverse,) + tuple(map(ratio, angle)) + (T // worst,)))
    print("  links inside %s %s %s %s, between %s %s %s %s times this; shift %s; parts of k2: way %s, sine %s, logarithm %s, shift %s, frames %s, remainder %s, slice %s" % (tuple(map(ratio, sig)) + (ratio(s),) + tuple(map(ratio, parts))))
    return worst, d, max(sig)


if __name__ == "__main__":
    TABLE = read(sys.argv[1])
    for inverse, goal in ((2500, 680), (10000, 3000), (60000, 20000), (64000, 22000), (300000000, 100000000)):
        worst, d, link = solve(inverse)
        need(worst * goal <= T, "the angle of the theorem")
    print("PASS")
