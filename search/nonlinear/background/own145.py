#!/usr/bin/env python3
"""The background exists, second closing program, derived again from the text of Draft 8.  Whole numbers only, no code of close145.py.
All bounds are kept as multiples of the coarse angle d = 1/D, over N = 10^15; products of two lengths get the factor 1/D.  So one run serves every coarse angle up to 1/D.
The lattice is reflected to bring a square to the place of its witness; the corner from which squares are read goes along, so sixteen sums are compared and the largest counts.
usage: python3 -I -B own145.py TABLES          (TABLES: the outputs of own145, one after the other)"""
import sys
from itertools import permutations, product

N = 10 ** 15
Q = 1 << 32
ORDER = "s0 s1 s2 f0 f1 f2 k0 k1 k2 i0 i1 i2 i3 c0 c1 c2 c3".split()


def halt(ok, text):
    if not ok:
        raise SystemExit("REFUSED: " + text)


def up(a, b):
    halt(b > 0 and a >= 0, "sign")
    return (a + b - 1) // b


def load(name):
    with open(name) as f:
        words = [t.split() for t in f.read().split("NAME ")[1:] if t]
    out = {}
    for w in words:
        name, rest, key, table = w[0], w[1:], None, {}
        for t in rest:
            if t.isdigit():
                table[key].append(int(t))
            else:
                halt(t.isalpha(), "word")
                key = t if t not in table else t + "+"
                while key in table:
                    key += "+"
                table[key] = []
        halt(name not in out and "END" in table, "table " + name)
        take = lambda word: [v for k, v in table.items() if k.startswith(word)]
        ways, pairs, tw, tb = take("WAY"), take("PAIR"), take("TURNW"), take("TURNB")
        halt([v[:2] for v in ways] == [[c, k] for c in range(16) for k in range(9)] and [v[0] for v in pairs] == list(range(8)), "rows of " + name)
        halt([v[0] for v in tw] == [v[0] for v in tb] == list(range(16)), "turns of " + name)
        table["ways"], table["pairs"] = [[v[2:] for v in ways[9 * c:9 * c + 9]] for c in range(16)], [v[1:] for v in pairs]
        table["turns"] = [(a[1:], b[1:]) for a, b in zip(tw, tb)]
        out[name] = table
    halt(list(out) == ORDER, "names")
    return out


def kinds_of_paths():
    """every path of a face as eight counts; all 576 pairs of orders for every end point"""
    count = {}
    for z in product((-1, 0, 1), repeat=4):
        seen = {}
        for p in permutations(range(4)):
            at, steps = [0, 0, 0, 0], []
            for a in p:
                if z[a]:
                    low = at[:]
                    at[a] += z[a]
                    low[a] = min(low[a], at[a])
                    steps.append((tuple(low), a, z[a]))
            seen[p] = steps
        axis = [((z[0] + i,) + z[1:], 0, 1) for i in range(3)]
        for p in seen.values():
            for r in seen.values():
                back = [((low[0] + 3,) + low[1:], a, -s) for low, a, s in reversed(r)]
                word = p + axis + back
                i = 0
                while i + 1 < len(word):
                    if word[i][:2] == word[i + 1][:2]:
                        del word[i:i + 2]
                        i = max(i - 1, 0)
                    else:
                        i += 1
                c = [0] * 8
                for low, a, s in word:
                    c[sum((low[j] + 30) % 3 > 0 for j in range(4) if j != a) + (4 if low[a] % 3 == 1 else 0)] += 1
                count[tuple(c)] = count.get(tuple(c), 0) + 1
    halt(sum(count.values()) == 46656, "paths")
    return sorted(count.items())


WORDS = kinds_of_paths()
DATA = None


def image(D, square, corner, link):
    """square: nine bounds of the curl, corner: three bounds of curl + coarse angle, link: eight bounds of (b, x); all in units d/N"""
    shift = 0
    for _ in range(60):
        full = link[:4] + [v + shift for v in link[4:]]
        total = longest = 0
        for c, w in WORDS:
            letters = [v for v, k in zip(full, c) for _ in range(k)]
            one, two = 0, 0
            for v in letters:
                two += one * v
                one += v
            longest = max(longest, one)
            total += w * (up(11 * two, 10 * N * D) + up(one * one * one, 6 * N * N * D * D))
        found = up(total, 46656)
        if found <= shift:
            break
        shift = found + found // 10 ** 5 + 1
    halt(found <= shift and 50 * longest <= N * D, "shift")
    inner, outer = max(full[:4]), max(full[4:])
    both = lambda a, b: a * b
    log = [6 * both(inner, inner)] * 3 + [both(inner, inner) + both(outer, outer) + 4 * both(inner, outer)] * 3 + [6 * both(outer, outer) + 4 * N * outer] * 3
    bend = [up(11 * v, 10 * N * D) + (4 * shift if k > 5 else 0) for k, v in enumerate(log)]
    sharp = square[:6] + corner
    size = [a + b for a, b in zip(sharp, bend)]
    halt(20 * (4 * outer + N) <= 3 * N * D, "square too long")
    push = 54 * max(size[6:]) + up(108 * (outer + inner) * max(size[3:6]), N * D)
    halt(1005 * 216 * 216 <= 8 * D * D, "frames")
    result = {}
    for name in ORDER:
        t = DATA[name]
        inside = lambda row, v: sum(a * b for a, b in zip(row, v))
        quadratic = 11 * sum(t["pairs"][i][k] * full[i] * full[k] for i in range(8) for k in range(8))
        quadratic += 11 * N * inside(t["EDGE"], full)
        common = up(quadratic, 10 * N * D * Q) + up(4 * shift * sum(t["CURL"][6:]), Q)
        common += up(sum(a * b * b * b for a, b in zip(t["CURL"], size)), 6 * N * N * D * D * Q)
        common += up(up(inside(t["WORD"], full) * N * D, N * D - longest) * push, N * D * Q)
        worst = 0
        for way, (w, f) in zip(t["ways"], t["turns"]):
            carried = sum(v * inside(row, full) for v, row in zip(size, way))
            turned = 1005 * (inside(w, [up(1001 * v, 1000) for v in size]) + inside(f, link))
            worst = max(worst, up(carried, N * D * Q) + up(turned, 1000 * D * Q))
        common += worst
        common += up(inside(t["REST"], link), Q)
        common += up(30 * max(size + square) * (6 * t["DIVERGENCE"][0] + t["FACESUM"][0]), Q)
        result[name] = up(t["GROUP"][0] * N, Q) + common
        if name[0] == "k":
            result["d" + name[1]] = up(t["DEFECT"][0] * N, Q) + common
    return [result[k] for k in ORDER[:9]], [result[k] for k in ("d0", "d1", "d2")], [result[k] for k in ORDER[9:]], size, shift


def show(v):
    v = up(v * 1000, N)
    return "%d.%s" % (v // 1000, str(v % 1000).zfill(3))


def bound(D, goal):
    now = [[N // 2] * 9, [N] * 3, [N // 4] * 8]
    for _ in range(600):
        *new, size, shift = image(D, *now)
        if all(a <= b for p, r in zip(new, now) for a, b in zip(p, r)):
            break
        halt(max(map(max, new)) < 50 * N, "the coarse field is too rough")
        now = [[max(b, a + a // 10 ** 7) for a, b in zip(p, r)] for p, r in zip(new, now)]
    *new, size, shift = image(D, *now)
    halt(all(a <= b for p, r in zip(new, now) for a, b in zip(p, r)), "no fixed set")
    halt(max(size) * goal <= N * D, "angle")
    print("coarse angle <= 1/%d: squares %s; links %s; shift %s (multiples of the coarse angle); largest square <= 1/%d" % (D, " ".join(map(show, size)), " ".join(map(show, now[2])), show(shift), N * D // max(size)))


if __name__ == "__main__":
    DATA = load(sys.argv[1])
    for D, goal in ((2500, 680), (10000, 3000), (60000, 20000), (64000, 22000), (300000000, 100000000)):
        bound(D, goal)
    print("ACCEPTED")
