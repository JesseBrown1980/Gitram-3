#!/usr/bin/env python3
"""Coverage, second program, derived again from the text.  Whole numbers only, no code of cover143.py.
The certificates come from one elimination per region (fixed point, the remainder is computed exactly); the generator of a block from the same kind of elimination; the estimates are written for a dictionary of kinds of links.
usage: python3 -I -B own143.py"""
from itertools import permutations, product

T = 10 ** 24                                                          # unit of the estimates
F = 1 << 90                                                           # unit of the eliminations


def halt(ok, text):
    if not ok:
        raise SystemExit("REFUSED: " + text)


def shift(p, a, n=1):
    return p[:a] + (p[a] + n,) + p[a + 1:]


def region(x_from, x_to):
    """sites with first coordinate in a range and the other three in -1, 0, 1; all links between them"""
    site = [(s,) + t for s in range(x_from, x_to + 1) for t in product((-1, 0, 1), repeat=3)]
    have = set(site)
    return site, [(p, a) for p in site for a in range(4) if shift(p, a) in have]


def no_first_order_shift():
    """the sum of the visits times b over the links of one block is a sum over sites of (function) times (divergence of b): the function, found by adding up from one corner, fits every link"""
    for low in (-1, 2):
        height = {}
        for p in product(range(3), repeat=4):
            q = (low + p[0],) + tuple(t - 1 for t in p[1:])
            before = [(shift(q, a, -1), a) for a in range(4) if p[a]]
            height[q] = height[before[0][0]] - VISITS.get(before[0], 0) if before else 0
            halt(all(height[t] - height[q] == VISITS.get((t, a), 0) for t, a in before), "the visits are no gradient")


def solve(matrix, right):
    """x with matrix x = right, nearly; symmetric positive matrix; entries over F.  Elimination with rounding; nothing is assumed about the error"""
    n = len(matrix)
    m = [row[:] for row in matrix]
    v = [r[:] for r in right]
    for k in range(n):
        halt(m[k][k] > 0, "pivot")
        row, piv = m[k], m[k][k]
        for i in range(k + 1, n):
            if m[i][k]:
                f = m[i][k] * F // piv
                target = m[i]
                for j in range(k, n):
                    if row[j]:
                        target[j] -= f * row[j] // F
                for r in v:
                    r[i] -= f * r[k] // F
    for r in v:
        for k in range(n - 1, -1, -1):
            r[k] = (r[k] - sum(m[k][j] * r[j] for j in range(k + 1, n) if m[k][j]) // F) * F // m[k][k]
    return v


PATHS, VISITS = {}, {}
for z in product((-1, 0, 1), repeat=4):
    for go in permutations(range(4)):
        for back in permutations(range(4)):
            steps = [(a, z[a]) for a in go if z[a]] + [(0, 1)] * 3 + [(a, -z[a]) for a in back if z[a]]
            p, net = (0, 0, 0, 0), {}
            for a, s in steps:
                link = (p, a) if s > 0 else (shift(p, a, -1), a)
                net[link] = net.get(link, 0) + s
                p = shift(p, a, s)
            halt(p == (3, 0, 0, 0), "end of a path")
            names = []
            for (p, a), s in net.items():
                if s:
                    halt(s in (1, -1), "a link twice")
                    VISITS[p, a] = VISITS.get((p, a), 0) + s
                    across = a == 0 and p[0] == 1
                    names.append(("c" if across else "i") + str(sum((p[j] % 3 != 0) for j in range(4) if j != a) if not across else sum(map(abs, p[1:]))))
            key = " ".join(sorted(names))
            PATHS[key] = PATHS.get(key, 0) + 1
halt(sum(PATHS.values()) == 46656, "paths")
no_first_order_shift()


def certificates(x_from, x_to, centres, targets, weight):
    site, links = region(x_from, x_to)
    number = {e: i for i, e in enumerate(links)}
    faces = [[(number[p, a], 1), (number[shift(p, a), b], 1), (number[shift(p, b), a], -1), (number[p, b], -1)] for p in site for b in range(4) for a in range(b) if (p, a) in number and (p, b) in number and (shift(p, a), b) in number]
    internal = [e for e in links if not (e[1] == 0 and e[0][0] == 1)]
    at_site = {p: [] for p in site}
    for p, a in internal:
        at_site[p].append((number[p, a], 1))
        at_site[shift(p, a)].append((number[p, a], -1))
    sums = [at_site[p] for p in site if p not in centres]
    n = len(links)
    m = [[0] * n for _ in range(n)]
    for rows, c in ((faces, 1), (sums, weight)):
        for r in rows:
            for i, s in r:
                for j, t in r:
                    m[i][j] += c * s * t * F
    crossing = [number[e] for e in links if e not in set(internal)]
    for i in crossing:                                                # the constant on all crossing links has no curl and no divergence; the right sides are orthogonal to it
        for j in crossing:
            m[i][j] += F
    right = []
    for e in targets:
        b = [0] * n
        b[number[e]] = 46656
        if crossing:
            for f, s in VISITS.items():
                b[number[f]] -= s
        halt(sum(b[i] for i in crossing) == 0 or not crossing, "right side")
        right.append(b)
    out = []
    for b, w in zip(right, solve(m, [[t * F // 46656 for t in b] for b in right])):
        g = [sum(s * w[i] for i, s in r) for r in faces]
        v = [weight * sum(s * w[i] for i, s in r) for r in sums]
        rest = [t * F for t in b]
        for rows, c in ((faces, g), (sums, v)):
            for r, t in zip(rows, c):
                for i, s in r:
                    rest[i] -= 46656 * s * t
        out.append((-(-sum(map(abs, g)) * T // F), -(-sum(map(abs, rest)) * T // (F * 46656))))
    return len(links), len(faces), out


def show(v, k=6):
    ten = int("1" + "0" * k)
    v = -(-v * ten // T)
    return "%d.%s" % (v // ten, str(v % ten).zfill(k))


origin, far = (0, 0, 0, 0), (3, 0, 0, 0)
n1, s1, inner = certificates(-1, 1, {origin}, [((0,) + (1,) * k + (0,) * (3 - k), 0) for k in range(4)], 1)
n2, s2, outer = certificates(-1, 4, {origin, far}, [((1,) + (1,) * k + (0,) * (3 - k), 0) for k in range(4)], 3)
halt((n1, s1, n2, s2) == (216, 216, 459, 486), "links and squares")
GAIN = {"i%d" % k: t for k, t in enumerate(inner)}
GAIN.update(("c%d" % k, t) for k, t in enumerate(outer))
print("sum |G|:", " ".join("%s %s" % (k, show(v[0], 5)) for k, v in sorted(GAIN.items())), "; remainders <=", show(max(v[1] for v in GAIN.values()), 15))


def block_generator():
    site, links = region(-1, 1)
    place = {p: i for i, p in enumerate(t for t in site if t != origin)}
    m = [[0] * 80 for _ in range(80)]
    for p, a in links:
        e = [place[t] for t in (p, shift(p, a)) if t != origin]
        for i in e:
            m[i][i] += F
        if len(e) == 2:
            m[e[0]][e[1]] -= F
            m[e[1]][e[0]] -= F
    inverse = solve(m, [[F if i == j else 0 for j in range(80)] for i in range(80)])
    # error of the inverse: |m x - 1| <= tiny, and the true inverse is at most 1/(1 - 80 tiny) times this one in row sums
    tiny = max(abs(sum(m[i][j] * r[j] for j in range(80) if m[i][j]) // F - (F if i == k else 0)) for k, r in enumerate(inverse) for i in range(80))
    halt(tiny < F >> 40, "inverse")
    best_half = best = 0
    for i in range(80):
        a = b = 0
        for p, d in links:
            q = shift(p, d)
            t = abs((inverse[place[p]][i] if p != origin else 0) - (inverse[place[q]][i] if q != origin else 0)) + 2
            a += t * sum(p[j] != 0 for j in range(4) if j != d)
            b += t
        best_half, best = max(best_half, a), max(best, b)
    return best_half * T // (2 * F) + T // 10 ** 9, best * T // F + T // 10 ** 9


HALF, FULL = block_generator()
print("generator: %s with weights, %s without" % (show(HALF), show(FULL)))


def times(a, b):
    return (a * b + T - 1) // T


def second(lengths):
    """(11/10) sum_{i<j} of the products; allowed while the lengths add up to at most 15/100"""
    halt(20 * sum(lengths) <= 3 * T, "exponents too long")
    return (11 * (sum(lengths) ** 2 - sum(t * t for t in lengths)) // 20 + T) // T + 1


def near(t):
    """angle from a distance t <= 1/4"""
    halt(4 * t <= T, "distance")
    return t + times(t, times(t, t)) + 1


def check(nu, nw, link, square):
    du, dw = T // nu + 1, T // nw + 1
    U, V = {}, {}
    for d, store in ((du, U), (dw, V)):
        for j in range(4):
            store["i%d" % j] = (1001 * j * d * T) // (2000 * (T - 18 * times(d, d))) + 1
            store["c%d" % j] = near(d * (8 * j + j * (j - 1)) // 4 + 1) + near(8 * d)
    size = 6 * (du + dw)                                              # the generator, by trial from above
    for _ in range(40):
        size = (1001 * times(HALF, du + dw) * T) // (1000 * (T - 18 * times(dw, dw))) + times(FULL, second([U["i3"] // 2 + 1, size, V["i3"], size, U["i3"] // 2 + 1])) + 2
    trial = size + size // 10 ** 6
    halt((1001 * times(HALF, du + dw) * T) // (1000 * (T - 18 * times(dw, dw))) + times(FULL, second([U["i3"] // 2 + 1, trial, V["i3"], trial, U["i3"] // 2 + 1])) + 2 <= trial, "generator")
    b = {k: U[k] + V[k] + 2 * trial + second([U[k] // 2 + 1, trial, V[k], trial, U[k] // 2 + 1]) for k in U}
    inside, across = [k for k in b if k[0] == "i"], [k for k in b if k[0] == "c"]
    start = max(b.values())

    def improve(kinds):
        turned = {k: second([U[k] // 2 + 1, b[k], U[k] // 2 + 1]) for k in b}
        full = {k: U[k] + b[k] + turned[k] for k in b}
        worst = lambda table, group: max(table[k] for k in group)
        flux = du + dw + second([worst(full, inside)] * 4) + second([worst(U, inside)] * 4) + 4 * worst(turned, inside)
        drift = 0
        if kinds == across:
            four = lambda table: [worst(table, inside), worst(table, across)] * 2
            flux = max(flux, du + dw + second(four(full)) + second(four(U)) + sum(four(turned)))
            for key, w in PATHS.items():
                for table in (full, U):
                    s = sum(table[k] for k in key.split())
                    halt(20 * s <= 3 * T, "path too long")
                    drift += w * (11 * times(s, s) // 20 + times(s, times(s, s)) // 6 + 2)
                drift += w * sum(turned[k] for k in key.split())
            drift = drift // 46656 + 1
        return {k: min(b[k], times(GAIN[k][0], flux) + drift + times(GAIN[k][1], start)) for k in kinds}
    for group in (inside, across):
        for _ in range(80):
            b.update(improve(group))
    lift = sum(w * times(sum(b[k] for k in key.split()), sum(b[k] for k in key.split())) for key, w in PATHS.items()) // (2 * 46656) + 1
    lift = lift * 10004 // 10000 + 1
    halt(nw <= nu and nu >= 360, "order of the angles")
    bend = sum(w * times(sum(U[k] for k in key.split()), sum(b[k] for k in key.split() if k[0] == "i")) for key, w in PATHS.items()) // 46656 + 1
    bend = bend * 10004 // 10000 + 1
    zi, zc, ai, ac = max(b[k] for k in inside), max(b[k] for k in across) + lift, max(b[k] for k in inside), max(b[k] for k in across)
    squares = du + dw + max(second([ai] * 4), second([ai, ac] * 2) + 2 * lift, second([ac] * 4) + 4 * lift)
    print("background 1/%d field 1/%d: start %s, links %s and %s of %s, squares %s of %s, lift %s" % (nu, nw, show(start), show(zi), show(zc), show(T // link), show(squares), show(T // square), show(lift, 7)))
    halt(max(zi, zc) * link <= T and squares * square <= T and 145 * max(zi, ac) <= T, "not inside")
    return zi, zc, bend


check(20000, 1300, 173, 205)
for case, (inner_wall, shift_wall, outer_wall) in (((20000, 7400, 820, 205), (3000, 100000, 837)), ((22000, 22000, 820, 205), (820, 3200, 1700))):
    zi, zc, bend = check(*case)
    print("product set: %s of 1/%d, %s of 1/%d, %s of 1/%d" % (show(zi), inner_wall, show(bend, 9), shift_wall, show(zc + 2 * bend), outer_wall))
    halt(inner_wall * zi <= T and shift_wall * bend <= T and outer_wall * (zc + 2 * bend) <= T, "not inside the product set")
    halt(820 * (T // outer_wall + 2 * (T // shift_wall) + 3) <= T and inner_wall >= 820, "product set too large")
print("ACCEPTED")
