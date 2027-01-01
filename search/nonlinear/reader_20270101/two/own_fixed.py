#!/usr/bin/env python3
"""Review 141, second program for the closing inequality, derived again from sections 3 to 5 of the note.  Whole numbers only, no code of average141.py.
Nonnegative numbers over 2^80, rounded up.  Random quantities are objects with a constant c (fluctuation) and a bound m of the average;
products of them are estimated in one place by three rules:
  cross(X, Y)   fixed vector . (X x Y):   2 sqrt(cX cY)/beta + mX mY
  two(X, Y)     two lengths:              s2(X) s2(Y),  s2 = sqrt(3 c/beta + m^2)
  many(X, ...)  three or four lengths:    product of s4,  s4 = sqrt(3 sqrt 3 c/beta) + m
usage: python3 -I -B own141.py TABLES DIRECTORY_OF_SUMS"""
from itertools import product
from math import isqrt
import sys

G = 1 << 80
BETA = 4782969
KINDS = [a + str(j) for a, n in (("i", 4), ("c", 4)) for j in range(n)] + [a + str(j) for a in "sfk" for j in range(3)]


def halt(ok, text):
    if not ok:
        raise SystemExit("REFUSED: " + text)


def q(a, b=1):
    halt(a >= 0 and b > 0, "sign")
    return (a * G + b - 1) // b


def x(*v):
    o = v[0]
    for t in v[1:]:
        o = (o * t + G - 1) // G
    return o


def over(a, n):
    return (a + n - 1) // n


def sq(a):
    r = isqrt(a * G)
    return r + (r * r < a * G)


const, done = {}, False
for line in open(sys.argv[1], encoding="utf-8"):
    w = line.split()
    if w[0] == "CONST":
        halt(w[1] not in const and int(w[2]) > 0, "constants")
        const[w[1]] = q(int(w[2]), 10 ** 15)
    done = w[0] == "DONE"
halt(done and set(const) == set(KINDS) | {"BLOCK", "CAP", "IALPHA", "IMEAN", "LAMBDA", "ROUT", "SLACK", "YONE"}, "tables")
sums, heads = {}, set()
for kind in KINDS:
    lines = open(sys.argv[2] + "/" + kind + ".txt", encoding="utf-8").read().split("\n")
    first, last = lines[0].split(), lines[-2].split()
    halt(first[0] == "CLASS" and first[1] == kind and last[0] == "ROWS" and lines[-1] == "", "head or end of " + kind)
    heads.add((first[3], first[5], first[7]))
    table = {}
    for line in lines[1:-2]:
        w = line.split()
        key = tuple(w[:1] + [int(t) for t in w[1:-1]])
        halt(key not in table and int(w[-1]) >= 0, "row of " + kind)
        table[key] = q(int(w[-1]), 1 << 60)
    halt(len(table) == int(last[1]), "number of rows of " + kind)
    parts = sum(table["part_" + t,] for t in ("first", "second", "curvature", "flow", "means", "multiplier", "observed")) + table["remainder",]
    halt(abs(sum(table["feedback", i] for i in range(8)) - parts) < G >> 30, "the feedback of %s is the sum of its parts" % kind)
    sums[kind] = table
halt(len(heads) == 1, "one background")
ANGLE, BOX, NPATHS = map(int, heads.pop())
halt(ANGLE >= 360 and NPATHS == 10473, "background angle and paths")
theta, step = q(1, ANGLE), q(101, 100 * ANGLE)
IA, CAP = const["IALPHA"], const["CAP"]


# ---------------------------------------------------------------- geometry
def kind_of_link(p, a):
    return sum(1 for j in range(4) if j != a and p[j] % 3) + (4 if p[a] % 3 == 1 else 0)


def edges(p, a, b):
    up = lambda r, j: tuple(t + (k == j) for k, t in enumerate(r))
    return [(p, a), (up(p, a), b), (up(p, b), a), (p, b)]


def kind_of_square(p, a, b):
    return sum(1 for j in range(4) if j not in (a, b) and p[j] % 3) + 3 * ((p[a] % 3 == 1) + (p[b] % 3 == 1))


four = {}
for p in product(range(3), repeat=4):
    for a in range(4):
        for b in range(a):
            four.setdefault(kind_of_square(p, b, a), set()).add(tuple(sorted(kind_of_link(*e) for e in edges(p, b, a))))
halt(all(len(t) == 1 for t in four.values()) and len(four) == 9, "kinds of squares")
four = {k: t.pop() for k, t in four.items()}
across = {((1, r, s, t), 0) for r, s, t in product((-1, 0, 1), repeat=3)}
at_face = {}                                                                   # squares with one or two of the 27 links: [kind, number of links of the face]
for (p, _) in across:
    for b in (1, 2, 3):
        for back in (0, 1):
            r = tuple(t - (back if k == b else 0) for k, t in enumerate(p))
            at_face[r, b] = [kind_of_square(r, 0, b), sum(e in across for e in edges(r, 0, b))]
singles = [k for k, n in at_face.values() if n == 1]
doubles = [k for k, n in at_face.values() if n == 2]
halt(len(singles) == len(doubles) == 54 and min(singles) >= 6 and 3 <= min(doubles) and max(doubles) < 6, "squares at a face")


def path_kinds():
    """weights over 46656 of the numbers of links of every kind on a path, straight from the definition"""
    from itertools import permutations
    table = {}
    signed = {}
    for z in product((-1, 0, 1), repeat=4):
        for go in permutations(range(4)):
            for back in permutations(range(4)):
                moves = [(a, z[a]) for a in go if z[a]] + [(0, 1)] * 3 + [(a, -z[a]) for a in back if z[a]]
                k = 0
                while k + 1 < len(moves):
                    if moves[k][0] == moves[k + 1][0] and moves[k][1] + moves[k + 1][1] == 0:
                        del moves[k:k + 2]
                        k = max(0, k - 1)
                    else:
                        k += 1
                p, path = [0, 0, 0, 0], []
                for a, s in moves:
                    low = tuple(t - (1 if s < 0 and j == a else 0) for j, t in enumerate(p))
                    path.append(((low, a), s))
                    p[a] += s
                count = [0] * 8
                for e, _ in path:
                    count[kind_of_link(*e)] += 1
                table[tuple(count)] = table.get(tuple(count), 0) + 1
                for i, (e, s) in enumerate(path):
                    for f, t in path[i + 1:]:
                        signed[e, f] = signed.get((e, f), 0) + s * t
                        signed[f, e] = signed.get((f, e), 0) - s * t
    halt(sum(table.values()) == 46656, "weight of the paths")
    pair = {}
    for (e, f), v in signed.items():
        u = kind_of_link(*e), kind_of_link(*f)
        pair[u] = pair.get(u, 0) + abs(v)
    return table, pair


PATHS, ORDERED = path_kinds()


def mean(fn):
    """mean over the paths of fn(numbers of links)"""
    return over(sum(w * fn(n) for n, w in PATHS.items()), 46656)


dot = lambda n, v: sum(a * b for a, b in zip(n, v))
mu = sums["c3"]["mu",]
halt(mu > 0 and all(t["mu",] == mu for t in sums.values()), "one multiplier")
kappa = max(t[("kappa",)] for t in sums.values())


def push(link, square):
    """size of H[b, tau_f v]/|v| for a field b with the given bounds on links and squares"""
    t = 0
    for k in singles:
        t += square[k] + x(theta, sum(link[i] for i in four[k]))
    for k in doubles:
        t += 5 * x(step, square[k]) + 2 * x(theta, sum(link[i] for i in four[k]))
    return t + x(mu, mean(lambda n: dot(n, link)))


r_link, r_square = [sq(const[k]) for k in KINDS[:8]], [sq(const[k]) for k in KINDS[8:]]
loose = 54 * const["SLACK"]
force_root = sq(54 * G + x(loose, loose)) + 54 * x(8 * CAP + 4 * theta, const["ROUT"] + const["YONE"]) + push(r_link, [0, 0, 0] + r_square[3:6] + [0, 0, 0])
ROOT3 = sq(3 * G)


class Random:
    """a linear function of z with values in R^3: root of its constant, bound of its average"""

    def __init__(self, r, m):
        self.r, self.m = r, m
        c = x(r, r)
        self.s2 = sq(over(3 * c, BETA) + x(m, m))
        self.s4 = sq(over(3 * x(ROOT3, c), BETA)) + m


def cross(a, b):
    return over(2 * x(a.r, b.r), BETA) + x(a.m, b.m)


def image(bound):
    m, n = bound[:8], bound[8:]
    Zl, Zs = [Random(r, t) for r, t in zip(r_link, m)], [Random(r, t) for r, t in zip(r_square, n)]
    face = Random(force_root, push(m, n))
    s2, s4 = [t.s2 for t in Zl], [t.s4 for t in Zl]
    # the lift y: E|y| <= y2, with two of three or four factors y4; as one factor in a longer product, using |z| <= 1/173 once, y1
    half2, half4 = over(mean(lambda c: x(dot(c, s2), dot(c, s2))), 2), over(mean(lambda c: x(dot(c, s4), dot(c, s4))), 2)
    y2, y4 = x(IA, half2), x(IA, half4)
    y1 = over(x(IA, mean(lambda c: sum(c) * dot(c, s4))), 2 * 173)
    a4 = [t + (y1 if i > 3 else 0) for i, t in enumerate(s4)]
    main = over(sum(v * cross(Zl[i], Zl[j]) for (i, j), v in ORDERED.items()), 2 * 46656)          # | n . D^2 g[z,z] | / 2, first part
    third = over(mean(lambda c: x(dot(c, s4), dot(c, s4), dot(c, s4))), 6)
    mixed = x(mean(lambda c: dot(c, s4)) + y1, y4)
    higher = third + mixed
    along = main + x(kappa, half2) + higher + x(2 * kappa, IA, half2 + higher) + x(kappa, y2)         # E | n . y_f | seen from the common centre
    length = mean(lambda c: sum(c) * G)
    lifted_link = lambda t: [0] * 4 + [t] * 4
    lifted_square = lambda t: [0] * 3 + [5 * x(step, t)] * 3 + [4 * t] * 3
    one_lift = push(lifted_link(G), lifted_square(G))
    edge = lambda v, k: sum(v[i] for i in four[k])
    crossing = [sum(i > 3 for i in four[k]) for k in range(9)]
    result = []
    for kind in KINDS:
        t = sums[kind]
        col = lambda name, size=8: [t[name, i] for i in range(size)]
        e1, es, ek, sw, w8 = col("pairs"), col("pairs_signed"), col("pairs_kappa"), col("square_w", 9), col("w")
        cf = [(i, j, t["cubic_f", i, j]) for i in range(8) for j in range(i, 8)]
        cw = [(i, k, t["cubic_w", i, k]) for i in range(8) for k in range(9)]
        tr = [(i, j, t["triple", i, j]) for i in range(8) for j in range(8)]
        rep, vis = t["repair",], t["visits",]
        dy = x(IA, sum(x(e, s) for e, s in zip(e1, s4)) + x(y1, vis))                              # sum over faces of |y'|, one factor
        terms = {}
        terms["feedback"] = sum(x(t["feedback", i], m[i]) for i in range(8)) + x(rep, face.m)
        terms["cubic"] = sum(x(v, cross(Zl[i], Zl[j])) for i, j, v in cf) + sum(x(v, cross(Zl[i], Zs[k])) for i, k, v in cw)
        terms["cubic, loop"] = over(sum(x(theta, sw[k], edge(s2, k), edge(s2, k)) for k in range(9)), 2)
        terms["cubic, paths"] = over(x(mu, sum(x(v, s2[i], s2[j]) for i, j, v in tr)), 2)
        terms["force"] = sum(x(es[i], cross(face, Zl[i])) for i in range(8))
        terms["force, rotation"] = sum(x(face.s2, s2[i], ek[i] + x(IA, 2 * ek[i] + x(length, CAP, e1[i]))) for i in range(8))
        terms["force, second order"] = x(IA, face.s4, x(y4, vis) + over(sum(x(v, a4[i], a4[j]) for i, j, v in tr), 2))
        terms["lift"] = x(t["lambda",], main + higher) + x(t["lambda_kappa",], half2)
        terms["lift, observed"] = {"i": 0, "s": 0, "c": along, "k": 4 * along, "f": x(2 * kappa + 5 * step, y2)}[kind[0]]
        terms["lift, curved"] = sum(x(t["feedback", i], y2) for i in range(4, 8)) + x(rep, push(lifted_link(y2), lifted_square(y2)))
        terms["two lifts"] = x(one_lift, y4, dy)
        l4, q4 = lifted_link(y4), lifted_square(y4)
        terms["cubic with a lift"] = (sum(x(v, x(s4[i], l4[j]) + x(l4[i], s4[j])) for i, j, v in cf) + sum(x(v, x(l4[i], Zs[k].s4) + x(s4[i], q4[k])) for i, k, v in cw)
                                      + sum(x(sw[k], theta, edge(s4, k), crossing[k] * y4) + over(x(sw[k], crossing[k] * y4, crossing[k] * y4), 2) for k in range(9))
                                      + x(mu, y4, sum(x(e, s) for e, s in zip(e1, s4))) + over(x(mu, y4, y4, vis), 2))
        near = [1 if k in singles else 2 for k in range(9)]
        faces = sum(x(edge(a4, k), edge(a4, k)) for k in singles) + 2 * sum(x(edge(a4, k), edge(a4, k)) for k in doubles)
        terms["cubic with the second lift"] = over(x(dy, faces + x(mu, mean(lambda c: x(dot(c, a4), dot(c, a4))))), 2)
        faces3 = sum(x(edge(a4, k), edge(a4, k), edge(a4, k)) for k in singles) + 2 * sum(x(edge(a4, k), edge(a4, k), edge(a4, k)) for k in doubles)
        terms["fourth order"] = over(sum(x(sw[k], edge(a4, k), edge(a4, k), edge(a4, k)) for k in range(9)) + x(dy, faces3 + x(mu, mean(lambda c: x(dot(c, a4), dot(c, a4), dot(c, a4)))))
                                     + x(mu, 11 * max(a4), sum(x(v, a4[i], a4[j]) for i, j, v in tr)), 6)
        terms["density"] = over(x(const["BLOCK"], sum(w8[:4])) + 3 * x(const["IMEAN"] + IA, vis + dy) + x(CAP, sum(w8) + 27 * dy), BETA)
        terms["edge"] = over(x(q(34, 10 ** 4), sum(w8)) + x(q(40, 10 ** 4), sum(sw)), BETA)
        result.append((sum(terms.values()), terms))
    return result


bound = [0] * 17
start = None
for turn in range(300):
    new = [t for t, _ in image(bound)]
    start = start or new
    halt(max(new) < G // 50, "the averages do not close")
    still = max(b - a for a, b in zip(bound, new))
    bound = new
    if still * 10 ** 8 < max(new):
        break
bound = [b + b // 250 for b in bound]
again = image(bound)
unit = [173] * 8 + [205] * 9


def text(v):
    d = over(v * 10 ** 5, G)
    return "%d.%05d" % (d // 10 ** 5, d % 10 ** 5)


print("background 1/%d, box %d; force on a face: root %s" % (ANGLE, BOX, text(force_root)))
for k, b, s, u in zip(KINDS, bound, start, unit):
    print(k, text(b * u), text(s * u))
hard = again[7][1]
print("terms of c3 in units 1/beta:", "; ".join("%s %d" % (k, over(v * BETA, G)) for k, v in hard.items()))
halt(all(t * 1000 <= b * 999 for (t, _), b in zip(again, bound)), "the bounds do not reproduce themselves")
halt(all(15 * 173 * b <= G for b in bound[:8]) and all(20 * 205 * b <= G for b in bound[8:]), "one fifteenth and one twentieth")
print("ACCEPTED")
