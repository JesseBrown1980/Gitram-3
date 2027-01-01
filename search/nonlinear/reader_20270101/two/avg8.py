#!/usr/bin/env python3
"""Review 141, first program for the closing inequality: the averages on the set of Review 140 are at most one fifteenth of the bound of a link and one twentieth of the bound of a square.  Whole numbers only.
Every quantity is a nonnegative number over U = 10^30, rounded up at every step; every formula increases with its arguments.
usage: python3 -I -B average141.py constants.txt DIRECTORY_OF_RESPONSES"""
from itertools import permutations, product
from math import isqrt
import sys

U = 10 ** 30
BETA, RR, RS = 9 ** 7, 173, 205
NAMES = ["i0", "i1", "i2", "i3", "c0", "c1", "c2", "c3", "s0", "s1", "s2", "f0", "f1", "f2", "k0", "k1", "k2"]


def need(ok, what):
    if not ok:
        raise ValueError(what)


def fr(p, q=1):
    need(p >= 0 and q > 0, "sign")
    return -((-p * U) // q)


def mul(*t):
    r = t[0]
    for x in t[1:]:
        r = -((-r * x) // U)
    return r


def div(a, n):
    return -((-a) // n)


def root(a):
    return isqrt(a * U) + 1


# ---------------------------------------------------------------- input
C = {}
for row in open(sys.argv[1], encoding="utf-8"):
    k, v = row.split()
    need(k not in C, "a constant twice")
    C[k] = fr(int(v), 10 ** 12)
need(sorted(C) == sorted(NAMES + ["X", "Y", "INVALPHA", "INVMEAN", "LOOSE", "SC", "YF", "BLOCKGRAD"]) and min(C.values()) > 0, "constants")
PARTS = [("PARTS", t) for t in ("first", "second", "curvature", "multiplier", "means", "gauge", "observed")]
SINGLE = [("NORM",), ("NORM2",), ("RESIDUAL",), ("PARTS", "vfirst"), ("PARTS", "vsecond"), ("PARTS", "block"), ("MU",), ("TMAX",), ("VS",), ("MW",), ("LAM",), ("LAMk",)]
ROWS = set(PARTS + SINGLE + [(t, i) for t in ("A", "W", "E1", "E1s", "E1k") for i in range(8)] + [("SW", i) for i in range(9)])
DATA, HEAD = {}, set()
for name in NAMES:
    d = {}
    for row in open(sys.argv[2] + "/" + name + ".txt", encoding="utf-8"):
        p = row.split()
        if p[0] == "NAME":
            need(p[1] == name and p[2] == "B" and p[4] == "D", "head")
            HEAD.add((int(p[3]), int(p[5])))
        elif p[0] == "END":
            need(int(p[1]) == len(d) and name not in DATA, "complete output of " + name)
            DATA[name] = d
        else:
            k = tuple(int(t) if t.isdigit() else t for t in p[:-1])
            need(k not in d and name not in DATA and int(p[-1]) >= 0, "a row twice, late or negative")
            d[k] = int(p[-1])
    need(name in DATA, "complete output of " + name)
    need(ROWS == {k for k in d if k[0] not in ("T1", "T2", "TR")}, "names of the rows of " + name)
    need(sum(d["A", i] for i in range(8)) == sum(d[t] for t in PARTS) + d["RESIDUAL",] * 2 ** 30, "the feedback is the sum of its parts in " + name)
need(len(HEAD) == 1, "one background angle")
B, BOX = HEAD.pop()
need(B >= 360 and BOX >= 1, "the constants of Review 140 hold for background angles up to 1/360")
TH, DB = fr(1, B), fr(101, 100 * B)
c, cp = [C[n] for n in NAMES[:8]], [C[n] for n in NAMES[8:]]
IA, XX, SQ3 = C["INVALPHA"], C["X"], root(3 * U)

# ---------------------------------------------------------------- paths of one face, by class of link
AX = (0, 1, 2, 3)


def cr3(v):
    return (v + 1) % 3 - 1


def lc(x, a):
    return (4 if cr3(x[a]) == 1 else 0) + sum(cr3(x[j]) != 0 for j in AX if j != a)


def move(x, a, k=1):
    return tuple(x[j] + (k if j == a else 0) for j in AX)


COUNT, PAIR, TOTAL = {}, {}, 0
for z in product((-1, 0, 1), repeat=4):
    orders = list(permutations([a for a in AX if z[a]]))
    w = 46656 // (81 * len(orders) ** 2)
    need(w * 81 * len(orders) ** 2 == 46656, "weight")
    for left in orders:
        for right in orders:
            x, p = (0, 0, 0, 0), []
            for a, s in [(a, z[a]) for a in left] + [(0, 1)] * 3 + [(a, -z[a]) for a in reversed(right)]:
                y = move(x, a, s)
                e = (min(x, y), a)
                if p and p[-1] == (e, -s):
                    p.pop()
                else:
                    p.append((e, s))
                x = y
            need(x == (3, 0, 0, 0), "end of a path")
            TOTAL += w
            n = [0] * 8
            for e, _ in p:
                n[lc(*e)] += 1
            COUNT[tuple(n)] = COUNT.get(tuple(n), 0) + w
            for i, (e, s) in enumerate(p):
                for j, (f, t) in enumerate(p):
                    if j != i:
                        PAIR[e, f] = PAIR.get((e, f), 0) + (w * s * t if j < i else -w * s * t)
need(TOTAL == 46656, "weights")
KS = [[0] * 8 for _ in range(8)]
for (e, f), v in PAIR.items():
    KS[lc(*e)][lc(*f)] += abs(v)
M8 = [sum(w * n[i] for n, w in COUNT.items()) for i in range(8)]


def words(v, k, times=1):
    """sum over the paths of weight * (sum of v over the links)^k"""
    t = 0
    for n, w in COUNT.items():
        s = sum(a * b for a, b in zip(n, v))
        t += w * mul(*([s] * k))
    return div(t * times, 46656)


# ---------------------------------------------------------------- squares: classes of their links, and the 108 squares at a face
COMP, COR, FAC, CORL, FACL = {}, [0] * 9, [0] * 9, [0] * 8, [0] * 8


def scl(x, a, b):
    return 3 * ((cr3(x[a]) == 1) + (cr3(x[b]) == 1)) + sum(cr3(x[j]) != 0 for j in AX if j not in (a, b))


for x in product((-1, 0, 1), repeat=4):
    for a in AX:
        for b in range(a + 1, 4):
            four = tuple(sorted((lc(x, a), lc(move(x, a), b), lc(move(x, b), a), lc(x, b))))
            need(COMP.setdefault(scl(x, a, b), four) == four, "links of a square class")
need(sorted(COMP) == list(range(9)), "square classes")
for y in product((-1, 0, 1), repeat=3):
    x = (1,) + y
    for b in (1, 2, 3):
        for x1 in (x, move(x, b, -1)):
            k = scl(x1, 0, b)
            if k >= 6:
                COR[k] += 1
                for t in COMP[k]:
                    CORL[t] += 1
            elif x1 == x:
                FAC[k] += 1
                for t in COMP[k]:
                    FACL[t] += 1
need(sum(COR) == 54 and sum(FAC) == 54, "squares at a face")
NCR = [sum(t >= 4 for t in COMP[k]) for k in range(9)]
need(len({DATA[n]["MU",] for n in NAMES}) == 1 and DATA["c3"]["MU",] > 0, "one multiplier")
MU = fr(DATA["c3"]["MU",], 2 ** 30)
KAP = max(fr(DATA[n][("TMAX",)], 2 ** 30) for n in NAMES)


def force(M, N):
    """bound of |H_U[b, tau_f v]| / |v| for a field b with |b_l| <= M, |Phi_p(b)| <= N by class"""
    t = sum(COR[k] * N[k] for k in range(9)) + mul(TH, sum(CORL[i] * M[i] for i in range(8)))
    t += 5 * mul(DB, sum(FAC[k] * N[k] for k in range(9))) + 2 * mul(TH, sum(FACL[i] * M[i] for i in range(8)))
    return t + mul(MU, div(sum(M8[i] * M[i] for i in range(8)), 46656))


# the force on a face, all components together: |n . Lambda_f| <= ROOTF sqrt(T)
sc, sp = [root(t) for t in c], [root(t) for t in cp]
ROOTF = root(54 * U + mul(54 * C["LOOSE"], 54 * C["LOOSE"])) + 54 * mul(8 * XX + 4 * TH, C["SC"] + C["YF"]) + force(sc, [0] * 3 + sp[3:6] + [0] * 3)
CF = mul(ROOTF, ROOTF)


def coefficients(name):
    d = DATA[name]
    g = lambda *k: fr(d[k], 2 ** 32)
    h = lambda *k: fr(d[k], 2 ** 62)
    o = {"A": [h("A", i) for i in range(8)], "VS": g("VS"), "MW": g("MW"), "LAM": g("LAM"), "LAMk": h("LAMk"), "W": [g("W", i) for i in range(8)],
         "E1": [g("E1", i) for i in range(8)], "E1s": [g("E1s", i) for i in range(8)], "E1k": [h("E1k", i) for i in range(8)],
         "SW": [g("SW", k) for k in range(9)]}
    o["T1"] = [(i, j, g("T1", i, j)) for i in range(8) for j in range(8) if ("T1", i, j) in d]
    o["T2"] = [(i, k, g("T2", i, k)) for i in range(8) for k in range(9) if ("T2", i, k) in d]
    o["TR"] = [(i, j, fr(d[("TR", i, j)], 46656 * 2 ** 32)) for i in range(8) for j in range(8) if ("TR", i, j) in d]
    need(len(o["T1"]) + len(o["T2"]) + len(o["TR"]) == sum(k[0] in ("T1", "T2", "TR") for k in d), "every table entry is used")
    return o


COEF = {n: coefficients(n) for n in NAMES}
EDGE_L, EDGE_S = fr(34, 10 ** 4), fr(40, 10 ** 4)                      # density of |z_l| and |Phi_p(z)| at the edge of the set, for averages up to one tenth


def step(v):
    """bounds of the averages from bounds of the averages"""
    M, N = v[:8], v[8:]
    b1 = lambda t: div(t, BETA)
    P = lambda i, j: b1(2 * mul(sc[i], sc[j])) + mul(M[i], M[j])
    Pq = lambda i, k: b1(2 * mul(sc[i], sp[k])) + mul(M[i], N[k])
    S = [root(b1(3 * c[i]) + mul(M[i], M[i])) for i in range(8)]
    L = [root(b1(3 * mul(SQ3, c[i]))) + M[i] for i in range(8)]
    Ls = [root(b1(3 * mul(SQ3, cp[k]))) + N[k] for k in range(9)]
    F0 = force(M, N)
    PF = lambda i: b1(2 * mul(ROOTF, sc[i])) + mul(F0, M[i])
    SF_ = root(b1(3 * CF) + mul(F0, F0))
    LF = root(b1(3 * mul(SQ3, CF))) + F0
    half, cube = words(S, 2), div(words(L, 3), 6)
    half = div(half, 2)
    Y2, Y3 = mul(IA, half), mul(IA, div(words(L, 2), 2))
    Y4 = mul(IA, div(sum(w * sum(n) * sum(a * b for a, b in zip(n, L)) for n, w in COUNT.items()), 46656 * 2 * RR))
    La = [L[i] + (Y4 if i >= 4 else 0) for i in range(8)]
    m1 = div(sum(M8[i] * L[i] for i in range(8)), 46656)
    mix = mul(m1 + Y4, Y3)
    main = div(sum(KS[i][j] * P(i, j) for i in range(8) for j in range(8)), 2 * 46656)
    rest = half + cube + mix
    near = main + mul(KAP, half) + cube + mix + mul(2 * KAP, IA, rest) + mul(KAP, Y2)   # E|n.y| in the common frame
    crossing = [0] * 4 + [Y2] * 4
    PhiY = lambda y: [0] * 3 + [5 * mul(DB, y)] * 3 + [4 * y] * 3
    mx = div(mul(sum(M8) * U, XX), 46656)
    unit = force([0] * 4 + [U] * 4, PhiY(U))
    sq = lambda V, k: sum(V[t] for t in COMP[k])
    out = []
    for name in NAMES:
        o = COEF[name]
        t = sum(mul(o["A"][i], M[i]) for i in range(8)) + mul(o["VS"], F0)
        # third derivative of the squares, and of the averages with the multiplier
        t += sum(mul(q, P(i, j)) for i, j, q in o["T1"]) + sum(mul(q, Pq(i, k)) for i, k, q in o["T2"])
        t += div(sum(mul(o["SW"][k], TH, sq(S, k), sq(S, k)) for k in range(9)), 2)
        t += div(mul(MU, sum(mul(q, S[i], S[j]) for i, j, q in o["TR"])), 2)
        # force on the faces times the first variation of the lift
        t += sum(mul(o["E1s"][i], PF(i)) for i in range(8))
        t += mul(SF_, sum(mul(S[i], o["E1k"][i] + 2 * mul(IA, o["E1k"][i]) + mul(mx, IA, o["E1"][i])) for i in range(8)))
        t += mul(IA, LF, Y3, o["MW"]) + div(mul(IA, LF, sum(mul(q, La[i], La[j]) for i, j, q in o["TR"])), 2)
        # the lift itself
        t += mul(o["LAM"], main + cube + mix) + mul(o["LAMk"], half)
        t += {"c": near, "k": 4 * near, "f": 2 * mul(KAP, Y2) + 5 * mul(DB, Y2)}.get(name[0], 0)
        t += sum(mul(o["A"][i], crossing[i]) for i in range(8)) + mul(o["VS"], force(crossing, PhiY(Y2)))
        # the lift and its first variation
        yp = mul(IA, sum(mul(o["E1"][i], L[i]) for i in range(8)) + mul(Y4, o["MW"]))
        t += mul(unit, Y3, yp)
        # third derivative with one or two lifts
        yc = [0] * 4 + [Y3] * 4
        py = PhiY(Y3)
        t += sum(mul(q, mul(L[i], yc[j]) + mul(yc[i], L[j])) for i, j, q in o["T1"]) + sum(mul(q, mul(yc[i], Ls[k]) + mul(L[i], py[k])) for i, k, q in o["T2"])
        t += sum(mul(o["SW"][k], TH, sq(L, k), NCR[k] * Y3) + div(mul(o["SW"][k], NCR[k] * Y3, NCR[k] * Y3), 2) for k in range(9))
        t += mul(MU, Y3, sum(mul(o["E1"][i], L[i]) for i in range(8))) + div(mul(MU, Y3, Y3, o["MW"]), 2)
        t += div(mul(yp, sum((COR[k] + 2 * FAC[k]) * mul(sq(La, k), sq(La, k)) for k in range(9)) + mul(MU, words(La, 2))), 2)
        # fourth derivative
        t += div(sum(mul(o["SW"][k], sq(La, k), sq(La, k), sq(La, k)) for k in range(9)), 6)
        t += div(mul(yp, sum((COR[k] + 2 * FAC[k]) * mul(sq(La, k), sq(La, k), sq(La, k)) for k in range(9)) + mul(MU, words(La, 3))), 6)
        t += div(mul(MU, 11 * max(La), sum(mul(q, La[i], La[j]) for i, j, q in o["TR"])), 6)
        # density and boundary
        t += b1(mul(C["BLOCKGRAD"], sum(o["W"][:4])) + 3 * mul(C["INVMEAN"] + IA, o["MW"] + yp) + mul(XX, sum(o["W"]) + 27 * yp))
        t += b1(mul(EDGE_L, sum(o["W"])) + mul(EDGE_S, sum(o["SW"])))
        out.append(t)
    return out


LIMIT = [fr(1, 15 * RR)] * 8 + [fr(1, 20 * RS)] * 9                     # both below one tenth, as the edge terms need
v = [0] * 17
for _ in range(400):
    n = step(v)
    if max(abs(a - b) for a, b in zip(n, v)) * 10 ** 9 < max(n) or max(n) > U // 100:
        break
    v = n
START = step([0] * 17)
v = [div(t * 1005, 1000) for t in v]
w = step(v)


def show(t, k=5):
    ten = int("1" + "0" * k)
    q = div(t * ten, U)
    return str(q // ten) + "." + str(q % ten).zfill(k)


print("background angle 1/%d, box of %d blocks to each side of the block of the witness, beta 9^7; root of the constant of the force on a face <= %s" % (B, BOX, show(ROOTF, 3)))
print("class, bound of the average as a share of R = 1/173 or r = 1/205, the same without feedback")
for name, a, s in zip(NAMES, v, START):
    top = RR if name[0] in "ic" else RS
    print(name, show(a * top), show(s * top))
need(all(1000 * a <= 999 * b for a, b in zip(w, v)), "the bounds reproduce themselves with room")
need(all(a <= b for a, b in zip(v, LIMIT)), "one fifteenth and one twentieth")
print("PASS"); print([(n,show(a*(RR if n[0] in "ic" else RS),8),show(b*(RR if n[0] in "ic" else RS),8)) for n,a,b in zip(NAMES,v,START)])
