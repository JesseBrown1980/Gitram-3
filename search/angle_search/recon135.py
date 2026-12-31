#!/usr/bin/env python3
"""Review 135, second program: the one of Review 133 at angle 1/33, with the sharper bound of the multiplier.  It shares no code with window135.py and derives the first-order forms differently:

* every form is read off from products of quaternions with one infinitesimal curvature, not from tensor formulas;
* strips come from all labelled orderings, and the first-order maps are compared with the exact linear identity they must satisfy;
* allowances are carried as integers over 10^18, rounded up at every step;
* positivity uses real matrices, the opposite elimination order and another scale.

The inequalities are those of the note.  Integers only; standard library only; run with -I -B.
"""
import sys
from itertools import combinations, permutations, product
from operator import mul

A0 = 33
U = 10 ** 11
FINE = 10 ** 18
T = 17280
PTS = [(a, b, c, d) for a in range(-1, 5) for b in (-1, 0, 1) for c in (-1, 0, 1) for d in (-1, 0, 1)]
PSET = frozenset(PTS)


def sure(c, m):
    if not c:
        raise ArithmeticError(m)


def ceil(p, q):
    return -(-p // q)


def add(x, i, k):
    return x[:i] + (x[i] + k,) + x[i + 1:]


EDGE = [(x, i) for x in PTS for i in range(4) if add(x, i, 1) in PSET]
NR = {e: k for k, e in enumerate(EDGE)}
M = len(EDGE)
FACE = [(x, i, j) for x in PTS for i in range(4) for j in range(i + 1, 4) if add(add(x, i, 1), j, 1) in PSET]
FN = {f: k for k, f in enumerate(FACE)}
F = len(FACE)
MID = [i == 0 and x[0] == 1 for x, i in EDGE]
WIDE = [abs(2 * x[0] + (1 if i == 0 else 0) - 3) * (0 if i == 0 else 1) + sum(2 * abs(x[j]) for j in (1, 2, 3) if j != i) for x, i in EDGE]   # 4 d
LOOP = []                                               # the four links of a face in cyclic order: link, direction, start, end
for x, i, j in FACE:
    c = (x, add(x, i, 1), add(add(x, i, 1), j, 1), add(x, j, 1))
    LOOP.append(((NR[x, i], 1, c[0], c[1]), (NR[c[1], j], 1, c[1], c[2]), (NR[c[3], i], -1, c[2], c[3]), (NR[x, j], -1, c[3], c[0])))


def core(x):
    return (0, 0, 0, 0) if x[0] < 2 else (3, 0, 0, 0)


def go(x, i, s):
    y = add(x, i, s)
    return y, NR[(x if s > 0 else y), i]


def cross(x, first, second):
    """face swept when (first, second) is exchanged at x, with the sign of first-then-second, and the middle-strip weight times 8"""
    (i, s), (j, t) = first, second
    z = x
    if s < 0:
        z = add(z, i, -1)
    if t < 0:
        z = add(z, j, -1)
    k = FN[(z, i, j) if i < j else (z, j, i)]
    g = WIDE[LOOP[k][0][0]] + WIDE[LOOP[k][2][0]] if FACE[k][1] == 0 and FACE[k][0][0] == 1 else 0
    return k, s * t * (1 if i < j else -1), g


def outside(b, w, k):
    x, tot = b, 0
    for m, (i, s) in enumerate(w):
        x, e = go(x, i, s)
        if m not in (k, k + 1):
            tot += WIDE[e]
    return tot


def at(b, w, k):
    x = b
    for i, s in w[:k]:
        x = add(x, i, s)
    return x


def labelled(b, v):
    return [(i, 1 if v[i] > b[i] else -1) for i in range(4) for _ in range(abs(v[i] - b[i]))]


def fact(n):
    return n * fact(n - 1) if n > 1 else 1


def link_strips():
    rows, conj = [], []
    for x, i in EDGE:
        y = add(x, i, 1)
        r, c = [0] * F, 0
        for b0 in (1, 2):
            b = (b0, 0, 0, 0)
            grows = y[i] > b[i]
            far = y if grows else x
            ls = labelled(b, far)
            mine = [k for k, l in enumerate(ls) if l[0] == i]
            w0 = T // (2 * fact(len(ls)) * len(mine))
            sure(w0 * 2 * fact(len(ls)) * len(mine) == T, "weights")
            for perm in permutations(range(len(ls))):
                for m in mine:
                    w = [ls[k] for k in perm]
                    k = perm.index(m)
                    while k + 1 < len(w):
                        if w[k + 1][0] != i:
                            f, s, g = cross(at(b, w, k), w[k], w[k + 1])
                            r[f] += (-s if grows else s) * w0
                            c += w0 * (2 * outside(b, w, k) + g)
                        w[k], w[k + 1] = w[k + 1], w[k]
                        k += 1
        rows.append(r)
        conj.append(c)
    return rows, conj


def site_strips():
    rows, conj = {}, {}
    for v in PTS:
        c = core(v)
        r, e = [0] * F, 0
        for b0 in (1, 2) if v != c else ():
            b = (b0, 0, 0, 0)
            s = 1 if c[0] > b0 else -1
            n = abs(c[0] - b0)
            tr = [(j, v[j]) for j in (1, 2, 3) if v[j]]
            if (v[0] - c[0]) * s < 0:                     # the block path turns back towards the base: bring that step forward and cancel
                ls = [(0, -s)] + tr
                w0 = T // (2 * fact(len(ls)))
                for perm in permutations(range(len(ls))):
                    w = [ls[k] for k in perm]
                    k = perm.index(0)
                    while k:
                        f, t, g = cross(at(c, w, k - 1), w[k - 1], w[k])
                        r[f] += t * w0
                        e += w0 * (2 * outside(c, w, k - 1) + g + 2 * WIDE[LOOP[f][0][0]] + 2 * WIDE[LOOP[f][2][0]])
                        w[k - 1], w[k] = w[k], w[k - 1]
                        k -= 1
                n -= 1
            m = abs(v[0] - b0)
            ls = [(0, s)] * m + tr
            picks = list(combinations(range(m), n))
            w0 = T // (2 * fact(len(ls)) * len(picks))
            sure(w0 * 2 * fact(len(ls)) * len(picks) == T, "weights")
            for perm in permutations(range(len(ls))):
                for pick in picks:
                    w = [(ls[k], k in pick) for k in perm]
                    done = 0
                    for _ in pick:
                        k = min(q for q in range(done, len(w)) if w[q][1])
                        while k > done:
                            if w[k - 1][0][0]:
                                bare = [l for l, _ in w]
                                f, t, g = cross(at(b, bare, k - 1), bare[k - 1], bare[k])
                                r[f] -= t * w0
                                e += w0 * (2 * outside(b, bare, k - 1) + g)
                            w[k - 1], w[k] = w[k], w[k - 1]
                            k -= 1
                        done += 1
        rows[v], conj[v] = r, e
    return rows, conj


def frames():
    """linear site frames: sum of link logs along the mean path from the bases, over 1440"""
    out = {}
    for v in PTS:
        r = [0] * M
        for b0 in (1, 2):
            ls = labelled((b0, 0, 0, 0), v)
            w0 = 720 // fact(len(ls))
            for w in permutations(ls):
                x = (b0, 0, 0, 0)
                if b0 == 2:
                    r[NR[(1, 0, 0, 0), 0]] += w0
                for i, s in w:
                    x, e = go(x, i, s)
                    r[e] += s * w0
        out[v] = r
    return out


def inner_paths():
    """sum of link logs along the mean path from the block centre, over 24"""
    out = {}
    for v in PTS:
        r = [0] * M
        ls = labelled(core(v), v)
        for w in permutations(ls):
            x = core(v)
            for i, s in w:
                x, e = go(x, i, s)
                r[e] += s * (24 // fact(len(ls)))
        out[v] = r
    return out


def stokes(link, site):
    """both strip maps must reproduce the linear gauge transformations exactly on the curls of any link field"""
    fr, ins = frames(), inner_paths()
    curl = [[(e, s) for e, s, _, _ in l] for l in LOOP]

    def pull(row):
        o = [0] * M
        for k, t in enumerate(row):
            if t:
                for e, s in curl[k]:
                    o[e] += t * s
        return o
    for k, (x, i) in enumerate(EDGE):                     # h = g + frame(x) - frame(y)
        want = [T // 1440 * (a - b) for a, b in zip(fr[x], fr[add(x, i, 1)])]
        want[k] += T
        sure(pull(link[k]) == want, "link strips")
    for v in PTS:                                         # inner path to v, in window variables, against the site strips
        want = [T // 24 * a for a in ins[v]]
        c, w = core(v), T // 1440
        want = [a + w * (b - d) for a, b, d in zip(want, fr[c], fr[v])]
        sure(pull(site[v]) == want, "site strips")


def frame_variance():
    out = {}
    for n in range(3):
        for s in range(4):
            words = []
            for extra in (0, 1):
                ls = [0] * (n + extra) + list(range(1, s + 1))
                for w in permutations(range(len(ls))):
                    word = [0] * (1 - extra) + [ls[k] for k in w]
                    z = 0
                    lab = []
                    for l in word:
                        lab.append(l if l else -z)
                        z += 0 if l else 1
                    words.append((frozenset((a, b) for a, b in combinations(lab, 2) if a > b), 720 // fact(len(ls))))
            d = {}
            for a, p in words:
                d[a] = d.get(a, 0) + p
            out[n, s] = sum(p * q * len(a ^ b) * len(a ^ b) for a, p in d.items() for b, q in d.items())      # over 1440^2
    return out


def fx(p, q):
    return ceil(p * FINE, q)


def prod(*v):
    o = FINE
    for t in v:
        o = ceil(o * t, FINE)
    return o


class Bounds:
    def __init__(s, conj, site, sconj):
        s.d, s.D = fx(1, A0), fx(101, 100 * A0)
        q = frame_variance()

        def k(x):
            return fx(125 * q[min(abs(x[0] - 1), abs(x[0] - 2)), sum(1 for t in x[1:] if t)], 498 * 1440 * 1440)
        s.link = []
        for n, (x, i) in enumerate(EDGE):
            y, w = add(x, i, 1), fx(WIDE[n], 4)
            if MID[n]:
                r, j = ceil(k(x) + k(y), 2), 24
            else:
                r, j = k(x if 2 * x[i] >= (3 if i == 0 else 0) else y), 6
            s.link.append(prod(fx(conj[n], 8 * T), s.D, s.d) + prod(fx(101, 100), w, r + ceil(prod(fx(101, 100), fx(101, 100), w, w), j), s.d, s.d, s.d))
        mean_square = [0, 0, fx(1, 2), fx(19, 6), fx(67, 6)]
        s.turn, s.err, s.size = [], [], []
        for n, (x, i) in enumerate(EDGE):
            if MID[n]:
                s.turn.append(None)
                s.err.append(0)
                s.size.append(0)
                continue
            y, c = add(x, i, 1), core(x)
            t = [a + b for a, b in zip(site[x], site[y])]
            sig, short = [], []
            for z in (x, y):
                sig.append(prod(fx(sum(map(abs, site[z])), T), s.d) + prod(fx(sconj[z], 8 * T), s.D, s.d))
                short.append(prod(mean_square[sum(1 for a, b in zip(z, c) if a != b)], fx(250, 998), s.d, s.d))
            h = prod(fx(WIDE[n], 4), s.D)
            ub = prod(fx(sum(1 for j in range(4) if j != i and x[j] != c[j]), 2), s.d, fx(250, 249))
            norm = sum(prod(a, fx(101, 100), b) for a, b in zip(sig, short))
            big = [prod(a, FINE + prod(fx(101, 100), b)) for a, b in zip(sig, short)]
            lin = prod(fx(sconj[x] + sconj[y], 8 * T), s.D, s.d) + norm + ceil(prod(sum(big), h, h), 8)
            lin += prod(fx(26, 100), h, prod(big[0], big[0]) + prod(big[1], big[1])) + ceil(prod(h, ub + h), 2)
            one = prod(fx(sum(map(abs, t)), T), s.d)
            tail = prod(ub, ub, fx(10, 79))
            rho = prod(one + lin, FINE + tail)
            e = lin + prod(rho, tail) + ceil(prod(rho, rho), 2) + ceil(prod(rho, rho, rho), 7)
            s.turn.append(t)
            s.err.append(e)
            s.size.append(one + e)


# ------------------------------------------------------------------ words of the block mean
def words():
    for z in product((-1, 0, 1), repeat=4):
        ax = [i for i in range(4) if z[i]]
        n = fact(len(ax))
        for p in permutations(ax):
            for q in permutations(ax):
                w = [(i, z[i]) for i in p] + [(0, 1)] * 3 + [(i, -z[i]) for i in reversed(q)]
                area = 0                                  # adjacent exchanges and three sheets needed to straighten the word
                line = [(i, s) for i, s in w]
                back = [i for i in q]
                for j in ax:
                    if j:
                        up = z[0] if z[0] and p.index(0) < p.index(j) else 0
                        dn = z[0] if z[0] and q.index(0) < q.index(j) else 0
                        area += abs(3 + dn - up)
                area += sum(1 for a, b in combinations([j for j in ax if j], 2) if (p.index(a) < p.index(b)) != (back.index(a) < back.index(b)))
                x, out = (0, 0, 0, 0), []
                for i, s in line:
                    x, e = go(x, i, s)
                    if out and out[-1] == (e, -s):
                        del out[-1]
                    else:
                        out.append((e, s))
                yield out, 576 // (n * n), area


# ------------------------------------------------------------------ symmetry, table
def table(path):
    with open(path, encoding="ascii") as f:
        return dict(line.rstrip("\n").split("|", 1) for line in f if not line.startswith("#"))


def closure(gens, n):
    one = tuple(range(1, n + 1))
    seen, todo = {one}, [one]
    while todo:
        g = todo.pop()
        for h in gens:
            k = tuple(h[a - 1] if a > 0 else -h[-a - 1] for a in g)
            if k not in seen:
                seen.add(k)
                todo.append(k)
    return seen


def action(points, move, flip, turn):
    """signed permutation of links, written as +-(position + 1)"""
    pos = {e: k for k, e in enumerate(points)}
    out = []
    for x, i in points:
        a, b = move(x), move(add(x, i, 1))
        j = turn(i)
        out.append(pos[a, j] + 1 if b == add(a, j, 1) else -(pos[b, j] + 1))
    return tuple(out)


def generators(points, window):
    def exchange(i, j):
        def f(x):
            y = list(x)
            y[i], y[j] = x[j], x[i]
            return tuple(y)
        return action(points, f, None, lambda a: {i: j, j: i}.get(a, a))
    g = [action(points, lambda x, j=j: add(x, j, -2 * x[j]), None, lambda a: a) for j in ((1, 2, 3) if window else (0, 1, 2, 3))]
    if window:
        g.append(action(points, lambda x: (3 - x[0],) + x[1:], None, lambda a: a))
        return g + [exchange(1, 2), exchange(2, 3)]
    return g + [exchange(0, 1), exchange(1, 2), exchange(2, 3)]


def fill(n, acts, values, rows=None, lefts=None):
    """matrix constant on signed orbits; the next value belongs to the first unfilled entry in reading order"""
    sym = rows is None
    rows = n if sym else rows
    lefts = acts if sym else lefts
    m = [[None] * n for _ in range(rows)]
    pairs = list(zip(lefts, acts))
    for i in range(rows):
        for j in range(i if sym else 0, n):
            if m[i][j] is None:
                got = {}
                bad = False
                for l, r in pairs:
                    a, b = l[i], r[j]
                    s = 1 if (a > 0) == (b > 0) else -1
                    a, b = abs(a) - 1, abs(b) - 1
                    if sym and a > b:
                        a, b = b, a
                    if got.setdefault((a, b), s) != s:
                        bad = True
                v = 0 if bad else next(values)
                for (a, b), s in got.items():
                    m[a][b] = s * v
                    if sym:
                        m[b][a] = s * v
    return m


SYM = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz+-"


def digits(text):
    for k in range(0, len(text), 3):
        a, b, c = (SYM.index(t) for t in text[k:k + 3])
        yield 4096 * a + 64 * b + c - 131072


def candidate(tab, name, acts):
    d = [int(t) for t in tab["scale " + name].split()]
    r = fill(M, acts, digits(tab[name]))
    return [[d[i] * d[j] * r[i][j] // 100000 for j in range(M)] for i in range(M)]


# ------------------------------------------------------------------ positivity
def root(v):
    a, b = 0, 1 << (v.bit_length() // 2 + 1)
    while b - a > 1:
        c = (a + b) // 2
        if c * c <= v:
            a = c
        else:
            b = c
    return a


def positive(entry, n, reserve):
    """entry(i) gives row i, columns 0..i, of a real symmetric matrix over U; true only if matrix - reserve >= 0"""
    scale = 1 << 22
    keep = reserve * scale
    rows, piv, off = [], [], [0] * n
    for i in range(n):
        given, a = entry(i), []
        for j in range(i):
            v = given[j] * scale - sum(map(mul, a, rows[j]))
            p = piv[j]
            t = (2 * v + p) // (2 * p)
            a.append(t)
            v = abs(v - t * p)
            off[i] += v
            off[j] += v
        v = given[i] * scale - 2 * keep - sum(map(mul, a, a))
        if v <= 0:
            return False
        rows.append(a)
        piv.append(root(v))
    return max(off) <= keep


# ------------------------------------------------------------------ quaternions
def qmul(p, q):
    a, b, c, d = p
    e, f, g, h = q
    return a * e - b * f - c * g - d * h, a * f + b * e + c * h - d * g, a * g - b * h + c * e + d * f, a * h + b * g - c * f + d * e


E3 = (0, 0, 0, 1)
UNITS = ((0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1))
# products of two velocities (colours x, y, z) with one insertion along e_3: before both, between, after both
AFTER = {(a, b): qmul(qmul(UNITS[a], UNITS[b]), E3) for a in range(3) for b in range(3)}
BETWEEN = {(a, b): qmul(qmul(UNITS[a], E3), UNITS[b]) for a in range(3) for b in range(3)}
BEFORE = {(a, b): qmul(E3, qmul(UNITS[a], UNITS[b])) for a in range(3) for b in range(3)}


class Proof:
    def __init__(s, path):
        s.tab = tab = table(path)
        s.link, conj = link_strips()
        s.site, sconj = site_strips()
        stokes(s.link, s.site)
        s.b = Bounds(conj, s.site, sconj)
        s.acts = sorted(closure(generators(EDGE, True), M))
        sure(len(s.acts) == 96, "window symmetries")
        s.words = [w for w in words()]
        sure(len(s.words) == 10473 and sum(w for _, w, _ in s.words) == 46656, "words")
        s.mean = [0] * M
        for w, c, _ in s.words:
            for e, t in w:
                s.mean[e] += t * c
        s.rows = [[t for t in s.mean]]
        for v in PTS:
            if v != core(v):
                r = [0] * M
                for i in range(4):
                    for x, t in ((v, 1), (add(v, i, -1), -1)):
                        if (x, i) in NR and not MID[NR[x, i]]:
                            r[NR[x, i]] = t
                s.rows.append(r)
        index = {}
        for k, r in enumerate(s.rows):
            index[tuple(r)] = k + 1
            index[tuple(-t for t in r)] = -(k + 1)
        s.left = []
        for g in s.acts:
            o = []
            for r in s.rows:
                im = [0] * M
                for t, a in zip(r, g):
                    im[abs(a) - 1] = t if a > 0 else -t
                o.append(index[tuple(im)])
            s.left.append(tuple(o))

        def nums(name):
            return [int(t) for t in tab[name].split()]
        s.y = fill(M, s.acts, iter(nums("multipliers")), len(s.rows), s.left)
        inner = [e for e in EDGE if not (e[1] == 0 and e[0][0] == 1) and e[0][0] < 2]
        full = closure(generators(inner, False), len(inner))
        sure(len(full) == 384, "block symmetries")
        a, b = inner.index(((0, 0, 0, 0), 0)), inner.index(((-1, 0, 0, 0), 0))
        half = sorted(g for g in full if g[a] == a + 1 and g[b] == b + 1)
        base = fill(len(inner), half, iter(nums("lending")))
        reps = {}
        for g in sorted(full):
            reps.setdefault((g[a], g[b]), g)
        sure(len(half) == 48 and len(reps) == 8, "eight windows")
        n = len(inner)
        lend = [[8 * t for t in r] for r in base]
        for g in reps.values():
            for i in range(n):
                for j in range(n):
                    p, q = g[i], g[j]
                    lend[abs(p) - 1][abs(q) - 1] -= base[i][j] if (p > 0) == (q > 0) else -base[i][j]
        total = [[0] * n for _ in range(n)]
        for g in reps.values():
            for i in range(n):
                for j in range(n):
                    p, q = g[i], g[j]
                    total[abs(p) - 1][abs(q) - 1] += lend[i][j] if (p > 0) == (q > 0) else -lend[i][j]
        sure(not any(map(any, total)), "lending sums to zero")
        s.q = [[0] * M for _ in range(M)]
        for flip in (0, 1):
            where = []
            for x, i in inner:
                if flip:
                    y = (3 - x[0],) + x[1:]
                    where.append((NR[(add(y, 0, -1) if i == 0 else y), i], -1 if i == 0 else 1))
                else:
                    where.append((NR[x, i], 1))
            for i, (p, u) in enumerate(where):
                for j, (q, v) in enumerate(where):
                    s.q[p][q] += u * v * lend[i][j]
        s.g = [[0] * M for _ in range(M)]
        for k in range(1, len(s.rows)):
            nz = [(i, t) for i, t in enumerate(s.rows[k]) if t]
            for i, t in nz:
                s.g[i] = [u + t * v for u, v in zip(s.g[i], s.y[k])]
        # shares by distance class
        sq = sorted({s.kind(x, (i, j)) for x, i, j in FACE})
        ln = sorted({s.kind(x, (i,)) for x, i in EDGE})
        s.fs, s.ls = dict(zip(sq, nums("squares"))), dict(zip(ln, nums("links")))
        s.partition()

        def by(name):
            v = dict(zip(ln, nums(name)))
            sure(min(v.values()) > 0, name)
            return [v[s.kind(x, (i,))] for x, i in EDGE]
        s.v, s.w, s.z = by("amplitudes"), by("edges"), by("lends")
        s.root, s.u = nums("mean amplitude")[0], nums("curls")
        s.r1, s.r2 = nums("reference")
        sure(len(s.u) == 15 and min(s.u) > 0 and s.root > 0 and s.r1 > 0 and s.r2 > 0, "positive parameters")    # free t > 0 in 2|x||y| <= t|x|^2 + |y|^2/t; found missing by the reader of 31 December
        sure(100 * s.r1 > s.r2, "reference share")
        s.f1, s.f2 = 2 * A0 * A0 * (s.r2 - s.r1) - s.r2, 2 * A0 * A0 * s.r2        # 1 - r - angle^2 / 2
        s.classes, seen = [], set()
        fs = {frozenset(e for e, _, _, _ in l): k for k, l in enumerate(LOOP)}
        for k in range(F):
            if k in seen:
                continue
            im = {}
            for g in s.acts:
                im.setdefault(fs[frozenset(abs(g[e]) - 1 for e, _, _, _ in LOOP[k])], []).append(g)
            seen.update(im)
            s.classes.append((k, im))
        sure(len(s.classes) == 15, "classes")
        en, ed = 1057 * 10201, 540000 * A0 * A0                       # e = (1057 / 54) D^2 with D = 101 / (100 A0)
        qn, qd = 2 * en, 2 * ed - 3 * en                              # q = 2 e / (2 - 3 e)
        kd = 2 * ed * qd * qd
        kn = kd - 4 * en * qd * qd - 4 * en * qn * qd - ed * qn * qn  # 1 - 2 e - 2 e q - q^2 / 2, over kd
        s.mu = fx((540000 * A0 * A0 + 99 * 10100 * A0 + 24 * 10201) * kd, 10 ** 4 * A0 ** 3 * kn)

    @staticmethod
    def kind(x, axes):
        c = [2 * t + (1 if i in axes else 0) for i, t in enumerate(x)]
        return abs(c[0] - 3), tuple(sorted(map(abs, c[1:])))

    def partition(s):
        for share, k, total in ((s.fs, 2, 10 ** 6), (s.ls, 1, 0)):
            for axes in combinations(range(4), k):
                for x in product((-1, 0, 1), repeat=4):
                    if any(x[i] > 0 for i in axes):
                        continue
                    tot = 0
                    for m in range(4):                    # the block is the left or the right member of the window along axis m
                        order = [m] + [i for i in range(4) if i != m]
                        for shift in (0, 3):
                            z = tuple(x[i] + (shift if i == m else 0) for i in order)
                            tot += share[s.kind(z, tuple(order.index(i) for i in axes))]
                    sure(tot == total if k == 2 else tot >= total, "partition")
            for c, t in share.items():
                sure(c[0] or (t == total if k == 2 else t >= 0), "face links")
                sure(k == 1 or t >= 0, "signs")

    # ---------------- first-order forms for one infinitesimal curvature along e_3 on face k
    def form(s, k):
        """a[i][j]: half the coefficient of x_i y_j, over U"""
        h = [r[k] for r in s.link]                        # over T
        a = [{} for _ in range(M)]

        def put(i, j, v):
            a[i][j] = a[i].get(j, 0) + v
        for f, loop in enumerate(LOOP):
            w = s.fs[s.kind(FACE[f][0], FACE[f][1:])]
            if not w or not any(h[e] for e, _, _, _ in loop):
                continue
            for cut in range(4):                          # word starts at link number cut; carry everything to the opposite corner
                o = loop[(cut + 1) % 4][3]
                th = []                                   # rotation angle (half of it, over 2T) of each velocity
                for n in range(4):
                    e, d, p, q = loop[(cut + n) % 4]
                    src, dst = (p, q) if d > 0 else (q, p)
                    if n in (1, 2):
                        th.append(-h[e] if o == dst else h[e])
                    else:
                        m, md, mp, mq = loop[(cut + (1 if n == 0 else 2)) % 4]
                        meet = mp if n == 0 else mq
                        first = -h[e] if meet == dst else h[e]
                        th.append(first + 2 * (-h[m] if md * (1 if n == 0 else -1) > 0 else h[m]))
                for n in range(4):
                    for m in range(4):
                        if n != m and th[n] != th[m]:
                            e, d = loop[(cut + n) % 4][:2]
                            g, c = loop[(cut + m) % 4][:2]
                            put(e, g, w * d * c * (th[n] - th[m]))
        out = [[0] * M for _ in range(M)]
        den = 4 * T * 10 ** 6 * s.f2
        for i in range(M):
            for j, v in a[i].items():
                out[i][j] = (2 * v * s.f1 * U + den) // (2 * den)
        loop, w = LOOP[k], s.fs[s.kind(FACE[k][0], FACE[k][1:])]
        for cut in range(4):                              # (1/4) sum over cuts of 2 sum_{i<j} (v_i x v_j)_3
            for n, m in combinations(range(4), 2):
                (e, d), (g, c) = loop[(cut + n) % 4][:2], loop[(cut + m) % 4][:2]
                t = d * c * w * (U // (4 * 10 ** 6))
                out[e][g] += t
                out[g][e] -= t
        e0 = [0] * M
        for word, c, _ in s.words:
            run, tot = 0, sum(t * h[e] for e, t in word)
            if any(h[e] for e, _ in word):
                for e, t in word:
                    p = t * h[e]
                    e0[e] += c * t * (run - (tot - run - p))
                    run += p
        y0 = s.y[0]
        big, small = T * 46656 * 10 ** 6, T * 10 ** 6
        turn = [0 if r is None else r[k] for r in s.b.turn]
        for i in range(M):
            ei, yi, ti, row = e0[i], y0[i], turn[i], out[i]
            if ei or yi:
                for j in range(M):
                    row[j] += (2 * (ei * y0[j] - yi * e0[j]) * U + big) // (2 * big)
            if ti:
                gi, qi = s.g[i], s.q[i]
                for j in range(M):
                    row[j] += (2 * ti * (gi[j] + qi[j]) * U + small) // (2 * small)
        for j in range(M):
            tj = turn[j]
            if tj:
                gj, qj = s.g[j], s.q[j]
                for i in range(M):
                    out[i][j] -= (2 * tj * (gj[i] + qj[i]) * U + small) // (2 * small)
        return out

    def insertion(s, k):
        """symmetric 3M x 3M coefficient tables of the output components 0, 1, 3 for the insertion along e_3, times mu * angle, over U"""
        h = [r[k] for r in s.link]
        left, mid, right, diag = {}, {}, {}, {}
        for word, c, _ in s.words:
            if not any(h[e] for e, _ in word):
                continue
            n = len(word)
            ins = [0] * (n + 1)                           # over 2T
            for p, (e, t) in enumerate(word):
                ins[p] += t * h[e]
                ins[p + 1] += t * h[e]
            tot = sum(ins)
            low = [0]
            for v in ins:
                low.append(low[-1] + v)
            for p, (e, t) in enumerate(word):
                diag[e] = diag.get(e, 0) + c * tot
                for q in range(p + 1, n):
                    g, u = word[q]
                    x = t * u * c
                    b, z = low[p + 1], tot - low[q + 1]
                    right[e, g] = right.get((e, g), 0) + x * b
                    left[e, g] = left.get((e, g), 0) + x * z
                    mid[e, g] = mid.get((e, g), 0) + x * (tot - b - z)
        num, den = s.mu * U, FINE * A0 * 2 * T * 46656
        comp = {0: {}, 1: {}, 3: {}}

        def put(o, i, a, j, b, v):
            """coefficient v of a_i^a a_j^b in component o, stored symmetrically with half weight"""
            t = comp[o]
            t[i, a, j, b] = t.get((i, a, j, b), 0) + v
            t[j, b, i, a] = t.get((j, b, i, a), 0) + v
        for (e, g), v in left.items():
            for (a, b), x in AFTER.items():
                for o in comp:
                    if x[o]:
                        put(o, e, a, g, b, 2 * v * x[o])
        for (e, g), v in mid.items():
            for (a, b), x in BETWEEN.items():
                for o in comp:
                    if x[o]:
                        put(o, e, a, g, b, 2 * v * x[o])
        for (e, g), v in right.items():
            for (a, b), x in BEFORE.items():
                for o in comp:
                    if x[o]:
                        put(o, e, a, g, b, 2 * v * x[o])
        for e, v in diag.items():
            for a in range(3):
                put(3, e, a, e, a, -v)
        shift = sum(m * t for m, t in zip(s.mean, h))
        for t in comp.values():
            for key in t:
                t[key] = (t[key] * num + den) // (2 * den)
        d2 = FINE * A0 * T * 46656 * 46656
        for (e, g), v in s.gram.items():
            for a in range(3):
                x = (2 * v * shift * s.mu * U + d2) // (2 * d2)
                comp[3][e, a, g, a] = comp[3].get((e, a, g, a), 0) + x
        return comp

    def pair_ok(s, cand, comp):
        """the two spin sectors: colours (z, y) carry one spin, colour x the other"""
        for sign in (1, -1):
            order = [(e, a) for a in (0, 1, 2) for e in range(M - 1, -1, -1)]           # x first, reversed links

            def spin(a):
                return -sign if a == 0 else sign
            rows = []
            for n, (e, a) in enumerate(order):
                r = [0] * (n + 1)
                ce, h3, h1, h0 = cand[e], comp[3], comp[1], comp[0]
                for m in range(n + 1):
                    g, b = order[m]
                    if a == b:
                        r[m] = ce[g] - spin(a) * h3.get((e, a, g, b), 0)
                    elif spin(a) != spin(b):
                        r[m] = -h1.get((e, a, g, b), 0) - (h0.get((e, a, g, b), 0) if a > b else -h0.get((e, a, g, b), 0))
                    else:
                        sure(not h3.get((e, a, g, b), 0), "colour structure")
                rows.append(r)
            if not positive(rows.__getitem__, 3 * M, 9000):
                return False
        return True

    def hermitian_ok(s, cand, form, reserve):
        """[[S, A], [-A, S]] >= 0 with links in reverse order"""
        idx = [(0, e) for e in range(M - 1, -1, -1)] + [(1, e) for e in range(M - 1, -1, -1)]

        def row(n):
            p, e = idx[n]
            c, f = cand[e], form[e]
            first = [c[g] if p == 0 else -f[g] for _, g in idx[:min(n + 1, M)]]
            return first if n < M else first + [c[g] for _, g in idx[M:n + 1]]
        return positive(row, 2 * M, reserve)

    # ---------------- all remaining charges
    def rest(s):
        b, v = s.b, s.v
        big = [[0] * M for _ in range(M)]                 # over FINE, upper bounds up to one unit per term
        dia = [0] * M

        def rank(c, row):
            nz = [(i, t) for i, t in enumerate(row) if t]
            for i, t in nz:
                x, r = c * t, big[i]
                for j, u in nz:
                    r[j] += x * u
        cls = {}
        for n, (_, im) in enumerate(s.classes):
            for k in im:
                cls[k] = n
        dd, d2, DD = prod(b.d, b.D), prod(b.d, b.d), prod(b.D, b.D)
        for k, loop in enumerate(LOOP):
            w = s.fs[s.kind(FACE[k][0], FACE[k][1:])]
            u, tot = s.u[cls[k]], 0
            ids = [l[0] for l in loop]
            wd = [WIDE[e] for e in ids]
            row = [0] * M
            for n in range(4):
                e, p, q = ids[n], wd[(n + 1) % 4], wd[(n - 1) % 4]
                c = ceil((2 * wd[n] * wd[n] + (wd[n] + 2 * p) * (wd[n] + 2 * p) + (wd[n] + 2 * q) * (wd[n] + 2 * q)) * DD, 128)
                c += ceil(b.link[ids[(n + 1) % 4]] + b.link[ids[(n - 1) % 4]], 2)
                c = ceil(c * s.f1 * w, s.f2 * 10 ** 6)
                tot += ceil(c * v[e], u)
                dia[e] += ceil(c * u, v[e])
                row[e] = loop[n][1]
            rank(tot, row)
            mid = FACE[k][1] == 0 and FACE[k][0][0] == 1
            g = wd[0] + wd[2] if mid else 0
            dist = [min(abs(l[3][0] - 1), abs(l[3][0] - 2)) + sum(map(abs, l[3][1:])) for l in loop]      # corner after link n
            near_ = dist.index(min(dist))
            sides = [2 * (wd[(near_ + 1) % 4] + wd[(near_ + 2) % 4]), 2 * (wd[(near_ + 3) % 4] + wd[near_])]
            for n in range(4):
                e, f = ids[n], ids[(n + 1) % 4]
                own = 2 * (wd[n] + wd[(n + 1) % 4])
                far = own if mid or n not in (near_, (near_ + 2) % 4) else min(sides)
                c = ceil(w * (ceil(dd * (own + far + g), 8) + d2), 10 ** 6)
                dia[e] += ceil(c * v[f], 2 * v[e])
                dia[f] += ceil(c * v[e], 2 * v[f])
                o = ids[(n + 2) % 4]
                dia[e] += ceil(ceil(w * d2, 10 ** 6) * v[o], v[e])
        square, taylor, quart, third, scal, shift = {}, [0] * M, [0] * M, [0] * M, [0] * M, {}
        for word, c, area in s.words:
            dp = sum(WIDE[e] for e, _ in word)
            va, ep = sum(v[e] for e, _ in word), sum(b.link[e] for e, _ in word)
            for p, (e, t) in enumerate(word):
                taylor[e] += c * dp * dp
                quart[e] += c * dp * dp * va
                third[e] += c * ep * va
                scal[e] += c * min(400 * area, 101 * dp)
                for q, (g, z) in enumerate(word):
                    if q != p:
                        shift[e, g] = shift.get((e, g), 0) + c * t * z * (1 if q < p else -1)
        sure(sum(c * area * area for _, c, area in s.words) == 2556288, "areas")
        sure(81 * sum(c * sum(WIDE[e] for e, _ in w) * sum(WIDE[e] for e, _ in w) for w, c, _ in s.words) == 2942 * 32 * 46656, "deviations")
        for e in range(M):
            dia[e] += ceil(ceil(s.mu * DD, FINE) * quart[e], 32 * 46656 * v[e]) + ceil(ceil(s.mu * third[e], FINE), 46656 * v[e])
        loose = ceil(sum(abs(m) * t for m, t in zip(s.mean, b.link)), 46656)
        wide = prod(s.mu, ceil(2942 * DD, 81) + loose)
        for (e, g), c in s.gram.items():
            big[e][g] += ceil(wide * c, 46656)
        v0 = FINE - ceil(2556288 * d2, 2 * 46656)
        tot, extra = 0, [0] * M
        for (e, g), c in shift.items():
            extra[e] += abs(c) * b.link[g]
        for e in range(M):
            c = ceil(taylor[e] * DD, 32 * 46656) + ceil(extra[e], 46656) + ceil(ceil(20 * d2 * scal[e], 3 * 400 * 46656) * FINE, v0)
            tot += c * v[e]
            dia[e] += ceil(c * s.root, v[e])
        tot = ceil(tot, s.root)
        y0 = s.y[0]
        for i in range(M):
            if y0[i]:
                x, r = tot * y0[i], big[i]
                for j in range(M):
                    r[j] += ceil(x * y0[j], 10 ** 12)
        k2 = 113 * 113 * 24 * s.r1 * s.r2
        back = ceil(k2 * FINE, (100 * s.r1 - s.r2) * s.r2 * A0 * A0 * 10 ** 4)
        s.back = back
        rows = []
        for e, (x, i) in enumerate(EDGE):
            if MID[e]:
                dia[e] += ceil(FINE * (A0 + 2) * sum(1 for t in x[1:] if t), A0 * A0)      # delta + 2 delta^2 for each square across two faces
                continue
            dia[e] += ceil(back, 8) + ceil(b.err[e] * (s.w[e] + s.z[e]), v[e])
            dia[e] += ceil(ceil(b.size[e] * sum(abs(c) * t * z for c, t, z in zip(s.q[e], b.size, v)), FINE), v[e] * 10 ** 6)
            rows.append((ceil(b.err[e] * v[e], s.w[e]), s.g[e]))
            rows.append((ceil(b.err[e] * v[e], s.z[e]), s.q[e]))
        cols = list(zip(*[r for _, r in rows]))
        cs = [c for c, _ in rows]
        for i in range(M):
            x = list(map(mul, cs, cols[i]))
            r = big[i]
            for j in range(i, M):
                t = ceil(sum(map(mul, x, cols[j])), 10 ** 12)
                r[j] += t
                if j > i:
                    big[j][i] += t
        return big, dia

    def run(s, spare):
        s.gram = {}
        for word, c, _ in s.words:
            for e, t in word:
                for g, u in word:
                    s.gram[e, g] = s.gram.get((e, g), 0) + t * u * c
        loss = [[0] * M for _ in range(M)]                # over A0 * U
        for n, (k, im) in enumerate(s.classes):
            stab = im[k]
            c1 = candidate(s.tab, "plaquette %d" % n, stab)
            sure(s.hermitian_ok(c1, s.form(k), 150000), "plaquette candidate %d" % n)
            c2 = candidate(s.tab, "pair %d" % n, stab)
            sure(s.pair_ok(c2, s.insertion(k)), "pair candidate %d" % n)
            both = [[a + A0 * b for a, b in zip(p, q)] for p, q in zip(c1, c2)]
            for g in (sorted(v)[0] for v in im.values()):
                to, sg = [abs(a) - 1 for a in g], [1 if a > 0 else -1 for a in g]
                for i in range(M):
                    r = loss[to[i]]
                    for j, t, x in zip(to, sg, both[i]):
                        r[j] += x if t == sg[i] else -x
            print("class %d: %d faces, both candidates hold" % (n, len(im)), flush=True)
        c3 = candidate(s.tab, "multiplier", s.acts)
        pf = [[0] * M for _ in range(M)]
        for word, c, _ in s.words:
            for (e, t), (g, u) in combinations(word, 2):
                pf[e][g] += c * t * u
                pf[g][e] -= c * t * u
        den = 46656 * FINE
        pf = [[(2 * t * s.mu * U + den) // (2 * den) for t in r] for r in pf]
        sure(s.hermitian_ok(c3, pf, 150000), "multiplier candidate")
        big, dia = s.rest()
        g = [[0] * M for _ in range(M)]
        for k, loop in enumerate(LOOP):
            w = s.fs[s.kind(FACE[k][0], FACE[k][1:])]
            for e, d, _, _ in loop:
                for f, c, _, _ in loop:
                    g[e][f] += d * c * w
        rows = []
        for i in range(M):
            r = []
            for j in range(M):
                t = (g[i][j] * s.f1 * U) // (s.f2 * 10 ** 6) + (s.q[i][j] + s.g[i][j] + s.g[j][i]) * (U // 10 ** 6)
                t += (s.mean[i] * s.y[0][j] + s.mean[j] * s.y[0][i]) * U // (46656 * 10 ** 6)
                t -= ceil(loss[i][j], A0) + c3[i][j] + ceil(big[i][j] * U, FINE)
                r.append(t)
            r[i] -= ceil(dia[i] * U, FINE) + s.ls[s.kind(EDGE[i][0], EDGE[i][1:])] * (U // 10 ** 6) + spare
            rows.append(r)
        sure(positive(lambda n: [rows[M - 1 - n][M - 1 - m] for m in range(n + 1)], M, 2000000), "window")


def run(path):
    p = Proof(path)
    print("strips reproduce the linear gauge maps exactly; allowances: links at most %d, block rows at most %d (over 10^18)" % (max(p.b.link), max(p.b.err)))
    p.run(U // 1000)
    print("window positive with 1/1000 to spare on every link")
    print("ACCEPTED angle 1/%d, reference share %d/%d, return charge at most %d over 10^18, two-face charge %d/%d" % (A0, p.r1, p.r2, p.back, A0 + 2, A0 * A0))


if __name__ == "__main__":
    run(sys.argv[1])
