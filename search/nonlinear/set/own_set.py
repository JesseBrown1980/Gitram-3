#!/usr/bin/env python3
"""Second program for DRAFT-3: does the set cut out by single links and by squares hold eight standard deviations?  It shares no code with check_set.py.

Numbers are integers over FINE, rounded up; the block operator is inverted without fractions; a norm is a number t for which t - m = L L^T + remainder is tested;
the windows around a block are found from the window links; the squares are found from their links.  The geometry is the one of own139.py.
usage: python3 -I -B own_set.py CONSTANTS ANGLE ROOM BACKGROUND LINK SQUARE FI FC BETA      (CONSTANTS from own_kappa.py; ANGLE, BACKGROUND, LINK, SQUARE as 1/n; ROOM over 1000; floors over 10^4)"""
from itertools import permutations, product
from math import isqrt
import sys

FILE = sys.argv[1]
ANG, ROOM, BG, LINK, SQUARE, FI, FC, BETA = [int(t) for t in sys.argv[2:]]
FINE = 10 ** 15
WHOLE = 46656                                    # 81 * 24^2: one displaced position, two orders


def sure(ok, text):
    if not ok:
        raise ValueError(text)


def cdiv(a, b):
    return -(-a // b)


def fixed(p, q):
    """p/q over FINE, rounded up"""
    return cdiv(p * FINE, q)


def times(*v):
    """product of nonnegative numbers over FINE, rounded up"""
    o = FINE
    for t in v:
        o = cdiv(o * t, FINE)
    return o


def share(a, b):
    """a/b for a nonnegative number and a lower bound b > 0, over FINE, rounded up"""
    sure(b > 0, "divisor")
    return cdiv(a * FINE, b)


def root(a):
    return isqrt(a * FINE) + 1


def text(a, k):
    unit = FINE
    for _ in range(k):
        unit //= 10
    v = cdiv(a, unit)
    ten = FINE // unit
    return "%d.%s" % (v // ten, str(v % ten).zfill(k))


# paths, first walked, then reduced
def walk(steps):
    x, out = [0, 0, 0, 0], []
    for a, s in steps:
        if s > 0:
            out.append((tuple(x), a, 1))
            x[a] += 1
        else:
            x[a] -= 1
            out.append((tuple(x), a, -1))
    sure(x == [3, 0, 0, 0], "end")
    return out


def reduce_word(w):
    k = 0
    while k + 1 < len(w):
        if w[k][:2] == w[k + 1][:2] and w[k][2] + w[k + 1][2] == 0:
            w = w[:k] + w[k + 2:]
            k = max(k - 1, 0)
        else:
            k += 1
    return w


H = (-1, 0, 1)
visits, load = {}, {}
total = first = second = areas = halves = number = 0


def drift(x, a):
    """four times the deviation of a link from the middle of the window"""
    return (0 if a == 0 else abs(2 * x[0] - 3)) + sum(2 * abs(x[j]) for j in (1, 2, 3) if j != a)


for z in product(H, repeat=4):
    used = [a for a in range(4) if z[a]]
    ways = list(permutations(used))
    c = (24 // len(ways)) * (24 // len(ways))
    for go in ways:
        for back in ways:
            w = reduce_word(walk([(a, z[a]) for a in go] + [(0, 1), (0, 1), (0, 1)] + [(a, -z[a]) for a in back[::-1]]))
            here = [i for i, (x, a, _) in enumerate(w) if a == 0 and x[0] == 1]
            sure(len(here) == 1 and w[here[0]][2] == 1, "one passage of the face, forwards")
            sure(len({t[:2] for t in w}) == len(w), "a link twice")
            total += c
            number += 1
            first += c * len(w)
            second += c * len(w) * len(w)
            t = 2 * sum(drift(x, a) for x, a, _ in w[here[0] + 1:]) + drift(*w[here[0]][:2])            # the half behind the face, over 8
            halves += c * t * t
            for x, a, _ in w:
                visits[x, a] = visits.get((x, a), 0) + c
                load[x, a] = load.get((x, a), 0) + c * len(w)
sure(total == WHOLE and halves * 54 == 1057 * 64 * WHOLE, "weights and the half word")
print("paths", number, "mean length %d/%d" % (first, WHOLE), "mean square %d/%d" % (second, WHOLE))

# squares that contain a crossing link, found from the links
cross = {((1,) + t, 0) for t in product(H, repeat=3)}
found = set()
for x, _ in cross:
    for j in (1, 2, 3):
        for s in (0, -1):
            y = list(x)
            y[j] += s
            found.add((tuple(y), j))
one = two = tops = sides = both = 0
for y, j in found:
    up = list(y)
    up[j] += 1
    side = list(y)
    side[0] += 1
    a, b = (y, 0), (tuple(up), 0)
    if a in cross and b in cross:
        two += 1
        tops += drift(*a) + drift(*b)
        both += drift(*a) * drift(*b)
        sides += drift(y, j) + drift(tuple(side), j)
    else:
        one += 1
sure((one, two, tops, sides, both) == (54, 54, 4 * 99, 4 * 99, 16 * 48), "squares at a face")

# the links of one block and what its eight faces do to them
sites = [v for v in product(H, repeat=4) if any(v)]
place = {v: i for i, v in enumerate(sites)}
links = [(v, a) for v in product(H, repeat=4) for a in range(4) if v[a] < 1]
number_of = {l: i for i, l in enumerate(links)}
seen = [0] * 216
heavy = [0] * 216
face_rows = [[0] * 216 for _ in range(8)]
for (x, a), v in visits.items():
    if a == 0 and x[0] == 1:
        continue
    for mu in range(4):
        order = [mu if k == 0 else (0 if k == mu else k) for k in range(4)]
        y = [x[order[k]] for k in range(4)]
        far_side = x[0] > 1
        if far_side:
            y[mu] -= 3
        i = number_of[tuple(y), order[a]]
        seen[i] += v
        heavy[i] += load[x, a]
        face_rows[2 * mu + far_side][i] += load[x, a]
seen_c = max(visits[l] for l in cross)
heavy_c = max(load[l] for l in cross)
size = [sum(map(abs, v)) for v in sites]


def ends(l):
    v, a = l
    w = list(v)
    w[a] += 1
    return v, tuple(w)


reach = [max(sum(map(abs, p)) for p in ends(l)) for l in links]
tips = [[place[p] for p in ends(l) if any(p)] for l in links]
slope = []
for l in links:
    r = [0] * 80
    v, w = ends(l)
    if any(v):
        r[place[v]] += 1
    if any(w):
        r[place[w]] -= 1
    slope.append(r)


def bareiss(a, b):
    """x and det with a x = det b, all integers"""
    n = len(a)
    m = [list(r) + list(s) for r, s in zip(a, b)]
    last = 1
    for k in range(n):
        sure(m[k][k] > 0, "leading minor")
        for i in range(n):
            if i != k:
                f = m[i][k]
                m[i] = [(m[k][k] * s - f * t) // last for s, t in zip(m[i], m[k])]
        last = m[k][k]
    for i in range(n):
        sure(m[i][i] == last, "diagonal")
    return [r[n:] for r in m], last


normal = [[sum(r[i] * r[j] for r in slope) for j in range(80)] for i in range(80)]
sol, det = bareiss(normal, [[r[i] for r in slope] for i in range(80)])
K = [[fixed(abs(t), det) for t in r] for r in sol]


def psd(t, m, unit):
    """t - m >= 0 for a symmetric matrix m over unit: t - m = L L^T + remainder, and the rows of the remainder stay below a reserve"""
    n = len(m)
    spare = max(unit // 10 ** 6, 1)
    a = [[(t - spare if i == j else 0) - m[i][j] for j in range(n)] for i in range(n)]
    low = []
    for i in range(n):
        r = []
        for j in range(i):
            r.append((a[i][j] * unit - sum(x * y for x, y in zip(r, low[j]))) // low[j][j])
        v = a[i][i] * unit - sum(x * x for x in r)
        if v <= 0:
            return False
        r.append(isqrt(v))
        low.append(r)
    for i in range(n):
        row = 0
        for j in range(n):
            k = min(i, j) + 1
            row += abs(a[i][j] * unit - sum(x * y for x, y in zip(low[i][:k], low[j][:k])))
        if row > spare * unit:
            return False
    return True


def least(m, unit, digits=4):
    """a number t, over unit, with t >= every eigenvalue of m, close to the best one"""
    lo, hi = 0, max(sum(abs(x) for x in r) for r in m) + unit
    for _ in range(14):
        mid = (lo + hi) // 2
        if psd(mid, m, unit):
            hi = mid
        else:
            lo = mid
    return hi


def square(m):
    """m m^T over FINE, rounded up"""
    return [[cdiv(sum(x * y for x, y in zip(r, s)), FINE) for s in m] for r in m]


# numbers at the angle of the table and at the angle of the background
sure(BG > ANG >= 36, "angles")
delta, big, low_angle, step = fixed(1, ANG), fixed(101, 100 * ANG), fixed(1, BG), fixed(101, 100 * BG)


def pairing(n):
    """2 e + 2 e q + q^2 / 2 and the bound of the multiplier for angles up to 1/n"""
    e = fixed(1057 * 10201, 540000 * n * n)
    q = share(2 * e, 2 * (FINE - e) - e)
    lam = 2 * e + times(2 * e, q) + cdiv(times(q, q), 2)
    t, D = fixed(1, n), fixed(101, 100 * n)
    return e, lam, share(54 * t + 99 * times(t, D) + 24 * times(t, D, D), FINE - lam)


def low(a, k):
    """decimal text of a lower bound or a limit, rounded down"""
    unit = FINE
    for _ in range(k):
        unit //= 10
    v = a // unit
    ten = FINE // unit
    return "%d.%s" % (v // ten, str(v % ten).zfill(k))


far_e, _, sharp = pairing(ANG)
_, lam, mu = pairing(BG)
allowed = ROOM * (sharp - 1000) // 1000
mean1, mean2 = fixed(first, WHOLE), fixed(second, WHOLE)
r_link, r_square = fixed(1, LINK), fixed(1, SQUARE)
X = 2 * r_link
for _ in range(200):                                                                          # a cap that the lift does not reach, found from above and then tested
    X = r_link + share(times(mean2, r_link, r_link), 2 * (FINE - lam - times(mean1, X))) + 1000
alpha = FINE - lam - times(mean1, X)
Y = share(times(mean2, r_link, r_link), 2 * alpha)
sure(alpha > 0 and r_link + Y < X, "lift")

# the four links of a square are looked up; a square at a face has two crossing links, and the shift of these two moves it a little
shift4 = 0
for y, j in found:
    up, side = list(y), list(y)
    up[j] += 1
    side[0] += 1
    if (y, 0) in cross and (tuple(up), 0) in cross:
        shift4 = max(shift4, drift(y, 0) + drift(tuple(up), 0) + 2 * min(drift(y, j), drift(tuple(side), j)))
small = times(fixed(shift4, 4), step, Y)
bend = 2 * times(X, X)
face_angle, corner_angle = low_angle + r_square + bend + small, low_angle + r_square + bend + 4 * Y
sure(ANG * max(face_angle, corner_angle) <= FINE - ANG, "angles below the table")
turned4 = 4 * times(low_angle, X)
face_move, corner_move = r_square + bend + turned4 + small, r_square + bend + turned4 + 4 * Y
own = times(low_angle, X)                                                                     # J(a) on a square of the background
mu_far = share(54 * corner_angle + times(face_angle, 198 * step + 216 * X), alpha)
dmu = share(54 * (corner_move + own) + 198 * times(face_move, step) + 216 * times(face_angle, X) + times(mu, mean1, X), alpha)
sure(mu_far <= allowed, "multiplier")
print("cap", text(X, 6), "angles", text(face_angle, 6), text(corner_angle, 6), "multiplier", text(mu_far, 6), "allowed", low(allowed, 6), "change", text(dmu, 6))

# the generator that leads back to the slice, as in own139.py
near_one = [fixed(250 * (r - 1), 498 * ANG) for r in reach]
turn = [2 * share(fixed(250 * (2 * r - 1) + 249, 249), isqrt(3998 * FINE * (FINE // 1000))) + FINE for r in reach]
again = [[0] * 80 for _ in range(80)]
plain = [[0] * 80 for _ in range(80)]
for i in range(80):
    for l in range(216):
        for p in tips[l]:
            again[i][p] += times(K[i][l], near_one[l])
            plain[i][p] += K[i][l]
start = [[times(K[i][l], turn[l]) for l in range(216)] for i in range(80)]
rows = max(sum(r) for r in again)
sure(rows < FINE, "row sums")
omega, term, power = [r[:] for r in start], start, FINE
for _ in range(24):
    columns = list(zip(*term))
    term = [[cdiv(sum(x * y for x, y in zip(r, c)), FINE) for c in columns] for r in again]
    omega = [[x + y for x, y in zip(r, s)] for r, s in zip(omega, term)]
    power = times(power, rows)
tail = share(times(power, max(max(r) for r in start), rows), FINE - rows) + 1
omega = [[x + tail for x in r] for r in omega]
pair = [[sum(omega[p][k] for p in t) for k in range(216)] for t in tips]
drag_matrix = [[times(near_one[l], t) for t in pair[l]] for l in range(216)]
slide = max(turn) + root(least(square(drag_matrix), FINE))

# losses
grow = FINE + times(X, X)
steep = [times(6 * (face_move + own) + times(mu, fixed(h, WHOLE), X) + times(dmu, fixed(s, WHOLE)), grow) for s, h in zip(seen, heavy)]
steep_c = times(6 * (corner_move + own) + times(mu, fixed(heavy_c, WHOLE), X) + times(dmu, fixed(seen_c, WHOLE)), grow)
left = [[times(2 * steep[l], X, pair[l][k]) for k in range(216)] for l in range(216)]
weight = [times(3 * steep[l], X, X) for l in range(216)]
scaled = [[cdiv(weight[l] * pair[l][k], FINE) for l in range(216)] for k in range(216)]
flipped = [[pair[l][k] for l in range(216)] for k in range(216)]
loss = [[cdiv(left[i][k] + left[k][i], 2) + cdiv(sum(x * y for x, y in zip(flipped[i], scaled[k])), FINE) for k in range(216)] for i in range(216)]
for i in range(216):
    loss[i][i] += cdiv(7 * times(X, steep[i]), 10)
    for k in range(i):
        loss[i][k] = loss[k][i] = max(loss[i][k], loss[k][i])
lost = least(loss, FINE)
at_faces = [[times(t, root(size[i] * FINE)) for t in r] for i, r in enumerate(omega)]
om_c = root(least(square(at_faces), FINE))
faces8 = [[fixed(t, WHOLE) for t in r] for r in face_rows]
n_in = root(2 * least(square(faces8), FINE))
n_c2 = sum(times(fixed(load[l], WHOLE), fixed(load[l], WHOLE)) for l in cross)
push = share(times(root(27 * FINE), X), alpha)
p_in, p_c = times(push, n_in), times(push, root(n_c2))
print("change of slice", text(slide, 4), "X; generator at the faces", text(om_c, 4), "X; gradient", text(max(steep), 6), text(steep_c, 6), "; second-order losses", text(lost, 6))

# the density
speed = X + cdiv(81 * X, 20)
once = [[again[i][p] + times(fixed(101, 100), speed, plain[i][p]) for p in range(80)] for i in range(80)]
test = [FINE] * 80
for _ in range(40):
    new = [sum(x * y for x, y in zip(r, test)) for r in once]
    test = [t * FINE // max(new) + 10 ** 6 for t in new]
contraction = max(cdiv(sum(x * y for x, y in zip(r, test)), t) for r, t in zip(once, test))      # a positive test vector bounds the spectral radius
sure(contraction < FINE, "injective")
signed = [[t * FINE // det for t in r] for r in sol]
short = root(least(square(signed), FINE)) + 200
drag = root(least(square(again), FINE)) + times(root(least(square(plain), FINE)), X, fixed(11, 10))
hold = share(short, FINE - drag)
wide = times(FINE + root(times(p_in, p_in) + times(p_c, p_c)), FINE + root(times(p_in, p_in) + times(p_c, p_c)))
most, ia = fixed(max(heavy), WHOLE), share(FINE, alpha)
dens = cdiv(44 * times(hold, hold), 10) + cdiv(44 * times(hold, root(2 * FINE)), 30) + 3 * times(most, times(FINE + ia, ia) + times(ia, ia), wide) + 3 * share(times(most, FINE + ia, wide), FINE - 2 * far_e) + 27 * times(X, most, ia, wide)

# constants of the windows
link_k, square_k, budgets, closed = {}, {}, None, False
for line in open(FILE, encoding="utf-8"):
    part = line.split("|")
    if part[0] == "budgets":
        budgets = [int(t) for t in part[1].split()]
    elif part[0] == "link":
        link_k[tuple(int(t) for t in part[1].split()), int(part[2])] = int(part[3]) * (FINE // 10 ** 6)
    elif part[0] == "square":
        x, (i, j) = tuple(int(t) for t in part[1].split()), [int(t) for t in part[2].split()]
        xi, xj = [tuple(t + (k == q) for k, t in enumerate(x)) for q in (i, j)]
        square_k[frozenset(((x, i), (xi, j), (xj, i), (x, j)))] = int(part[3]) * (FINE // 10 ** 6)
    elif part[0] == "end":
        closed = [int(t) for t in part[1].split()] == [len(link_k), len(square_k)] == [459, 486]
sure(closed and set(visits) <= set(link_k), "constants of the windows")
s_in, s_c = 8 * budgets[0] * FINE // 10 ** 4, budgets[1] * FINE // 10 ** 4
f_in, f_c, more = fixed(FI, 10 ** 4), fixed(FC, 10 ** 4), cdiv(dens, BETA)
u = s_in - times(s_in, 2 * times(X, X) + 2 * times(slide, X)) - lost - 6 * times(steep_c, X, X, times(om_c, om_c))
v = s_c - 2 * times(s_c, X, X) - cdiv(7 * times(X, steep_c), 10)
k = share(share(f_c + more, FINE - p_c), FINE - p_c)
o = times(s_c + steep_c, root(2 * FINE), X, om_c) + times(k, p_in)
u, v = u - f_in - more - times(k, p_in, p_in), v - k
sure(u > 0 and v > 0 and u * v >= o * o, "floors")
print("injective: contraction", text(contraction, 6), "; density", text(dens, 2), "form", low(u, 6), low(v, 6), "against", text(o, 6))

# one link.  The eight windows of a block link are found from the window links
views = [[None] * 8 for _ in range(216)]
for (x, a) in link_k:
    if (x, a) in cross:
        continue
    for m in range(4):
        order = [m if k_ == 0 else (0 if k_ == m else k_) for k_ in range(4)]
        y = [x[order[k_]] for k_ in range(4)]
        second_block = x[0] > 1
        if second_block:
            y[m] -= 3
        l = number_of[tuple(y), order[a]]
        sure(views[l][2 * m + second_block] is None, "a window twice")
        views[l][2 * m + second_block] = (x, a)
sure(all(None not in t for t in views), "eight windows")


def together(ks):
    """1 / sum of 1/k, rounded up"""
    return cdiv(FINE * FINE, sum(FINE * FINE // t for t in ks))


def total2(v_):
    return cdiv(sum(t * t for t in v_), FINE)


g2, xx = times(grow, grow), times(X, X)
c_in = [times(together([link_k[w] for w in t]), g2) + share(times(xx, g2, total2(pair[l])), FI * FINE // 10 ** 4) for l, t in enumerate(views)]
c_out = []
for (x, a) in cross:
    i, j = place[(1,) + x[1:]], place[(-1,) + x[1:]]
    here = [times(omega[i][l], grow) + share(faces8[0][l], alpha) for l in range(216)]
    there = [times(omega[j][l], grow) + share(faces8[1][l], alpha) for l in range(216)]
    c_out.append(times(link_k[x, a], g2) + share(times(xx, total2(here) + total2(there)), FI * FINE // 10 ** 4) + share(times(xx, share(share(n_c2, alpha), alpha)), FC * FINE // 10 ** 4))
r_in, r_out = root(max(c_in)), root(max(c_out))
print("links", text(max(c_in), 6), text(max(c_out), 6))

# one square
ax = share(X, alpha)
aa = times(ax, ax)
a_face = max(total2(r) for r in faces8)
two_faces = max(total2([p + q for p, q in zip(faces8[i], faces8[j])]) for i in range(8) for j in range(i) if i // 2 != j // 2)
y_one = root(share(times(aa, 2 * a_face), FI * FINE // 10 ** 4) + share(times(aa, n_c2), FC * FINE // 10 ** 4))
y_four = root(share(times(aa, 4 * two_faces), FI * FINE // 10 ** 4) + share(times(aa, 4 * n_c2), FC * FINE // 10 ** 4))
gen = {v_: root(share(times(xx, total2(omega[i])), FI * FINE // 10 ** 4)) for v_, i in place.items()}
gen[0, 0, 0, 0] = 0
at_corner = FINE + times(8 * X + 4 * low_angle, r_out + y_one) + y_four + 2 * times(delta, max(gen.values()))


def ring(sq):
    """what is lost between the square seen from a corner and its flat curl in the window frame, best corner"""
    corners = {p for l in sq for p in ends(l)}
    sure(len(corners) == 4, "corners")
    out = []
    for c in corners:
        z = tuple(t - (3 if n == 0 and c[0] > 1 else 0) for n, t in enumerate(c))
        t = 2 * times(delta, gen[z])
        for e in sq:
            d_ = drift(*e)
            if c in ends(e):
                far, = [p for p in ends(e) if p != c]
                nxt, = [q for q in sq if q != e and far in ends(q)]
                d_ += 2 * drift(*nxt)
            t += times(fixed(d_, 4), big, root(link_k[e]))
        out.append(t)
    return min(out)


at_face, inside = [], []
for sq, k_ in square_k.items():
    n = sum(e in cross for e in sq)
    sure(n in (0, 2), "crossing links of a square in a window")
    if n:
        at_face.append(root(k_) + ring(sq) + 4 * times(X, r_out + r_in + y_one) + 4 * times(low_angle, r_out + y_one) + times(times(fixed(shift4, 4), step) + 4 * low_angle, y_one))
done = set()
for l, (y, a) in enumerate(links):
    for b in range(a + 1, 4):
        ya, yb = [tuple(t + (k_ == q) for k_, t in enumerate(y)) for q in (a, b)]
        four = [(y, a), (ya, b), (yb, a), (y, b)]
        if all(t in number_of for t in four):
            seen8 = [frozenset(views[number_of[t]][w] for t in four) for w in range(8)]
            inside.append(root(together([square_k[t] for t in seen8])) + max(ring(t) for t in seen8) + times(8 * X + 4 * low_angle, r_in))
sure((len(at_face), len(inside)) == (54, 216), "squares")
roots = at_corner, max(at_face), max(inside)
print("squares", *[text(times(t, t), 6) for t in roots])
link_c, square_c = max(c_in + c_out), times(max(roots), max(roots))
print("eight deviations: links", text(8 * root(cdiv(link_c, BETA)), 6), "of", low(FINE // LINK, 6), "squares", text(8 * root(cdiv(square_c, BETA)), 6), "of", low(FINE // SQUARE, 6))
sure(64 * link_c * LINK * LINK <= BETA * FINE and 64 * square_c * SQUARE * SQUARE <= BETA * FINE, "eight deviations")
print("ACCEPTED: links 1/%d, squares 1/%d, background 1/%d, beta %d" % (LINK, SQUARE, BG, BETA))
