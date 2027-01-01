#!/usr/bin/env python3
"""Coverage: how large are the links, in the slice of a background, of a field with nearly flat squares and the block averages of the background?  Whole numbers only.
Part 1 finds and checks certificates: on one block z = sum over squares of G times the curl of z, if the divergence vanishes; on two neighbouring blocks the same for a crossing link, up to the mean over the paths.
Part 2 puts the bounds into the nonlinear estimates of the text and iterates them.
usage: python3 -I -B cover143.py"""
from itertools import permutations, product

AX = (0, 1, 2, 3)
ONE = 1 << 64
W = 46656


def need(ok, what):
    if not ok:
        raise ValueError(what)


def move(x, a, k=1):
    return tuple(x[j] + (k if j == a else 0) for j in AX)


def block(c):
    """internal links of the block with centre c: first site and direction"""
    return [(x, a) for x in product(*[(c[j] - 1, c[j], c[j] + 1) for j in AX]) for a in AX if x[a] <= c[a]]


def squares(links):
    s = set(links)
    return [((x, a), (move(x, a), b), (move(x, b), a), (x, b)) for x, a in links for b in range(a + 1, 4) if (x, b) in s and (move(x, a), b) in s and (move(x, b), a) in s]


def sites(c):
    return [x for x in product(*[(c[j] - 1, c[j], c[j] + 1) for j in AX]) if x != c]


def path_mean():
    """mean over the paths of one face of the signed visits of every link, over 46656; and the paths by the numbers of their internal links"""
    m, kinds = {}, {}
    for z in product((-1, 0, 1), repeat=4):
        orders = list(permutations([a for a in AX if z[a]]))
        w = W // (81 * len(orders) ** 2)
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
                need(x == (3, 0, 0, 0), "end")
                n, k = [0, 0, 0, 0], None
                for e, s in p:
                    m[e] = m.get(e, 0) + s * w
                    if e[1] == 0 and e[0][0] == 1:
                        k = sum(t != 0 for t in e[0][1:])
                    else:
                        n[sum((t + 1) % 3 != 1 for j, t in enumerate(e[0]) if j != e[1])] += 1
                kinds[tuple(n), k] = kinds.get((tuple(n), k), 0) + w
    need(sum(kinds.values()) == W and all(m[(1,) + t, 0] * 27 == W for t in product((-1, 0, 1), repeat=3)), "weights")
    return m, kinds


MEAN, PATHS = path_mean()


def potential():
    """the mean over the paths, restricted to the internal links of one block, is the gradient of a function on the sites: checked on all 216 links, in both blocks.
    So it vanishes on every field without divergence inside the block"""
    for c in ((0, 0, 0, 0), (3, 0, 0, 0)):
        f, todo, links = {c: 0}, [c], block(c)
        have = set(links)
        while todo:
            x = todo.pop()
            for a in AX:
                for y, e, s in ((move(x, a), (x, a), -1), (move(x, a, -1), (move(x, a, -1), a), 1)):
                    if e in have and y not in f:
                        f[y] = f[x] + s * MEAN.get(e, 0)
                        todo.append(y)
        need(len(f) == 81 and all(MEAN.get((x, a), 0) == f[x] - f[move(x, a)] for x, a in links), "the mean is a gradient")


potential()


def certificate(links, centres, target, mean):
    """whole numbers g on the squares and v on the sites with  target - mean = curl^T g + grad v + remainder;  returns sum |g| and sum |remainder|, over ONE, rounded up"""
    at = {e: i for i, e in enumerate(links)}
    sq = [[at[e] for e in s] for s in squares(links)]
    rows = []                                                         # divergence at the sites that are not centres, internal links only
    for c in centres:
        inside = set(block(c))
        for x in sites(c):
            rows.append([(at[x, a], 1) for a in AX if (x, a) in inside] + [(at[move(x, a, -1), a], -1) for a in AX if (move(x, a, -1), a) in inside])
    b = [0] * len(links)
    b[at[target]] = ONE * W
    if mean:
        for e, v in MEAN.items():
            b[at[e]] -= v * ONE

    def parts(w):
        return [w[i] + w[j] - w[k] - w[l] for i, j, k, l in sq], [sum(s * w[i] for i, s in r) for r in rows]

    def back(g, v):
        o = [0] * len(links)
        for (i, j, k, l), t in zip(sq, g):
            o[i] += t
            o[j] += t
            o[k] -= t
            o[l] -= t
        for r, t in zip(rows, v):
            for i, s in r:
                o[i] += s * t
        return o
    # conjugate gradients in whole numbers; only the exact remainder at the end counts
    w = [0] * len(links)
    r = b[:]
    d = r[:]
    old = sum(t * t for t in r)
    for _ in range(400):
        q = back(*parts(d))
        den = sum(s * t for s, t in zip(d, q))
        if den <= 0 or old < len(links) * (1 << 40):
            break
        w = [s + t * old // den for s, t in zip(w, d)]
        r = [s - t for s, t in zip(b, back(*parts(w)))]
        new = sum(t * t for t in r)
        d = [s + t * new // old for s, t in zip(r, d)]
        old = new
    g, v = parts(w)
    rest = [s - t for s, t in zip(b, back(g, v))]
    return -(-sum(map(abs, g)) // W), -(-sum(map(abs, rest)) // W)


HOME = (0, 0, 0, 0)
NEXT = (3, 0, 0, 0)
IN = block(HOME)
WINDOW = IN + block(NEXT) + [((1,) + t, 0) for t in product((-1, 0, 1), repeat=3)]
need(len(IN) == 216 and len(WINDOW) == 459 and len(squares(WINDOW)) == 486 and len(squares(IN)) == 216, "counts")


def text(v, k=6):
    ten = int("1" + "0" * k)
    t = -((-v * ten) // ONE)
    return "%d.%s" % (t // ten, str(t % ten).zfill(k))


INNER, CROSS = [], []
for k in range(4):
    e = ((0,) + tuple(int(j < k) for j in range(3)), 0)
    INNER.append(certificate(IN, [HOME], e, False))
    e = ((1,) + tuple(int(j < k) for j in range(3)), 0)
    CROSS.append(certificate(WINDOW, [HOME, NEXT], e, True))
print("links inside a block: sum |G| <=", *[text(a) for a, _ in INNER], "; remainders <=", text(max(r for _, r in INNER), 9))
print("links between blocks: sum |G| <=", *[text(a) for a, _ in CROSS], "; remainders <=", text(max(r for _, r in CROSS), 9))


# ---------------------------------------------------------------- the generator of a block: K = (B*B)^-1 B*, exactly
def generator():
    """max over the sites of sum over the links of |K| j/2 and of |K|, over ONE, rounded up; j = number of nonzero coordinates of the link across its direction"""
    place = {x: i for i, x in enumerate(sites(HOME))}
    n = len(place)
    m = [[0] * (2 * n) for _ in range(n)]
    for x, a in IN:
        ends = [place[y] for y in (x, move(x, a)) if y != HOME]
        for i in ends:
            for j in ends:
                m[i][j] += 1 if i == j else -1
    for i in range(n):
        m[i][n + i] = 1
    last = 1
    for k in range(n):                                                # elimination without fractions
        need(m[k][k] > 0, "pivot")
        for i in range(n):
            if i != k:
                f = m[i][k]
                m[i] = [(m[k][k] * s - f * t) // last for s, t in zip(m[i], m[k])]
        last = m[k][k]
    green = [r[n:] for r in m]
    half, full = 0, 0
    for i in range(n):
        h = f = 0
        for x, a in IN:
            y = move(x, a)
            t = abs((green[i][place[x]] if x != HOME else 0) - (green[i][place[y]] if y != HOME else 0))
            f += t
            h += t * sum(x[j] != 0 for j in AX if j != a)
        half, full = max(half, h), max(full, f)
    return -(-half * ONE // (2 * last)), -(-full * ONE // last)


KJ, KF = generator()
print("generator of a block: sum |K| j/2 <=", text(KJ), "; sum |K| <=", text(KF))


# ---------------------------------------------------------------- nonlinear estimates; numbers over ONE, rounded up
def q(a, b=1):
    return -((-a * ONE) // b)


def x(*v):
    o = v[0]
    for t in v[1:]:
        o = -((-o * t) // ONE)
    return o


C = q(11, 10)                                                         # |log(e^X e^Y) - X - Y| <= (11/10)|X||Y| if |X| + |Y| <= 15/100
CAP = q(15, 100)
LAMBDA_INV = q(10004, 10000)                                          # 1/(1 - Lambda) at background angles up to 1/360


def pairs(v):
    """sum over i < j of v_i v_j, times the constant of the lemma; the sum of the lengths must stay below its cap"""
    s = t = 0
    for a in v:
        t += x(s, a)
        s += a
    need(s <= CAP, "lengths of the exponents")
    return x(C, t)


def frame(j, delta):
    """links in the frames of a block: (1001/1000) (j/2) delta / (1 - 18 delta^2)"""
    return -((-x(q(1001, 1000), j * delta) * ONE) // (2 * (ONE - 18 * x(delta, delta))))


def start(k, delta):
    """a crossing link with k transverse coordinates against the direction of the path mean: mean areas 2k + k(k-1)/4 and 8 to the axis"""
    a, b = x(q(8 * k + k * (k - 1), 4), delta), 8 * delta
    need(a + b < ONE // 4, "areas")
    # the angle between a unit vector and a vector at distance t <= 1/4 from it is at most t (1 + t^2)
    return a + x(a, a, a) + b + x(b, b, b)


def cover(nu, nw):
    """background angles at most 1/nu, angles of the field at most 1/nw: bounds of the links of z by kind, of squares, and of the lift"""
    du, dw = q(1, nu), q(1, nw)
    ui, wi = [frame(j, du) for j in range(4)], [frame(j, dw) for j in range(4)]
    uc, wc = [start(k, du) for k in range(4)], [start(k, dw) for k in range(4)]
    # the slice of a block: a generator eta with |eta| <= rho exists if K applied to the bound of b - B eta stays below rho
    need(nw <= nu and nu >= 360, "the background is at least as flat as the field, and flatter than 1/360")
    first = x(KJ, q(1001, 1000), du + dw)
    rho = first
    for _ in range(60):
        err = pairs([ui[3] // 2 + 1, rho, wi[3], rho, ui[3] // 2 + 1])
        ok = -((-first * ONE) // (ONE - 18 * x(dw, dw))) + x(KF, err)
        if ok <= rho:
            break
        rho = ok + ok // 1000
    need(ok <= rho, "generator")
    b_in = [ui[j] + wi[j] + 2 * rho + pairs([ui[j] // 2 + 1, rho, wi[j], rho, ui[j] // 2 + 1]) for j in range(4)]
    b_cr = [uc[k] + wc[k] + 2 * rho + pairs([uc[k] // 2 + 1, rho, wc[k], rho, uc[k] // 2 + 1]) for k in range(4)]
    first_bound = max(b_cr)
    for turn in range(100):                                           # inside the blocks first: only their own squares are needed
        r_in = [pairs([u // 2 + 1, b, u // 2 + 1]) for u, b in zip(ui, b_in)]
        top = max(u + b + r for u, b, r in zip(ui, b_in, r_in))
        inside = du + dw + pairs([top] * 4) + pairs([max(ui)] * 4) + 4 * max(r_in)
        b_in = [min(b, x(g, inside) + x(r, max(b_in))) for b, (g, r) in zip(b_in, INNER)]
    for turn in range(200):
        r_in = [pairs([u // 2 + 1, b, u // 2 + 1]) for u, b in zip(ui, b_in)]
        r_cr = [pairs([u // 2 + 1, b, u // 2 + 1]) for u, b in zip(uc, b_cr)]
        w_in = [u + b + r for u, b, r in zip(ui, b_in, r_in)]
        w_cr = [u + b + r for u, b, r in zip(uc, b_cr, r_cr)]
        top = lambda v: max(v)
        inside = du + dw + pairs([top(w_in)] * 4) + pairs([top(ui)] * 4) + 4 * top(r_in)
        across = du + dw + pairs([top(w_in)] * 2 + [top(w_cr)] * 2) + pairs([top(ui)] * 2 + [top(uc)] * 2) + 2 * top(r_in) + 2 * top(r_cr)
        large = max(inside, across)

        def paths(inner, outer, cubic):
            total = 0
            for (n, k), w in PATHS.items():
                s = sum(a * b for a, b in zip(n, inner)) + outer[k]
                total += w * (pairs([s // 2 + 1, s // 2 + 1]) * 2 + (x(s, s, s) // 6 + 1) if cubic else s)
            return -(-total // W)
        m = paths(w_in, w_cr, True) + paths(ui, uc, True) + paths(r_in, r_cr, False)
        new_in = [x(g, inside) + x(r, top(b_in)) for g, r in INNER]
        new_cr = [x(g, large) + m + x(r, max(top(b_in), top(b_cr))) for g, r in CROSS]
        n_in, n_cr = [min(a, b) for a, b in zip(b_in, new_in)], [min(a, b) for a, b in zip(b_cr, new_cr)]
        done = max(a - b for a, b in zip(b_in + b_cr, n_in + n_cr)) * 10 ** 9 < ONE // nw
        b_in, b_cr = n_in, n_cr
        if done:
            break
    # back to z = a - tau y
    second = 0
    for (n, k), w in PATHS.items():
        s = sum(a * b for a, b in zip(n, b_in)) + b_cr[k]
        second += w * x(s, s)
    y = x(LAMBDA_INV, -(-second // (2 * W)))
    link_in, link_cr = max(b_in), max(b_cr) + y
    sq = lambda v: du + dw + pairs(v)
    square = max(sq([max(b_in)] * 4), sq([max(b_in)] * 2 + [max(b_cr)] * 2) + 2 * y, sq([max(b_cr)] * 4) + 4 * y)
    # the part of the shift of the crossing links that comes from one block: to first order it vanishes (potential); the turn of the path costs at most the sum of the |u|
    turn = 0
    for (n, k), w in PATHS.items():
        turn += w * x(sum(a * b for a, b in zip(n, ui)) + uc[k], sum(a * b for a, b in zip(n, b_in)))
    part = x(LAMBDA_INV, -(-turn // W))
    return first_bound, link_in, link_cr, square, y, max(b_cr), part, rho


SET = [  # background, field, link bound, square bound; then walls of a product set of Theorem C of Draft 5, as denominators: internal links, |c_fB|, |x_l|; 0: not asked
    (20000, 1300, 173, 205, 0, 0, 0), (20000, 7400, 820, 205, 3000, 100000, 837), (22000, 22000, 820, 205, 820, 3200, 1700)]
for nu, nw, rl, rs, wi, wc, wx in SET:
    f, li, lc, s, y, a, c, rho = cover(nu, nw)
    print("background 1/%d, field 1/%d: generator %s; first bound of a link %s; links of z at most %s inside, %s between blocks (allowed %s); squares %s (allowed %s); lift %s" % (
        nu, nw, text(rho), text(f), text(li), text(lc), text(ONE // rl), text(s), text(ONE // rs), text(y, 7)))
    need(max(li, lc) * rl <= ONE and s * rs <= ONE, "inside the set")
    need(145 * max(a, li) <= ONE, "the lift is unique where links are at most 1/145")
    if wi:
        print("  product set: internal links 1/%d, |c_fB| %s of 1/%d, |x| %s of 1/%d" % (wi, text(c, 9), wc, text(lc + 2 * c), wx))
        need(li * wi <= ONE and c * wc <= ONE and (lc + 2 * c) * wx <= ONE, "inside the product set")
        need(820 * (wc + 2 * wx) <= wx * wc and wi >= 820, "links of the product set at most 1/820")
print("PASS")
