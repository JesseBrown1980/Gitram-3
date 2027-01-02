#!/usr/bin/env python3
"""Independent integer checks for the 1 January 2027 versions of YM4 Drafts 9 and 10.

Run with python3 -I -B ym4_draft10_face_check.py.
No downloads, file operations or nonstandard packages. The tests cover the
path counterexample, the axial decomposition, some bounds in the proposed
replacement proof and the two-layer geometry. They do not prove Theorem K,
the cap differentiation lemma, or the extension to auxiliary face weights.
"""
from itertools import permutations, product

AXES = range(4)
D = 46656  # 81 offsets, each with at most 24**2 ordered connector pairs.
BETA = 9**23


def require(test, name):
    if not test:
        raise AssertionError(name)


# Signed indices 1,i,j,k in the unit quaternions.
TABLE = ((1, 2, 3, 4), (2, -1, 4, -3), (3, -4, -1, 2), (4, 3, -2, -1))


def mul(a, b):
    sign = 1 if a * b > 0 else -1
    return sign * TABLE[abs(a)-1][abs(b)-1]


def inverse(a):
    return a if abs(a) == 1 else -a


def step(p, i, s):
    return tuple(x + (s if i == j else 0) for j, x in enumerate(p))


def paths(mu):
    # Centres are 0 and 3 e_mu. Each of the two shortest connectors
    # is chosen independently given the same offset.
    for z in product((-1, 0, 1), repeat=4):
        orders = list(permutations([i for i in AXES if z[i]]))
        n = 81 * len(orders)**2
        require(D % n == 0, "integral path weight")
        for first, second in product(orders, repeat=2):
            walk = [(i, z[i]) for i in first] + [(mu, 1)]*3
            walk += [(i, -z[i]) for i in reversed(second)]
            yield walk, D//n


def check_axis(mu):
    origin = (0,)*4
    end = step(origin, mu, 3)
    straight = [(step(origin, mu, i), step(origin, mu, i+1)) for i in range(3)]
    totals, count = {}, 0
    # A site gauge equal to i on the source face and 1 elsewhere.
    # It can be extended as 1 outside these two blocks.
    def gauge(p):
        return 2 if p[mu] == 1 and all(abs(t) <= 1 for t in p) else 1

    require(gauge(origin) == gauge(end) == 1, "based gauge")
    for walk, weight in paths(mu):
        p = origin
        crossing = []
        reduced = []
        base = rotated = flat_control = 1
        for i, s in walk:
            y = step(p, i, s)
            edge = mul(gauge(p), inverse(gauge(y)))
            base = mul(base, edge)
            if {p[mu], y[mu]} == {1, 2}:
                require(i == mu and s == 1, "single forward orientation")
                crossing.append(p)
                # Coefficient of sin(t) for left multiplication by exp(t j).
                rotated = mul(rotated, 3)
                flat_control = mul(flat_control, 3)
            rotated = mul(rotated, edge)
            if reduced and reduced[-1] == (y, p):
                reduced.pop()
            else:
                reduced.append((p, y))
            p = y
        require(p == end and len(crossing) == 1, "endpoints and one crossing")
        require(base == 1 and flat_control == 3 and rotated == -3, "rotation sign")
        link = crossing[0]
        totals[link] = totals.get(link, 0) + weight
        if link == step(origin, mu, 1):
            require(reduced == straight, "all axial paths reduce to the same product")
        count += 1
    require(len(totals) == 27 and set(totals.values()) == {D//27}, "weight 1/27")
    require(sum(totals.values()) == D, "normalized weights")
    return count


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def transport():
    # Test the tangency and projected velocity identities with common
    # denominators cleared. V is represented by an integer multiple v.
    # w is j, so w*v has components (-v2, v3, v0, -v1).
    tested = 0
    for a in product((-1, 0, 1), repeat=4):
        if dot(a, a) != 1:
            continue
        for z in product(range(-2, 3), repeat=4):
            v = tuple(5000*t+s for t, s in zip(a, z))
            wv = (-v[2], v[3], v[0], -v[1])
            h = dot(a, v)
            c = dot(a, wv)
            # X = 27 * (wv - c*v/h). Store h*X instead.
            hx = tuple(27*(h*b-c*t) for b, t in zip(wv, v))
            require(dot(a, hx) == 0, "axis velocity tangent")
            n = dot(v, v)
            m = dot(v, hx)
            require(all(n*y-m*t == 27*h*n*b for y, t, b in zip(hx, v, wv)),
                    "directional derivative after projection")
            tested += 1
    return tested


def bounds():
    # chi: 0.99..0.995, Wilson score 10^-6..10^-5.
    require(27*100 < 28*99, "speed below 28")
    require((6*28)**2 * 2 < 10**5, "action derivative below 1")
    require(3*(1000+28*2000000) < 10**9 < BETA, "divergence allowance")
    require(4*23**2 < 2*5*10**5, "path angles within the plateau")
    require(26**2 * 10**6 < 2*10**10, "six small plaquettes on the plateau")
    # Densities on the two charts used to control an angular shell.
    require(16*27**2 < 10**6 and 16*27**3 < 10**6, "shell allowances")
    require(648*(5*10 + 25**2) < 440000, "block density budget")
    require(2*3*(2*1325 + 50**2) + 27*(2*14**2+700) + 2 < 80000,
            "face density budget")
    # Use the weaker rounded gain and larger costs than the source receipts.
    # 3.45*10^10 is available before the cut and auxiliary weights.
    cut = (3*BETA + 10**17 - 1)//10**17
    extra = 2*4000100
    used = (BETA + 3*10**11 - 1)//(3*10**11)
    reserve = 34500000000 - cut - used - extra
    require(reserve > 4900000000, "room for localized auxiliary weights")
    require(64*110002 < 3200000000, "mixed derivative prefactor")
    return reserve


def main():
    counts = [check_axis(mu) for mu in AXES]
    require(counts == [10473]*4, "path count")
    print("Paths checked per orientation:", counts)
    print("27 equal weights; axial weight 1/27; ordinary sign +j, based gauge -j.")
    # Coarse plaquette with one vertex at d-1 and opposite vertex at d+1.
    for d in range(3, 200):
        corners = ((d-1, 0), (d, 0), (d-1, 1), (d, 1))
        require(tuple(abs(x)+abs(y) for x, y in corners) == (d-1, d, d, d+1),
                "second exterior layer")
    print("Exterior corner requires both layers d and d+1.")
    print("Cleared-denominator transport tests:", transport())
    print("Conservative exponent reserve at beta = 9**23:", bounds())
    print("PASS for the finite checks only.")


if __name__ == "__main__":
    main()
