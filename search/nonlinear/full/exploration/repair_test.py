#!/usr/bin/env python3
"""Floating point, a test and not evidence: the repair of Draft 7, section 5, carried out on SU(2) fields on a torus.
Random and nearly extremal fields in the coordinates (b, x, v), a coarse field that is not flat and in a random gauge, one or several bad blocks.
It checks: the averages stay, each step of the proof as an inequality for every square, the sum, the largest square.
usage: python3 repair_test.py [blocks per direction] [rate] [angle^-1] [trials]"""
import sys
from itertools import product
import numpy as np
LB = int(sys.argv[1]) if len(sys.argv) > 1 else 3
RATE = float(sys.argv[2]) if len(sys.argv) > 2 else 35
BENT = float(sys.argv[3]) if len(sys.argv) > 3 else 2800
TRIALS = int(sys.argv[4]) if len(sys.argv) > 4 else 6
n, r, d1 = 3 * LB, 1 / RATE, 1 / BENT
rng = np.random.default_rng(144)


def mul(p, q):
    return np.stack([p[..., 0] * q[..., 0] - (p[..., 1:] * q[..., 1:]).sum(-1)] + [p[..., 0] * q[..., i] + p[..., i] * q[..., 0] + p[..., j] * q[..., k] - p[..., k] * q[..., j] for i, j, k in ((1, 2, 3), (2, 3, 1), (3, 1, 2))], -1)


def con(p):
    return p * np.array([1, -1, -1, -1.])


def ex(v):
    t = np.linalg.norm(v, axis=-1, keepdims=True)
    return np.concatenate([np.cos(t), v * np.sinc(t / np.pi)], -1)


def lg(p):
    s = np.linalg.norm(p[..., 1:], axis=-1, keepdims=True)
    return p[..., 1:] * np.where(s > 1e-150, np.arctan2(s, p[..., :1]) / np.maximum(s, 1e-150), 1)


def act(p, v):
    return mul(mul(p, np.concatenate([0 * v[..., :1], v], -1)), con(p))[..., 1:]


# sites: array index i = 3 B + t + 1, t in -1, 0, 1
g = np.indices((n,) * 4)
B, t = g // 3, g % 3 - 1
cross = np.stack([t[a] == 1 for a in range(4)], -1)
roll = lambda f, a, k=1: np.roll(f, -k, axis=a)
# projection on fields without divergence inside a block
sites = list(product((-1, 0, 1), repeat=4))
links = [(p, a) for p in sites for a in range(4) if p[a] < 1]
G = np.zeros((216, 81))
for i, (p, a) in enumerate(links):
    G[i, sites.index(p)] -= 1
    G[i, sites.index(tuple(p[j] + (j == a) for j in range(4)))] += 1
P = np.eye(216) - G @ np.linalg.pinv(G)
where = []
for b in product(range(LB), repeat=4):
    c = np.array(b) * 3 + 1
    where.append([tuple(c + np.array(p)) + (a,) for p, a in links])
where = np.array(where)                                               # block, link, 5


def into_slice(f):
    f = f.copy()
    ix = tuple(where[..., i] for i in range(5))
    f[ix] = np.einsum('ij,bjc->bic', P, f[ix])
    for a in range(4):                                                # crossing links: sum 0 on each face
        m = np.zeros((LB,) * 4 + (3,))
        np.add.at(m, tuple(B), f[..., a, :] * cross[..., a, None])
        f[..., a, :] -= cross[..., a, None] * m[tuple(B)] / 27
    return f


def coarse(size):
    h = rng.normal(size=(LB,) * 4 + (4,))
    h /= np.linalg.norm(h, axis=-1, keepdims=True)
    return np.stack([mul(mul(con(h), ex(size * rng.normal(size=(LB,) * 4 + (3,)))), np.roll(h, -1, axis=a)) for a in range(4)], -2)


def field(b, s, C):
    """links: e^b inside, e^(x+s) C between"""
    full = b.copy()
    for a in range(4):
        full[..., a, :] += cross[..., a, None] * s[..., a, :][tuple(B)]
    W = ex(full)
    for a in range(4):
        W[..., a, :] = np.where(cross[..., a, None], mul(W[..., a, :], C[..., a, :][tuple(B)]), W[..., a, :])
    return W, full


def averages(W):
    """V_f: shortest paths out (mean over the orders), three steps, shortest paths back"""
    out = {(0, 0, 0, 0): np.broadcast_to(np.array([1., 0, 0, 0]), (LB,) * 4 + (4,))}
    at = lambda f, z: f[tuple(slice(1 + z[i], None, 3) for i in range(4))]
    for z in sorted(sites, key=lambda z: sum(map(abs, z))):
        k = [a for a in range(4) if z[a]]
        if k:
            v = 0
            for a in k:
                p = tuple(z[j] - (z[a] if j == a else 0) for j in range(4))
                step = at(W[..., a, :], p) if z[a] > 0 else con(at(W[..., a, :], z))
                v = v + mul(out[p], step)
            out[z] = v / len(k)
    V = []
    for a in range(4):
        T = mul(mul(W[..., a, :], roll(W[..., a, :], a)), roll(W[..., a, :], a, 2))
        V.append(sum(mul(mul(out[z], at(T, z)), con(np.roll(out[z], -1, axis=a))) for z in sites) / 81)
    return np.stack(V, -2)


def shift(b, v, C):
    s = v.copy()
    for _ in range(60):
        M = averages(field(b, s, C)[0])
        e = lg(mul(M / np.linalg.norm(M, axis=-1, keepdims=True), con(C)))
        ds = lg(mul(ex(v), con(ex(e))))
        s = s + ds
        if abs(ds).max() < 1e-15:
            break
    return s


PL = [(a, c) for a in range(4) for c in range(a + 1, 4)]


def squares(W):
    return np.stack([mul(mul(W[..., a, :], roll(W[..., c, :], a)), con(mul(W[..., c, :], roll(W[..., a, :], c)))) for a, c in PL], -2)


def scale(b, ub, uf):
    f = b * (1 - ub[tuple(B)])[..., None, None]
    for a in range(4):
        f[..., a, :] = np.where(cross[..., a, None], b[..., a, :] * (1 - uf[..., a][tuple(B)])[..., None], f[..., a, :])
    return f


def four(h):
    return np.stack([h[..., a] + roll(h[..., c], a) + h[..., c] + roll(h[..., a], c) for a, c in PL], -1)


def weights(Y):
    d = np.full((LB,) * 4, 10 ** 6)
    for y in Y:
        e = sum(np.minimum((np.indices((LB,) * 4)[i] - y[i]) % LB, (y[i] - np.indices((LB,) * 4)[i]) % LB) for i in range(4))
        d = np.minimum(d, e)
    ub = np.exp(-r * d)
    uf = np.stack([np.maximum(ub, np.roll(ub, -1, axis=a)) for a in range(4)], -1)
    lo, hi = [], []
    D = d[tuple(B)]
    for a, c in PL:
        four_ = [D, roll(D, a), roll(D, c), roll(roll(D, a), c)]
        lo.append(np.minimum.reduce(four_))
        hi.append(np.maximum.reduce(four_))
    lo, hi = np.stack(lo, -1), np.stack(hi, -1)
    kinds = np.stack([1 * cross[..., a] + cross[..., c] for a, c in PL], -1)
    return ub, uf, np.exp(-r * (lo + hi) / 2), lo == 0, kinds


if __name__ == "__main__":
    K = 0.00774
    KP = K / (1 - K)
    for trial in range(TRIALS):
        Y = [tuple(rng.integers(LB, size=4)) for _ in range(1 + trial % 3)]
        ub, uf, up, bad, kinds = weights(Y)
        C = coarse(3e-10)
        v = 1e-11 * rng.normal(size=(LB,) * 4 + (4, 3)) / 3
        b = rng.normal(size=(n,) * 4 + (4, 3))
        if trial % 2:                                                 # smooth, one colour: many squares bent the same way
            a = np.zeros_like(b)
            k = rng.integers(1, 3)
            for j in range(4):
                a[..., j, 0] = np.cos(2 * np.pi * k * g[(j + 1) % 4] / n + j)
            b = a + .02 * b
        b = into_slice(b)
        for _ in range(3):                                            # largest good square near 1/BENT
            s = shift(b, v, C)
            W, full = field(b, s, C)
            ang = np.linalg.norm(lg(squares(W)), axis=-1)
            b = b * .999 * d1 / ang.max()
        s = shift(b, v, C)
        W, full = field(b, s, C)
        sp = 1 - squares(W)[..., 0]
        sp = 2 * (np.linalg.norm(squares(W) - np.array([1., 0, 0, 0]), axis=-1) / 2) ** 2
        b2 = scale(b, ub, uf)
        v2 = v.copy()
        v2[uf == 1] = 0
        s2 = shift(b2, v2, C)
        W2, full2 = field(b2, s2, C)
        M = averages(W2)
        err = lg(mul(mul(con(ex(v2)), M / np.linalg.norm(M, axis=-1, keepdims=True)), con(C)))
        sq = lambda X: 2 * (np.linalg.norm(squares(X) - np.array([1., 0, 0, 0]), axis=-1) / 2) ** 2
        new = sq(W2)
        good = ~bad
        change = new - sp
        saved = (up * sp)[good].sum()
        # bounds for the single squares
        h = np.linalg.norm(b, axis=-1)
        ef = KP * (np.abs(h).max() * 11)
        vel = four(h + ef * cross)
        rho = np.where(kinds == 2, np.exp(r) - 1, np.where(kinds == 1, np.exp(r / 2) - 1, 0))
        Np = np.sin(4.1e-4) * (vel ** 2 + 4 * 1.01 * (11 * h.max()) ** 2)
        bound = -.5 * up * sp + up * (.75 * (4e-9) ** 2 + .5 * Np + 1.5 * rho ** 2 * vel ** 2)
        print("trial %d, %d bad blocks: links %.5f shift %.1e averages kept to %.0e; good squares: change / saved %.4f (allowed -0.076); squares above their bound %d; near bad blocks %.1e of %.1e; largest angle after %.6f of 1/1300 = %.6f" % (trial, len(set(Y)), h.max(), np.abs(s).max(), np.abs(err).max(), change[good].sum() / saved, (change[good] > bound[good] * (1 - 1e-9 * np.sign(bound[good])) + 1e-25).sum(), new[bad].sum(), sp[bad].sum(), np.linalg.norm(lg(squares(W2)), axis=-1).max(), 1 / 1300))
