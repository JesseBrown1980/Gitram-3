#!/usr/bin/env python3
"""Floating point, a test and not evidence: real constrained stationary SU(2) fields for given coarse fields, compared with Theorem G of Draft 8.
Torus with LB blocks per direction.  The coarse field: random or adversarial (signs of the response), in a random gauge.  The stationary field is found by iterating the linear problem of the flat lattice.
Needs jax.  usage: python3 -B stationary.py [LB] [1/angle] [trials]"""
import sys
from itertools import product
import numpy as np
import jax
import jax.numpy as jnp
jax.config.update("jax_enable_x64", True)
LB = int(sys.argv[1]) if len(sys.argv) > 1 else 3
INV = float(sys.argv[2]) if len(sys.argv) > 2 else 2500
TRIALS = int(sys.argv[3]) if len(sys.argv) > 3 else 4
n = 3 * LB
rng = np.random.default_rng(145)
g = np.indices((n,) * 4)
B, t = g // 3, g % 3 - 1
cross = np.stack([t[a] == 1 for a in range(4)], -1)
sites = list(product((-1, 0, 1), repeat=4))
PL = [(a, c) for a in range(4) for c in range(a + 1, 4)]
kind_l = np.stack([4 * (t[a] == 1) + sum((t[j] != 0).astype(int) for j in range(4) if j != a) for a in range(4)], -1)
kind_s = np.stack([3 * ((t[a] == 1).astype(int) + (t[c] == 1)) + sum((t[j] != 0).astype(int) for j in range(4) if j not in (a, c)) for a, c in PL], -1)


def mul(p, q):
    a, b = p[..., :1], q[..., :1]
    u, v = p[..., 1:], q[..., 1:]
    return jnp.concatenate([a * b - (u * v).sum(-1, keepdims=True), a * v + b * u + jnp.cross(u, v)], -1)


con = lambda p: p * jnp.array([1., -1, -1, -1])


def ex(v):
    s = (v * v).sum(-1, keepdims=True)
    th = jnp.sqrt(jnp.where(s > 0, s, 1.))
    return jnp.concatenate([jnp.where(s > 1e-12, jnp.cos(th), 1 - s / 2), v * jnp.where(s > 1e-12, jnp.sin(th) / th, 1 - s / 6)], -1)


def lg(p):
    s = jnp.linalg.norm(p[..., 1:], axis=-1, keepdims=True)
    return p[..., 1:] * jnp.where(s > 1e-300, jnp.arctan2(s, p[..., :1]) / jnp.where(s > 1e-300, s, 1), 1)


roll = lambda f, a, k=1: jnp.roll(f, -k, axis=a)
BT = tuple(B)


def field(b, C):
    W = ex(b)
    return jnp.stack([jnp.where(cross[..., a, None], mul(W[..., a, :], C[..., a, :][BT]), W[..., a, :]) for a in range(4)], -2)


def squares(W):
    return jnp.stack([mul(mul(W[..., a, :], roll(W[..., c, :], a)), con(mul(W[..., c, :], roll(W[..., a, :], c)))) for a, c in PL], -2)


def action(b, C):
    q = squares(field(b, C)) - jnp.array([1., 0, 0, 0])
    return (q * q).sum() / 2


def averages(b, C):
    """Im(V_f C_f^-1)"""
    W = field(b, C)
    at = lambda f, z: f[tuple(slice(1 + z[i], None, 3) for i in range(4))]
    out = {(0, 0, 0, 0): jnp.broadcast_to(jnp.array([1., 0, 0, 0]), (LB,) * 4 + (4,))}
    for z in sorted(sites, key=lambda z: sum(map(abs, z))):
        k = [a for a in range(4) if z[a]]
        if k:
            v = 0
            for a in k:
                p = tuple(z[j] - (z[a] if j == a else 0) for j in range(4))
                v = v + mul(out[p], at(W[..., a, :], p) if z[a] > 0 else con(at(W[..., a, :], z)))
            out[z] = v / len(k)
    V = []
    for a in range(4):
        T = mul(mul(W[..., a, :], roll(W[..., a, :], a)), roll(W[..., a, :], a, 2))
        V.append(mul(sum(mul(mul(out[z], at(T, z)), con(jnp.roll(out[z], -1, axis=a))) for z in sites) / 81, con(C[..., a, :]))[..., 1:])
    return jnp.stack(V, -2)


links = [(p, a) for p in sites for a in range(4) if p[a] < 1]
G = np.zeros((216, 81))
for i, (p, a) in enumerate(links):
    G[i, sites.index(p)] -= 1
    G[i, sites.index(tuple(p[j] + (j == a) for j in range(4)))] += 1
P = jnp.array(np.eye(216) - G @ np.linalg.pinv(G))
IX = np.array([[tuple(np.array(bk) * 3 + 1 + np.array(p)) + (a,) for p, a in links] for bk in product(range(LB), repeat=4)])
IX = tuple(IX[..., i] for i in range(5))


def proj(f):
    f = f.at[IX].set(jnp.einsum('ij,bjc->bic', P, f[IX]))
    cols = []
    for a in range(4):
        m = jnp.zeros((LB,) * 4 + (3,)).at[BT].add(f[..., a, :] * cross[..., a, None])
        cols.append(f[..., a, :] - cross[..., a, None] * m[BT] / 27)
    return jnp.stack(cols, -2)


def curl(b):
    return jnp.stack([b[..., a, :] + roll(b[..., c, :], a) - roll(b[..., a, :], c) - b[..., c, :] for a, c in PL], -2)


curlT = jax.linear_transpose(curl, jnp.zeros((n,) * 4 + (4, 3)))
H = jax.jit(lambda b: proj(curlT(curl(proj(b)))[0]))


def cg(r):
    x = jnp.zeros_like(r)
    p, rr = r, (r * r).sum()
    r0 = rr
    for _ in range(200):
        q = H(p)
        al = rr / (p * q).sum()
        x, r = x + al * p, r - al * q
        new = (r * r).sum()
        if new < 1e-24 * r0:
            break
        p, rr = r + new / rr * p, new
    return x


dS = jax.jit(jax.grad(action))
JT = jax.jit(lambda b, C, mu: jax.grad(lambda c: (averages(c, C) * mu).sum())(b))
avg = jax.jit(averages)


def turn(C):
    """frames: the comparison field has the coarse field on the crossing links, so the flat curl is right only up to the coarse angles; good enough for a preconditioner when C is close to 1"""
    return C


def solve(C):
    b = jnp.zeros((n,) * 4 + (4, 3))
    for it in range(60):
        for _ in range(4):                                            # the averages: shift the crossing links
            e = avg(b, C)
            b = jnp.stack([b[..., a, :] - cross[..., a, None] * e[..., a, :][BT] for a in range(4)], -2)
        r = dS(b, C)
        mu = jnp.stack([jnp.zeros((LB,) * 4 + (3,)).at[BT].add(r[..., a, :] * cross[..., a, None]) for a in range(4)], -2)
        r = r - JT(b, C, mu)
        for _ in range(3):
            m2 = jnp.stack([jnp.zeros((LB,) * 4 + (3,)).at[BT].add(r[..., a, :] * cross[..., a, None]) for a in range(4)], -2)
            r = r - JT(b, C, m2)
        res = float(jnp.abs(r).max())
        if res < 1e-15:
            break
        b = b - cg(proj(r))
    return b, res, float(jnp.abs(avg(b, C)).max())


CP = [(a, c) for a, c in PL]


def coarse(kind, d):
    """coarse links e^A with A small (the gauge of the comparison does not matter for the action); random, or one colour with signs taken from a response"""
    A = rng.normal(size=(LB,) * 4 + (4, 3))
    if kind == 1:                                                     # one colour: a coarse flux that alternates
        A = np.zeros_like(A)
        x = np.indices((LB,) * 4)
        A[..., 1, 0] = (-1.) ** x[0] * (-1.) ** x[2]
        A[..., 0, 0] = .5 * (-1.) ** x[1]
    if kind == 2:                                                     # one link only
        A = np.zeros_like(A)
        A[0, 0, 0, 0, 0] = (1, 0, 0)
    f = lambda A: jnp.stack([mul(mul(ex(A)[..., a, :], jnp.roll(ex(A)[..., c, :], -1, axis=a)), con(mul(ex(A)[..., c, :], jnp.roll(ex(A)[..., a, :], -1, axis=c)))) for a, c in PL], -2)
    for _ in range(6):
        A = A * d / float(jnp.linalg.norm(lg(f(jnp.array(A))), axis=-1).max())
    return ex(jnp.array(A))


if __name__ == "__main__":
    d = 1 / INV
    top = np.zeros(9)
    for trial in range(TRIALS):
        C = coarse(trial % 3, d)
        b, res, con_ = solve(C)
        b = b - 0
        ang = np.linalg.norm(np.asarray(lg(squares(field(b, C)))), axis=-1)
        by = np.array([ang[kind_s == k].max() / d for k in range(9)])
        lk = np.linalg.norm(np.asarray(b), axis=-1)
        bl = np.array([lk[kind_l == k].max() / d for k in range(8)])
        top = np.maximum(top, by)
        print("trial %d: force %.0e averages %.0e; squares / coarse angle: %s; links: %s" % (trial, res, con_, " ".join("%.3f" % v for v in by), " ".join("%.3f" % v for v in bl)), flush=True)
    print("largest           ", " ".join("%.3f" % v for v in top))
