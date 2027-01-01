#!/usr/bin/env python3
"""Floating point, a test and not evidence: second derivative of the action in the coordinates (b, x, v) of Draft 9 on SU(2) fields at the walls of K, against the bounds of section 4.
Directions: random, and nearly the softest ones of the flat lattice.  The walls can be enlarged by a factor to see where the curvature is lost.
usage: python3 curvature.py [factor] [trials]"""
import sys
from pathlib import Path
import numpy as np
FACTOR, ROUNDS = float(sys.argv[1]) if len(sys.argv) > 1 else 1., int(sys.argv[2]) if len(sys.argv) > 2 else 4
sys.argv = ["x", "3"]
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "full" / "exploration"))
from repair_test import *
li, lc = 1.6e-5 * FACTOR, 6.3e-5 * FACTOR
inner = ~cross


def at_wall(f):
    """a field of the slice, every link of it scaled as a whole so that the largest inner and crossing links touch the walls"""
    f = into_slice(f)
    h = np.linalg.norm(f, axis=-1)
    return np.where(cross[..., None], f * lc / h[cross].max(), f * li / h[inner].max())


def action(b, v, C):
    W = field(b, shift(b, v, C), C)[0]
    return ((squares(W) - np.array([1., 0, 0, 0])) ** 2).sum((-1, -2)) / 2


def curl(b):
    return np.stack([b[..., a, :] + roll(b[..., c, :], a) - roll(b[..., a, :], c) - b[..., c, :] for a, c in PL], -2)


def soft(f, steps=60):
    """towards the softest direction: gradient descent of the curl for fixed size"""
    f = into_slice(f)
    for _ in range(steps):
        F = curl(f)
        g = np.zeros_like(f)
        for i, (a, c) in enumerate(PL):
            g[..., a, :] += F[..., i, :] - np.roll(F[..., i, :], 1, axis=c)
            g[..., c, :] += np.roll(F[..., i, :], 1, axis=a) - F[..., i, :]
        f = into_slice(f - g / 12)
        f /= np.sqrt((f ** 2).sum())
    return f


for trial in range(ROUNDS):
    C = ex(3e-11 * rng.normal(size=(LB,) * 4 + (4, 3)))               # no random gauge here: the soft directions are those of the flat curl
    b = at_wall(rng.normal(size=(n,) * 4 + (4, 3)) if trial % 2 == 0 else np.sin(2 * np.pi * (g[(1, 2, 3, 0), ...].transpose(1, 2, 3, 4, 0)[..., None] / n + np.array([0, .3, .6]))))
    v = np.zeros((LB,) * 4 + (4, 3))
    for kind in ("random", "soft"):
        w = into_slice(rng.normal(size=b.shape))
        if kind == "soft":
            w = soft(w)
        w /= np.linalg.norm(w, axis=-1).max()
        t = .2 * li
        s0, sp, sm = action(b, v, C), action(b + t * w, v, C), action(b - t * w, v, C)
        d2 = ((sp - s0) + (sm - s0)).sum() / t ** 2
        F = (curl(w) ** 2).sum(-1)
        k = np.stack([1 * cross[..., a] + cross[..., c] for a, c in PL], -1)
        print("trial %d %-6s: second derivative / sum of squares of the links %.4f (used: 0.1); / curl inside and between %.4f (proved at the walls: 0.79 and 0.94 without weights); flat value %.4f" % (trial, kind, d2 / (w ** 2).sum(), d2 / F[k < 2].sum(), F.sum() / (w ** 2).sum()), flush=True)
