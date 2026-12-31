#!/usr/bin/env python3
"""Fluctuation constants of single links and squares inside one certified window, in whole numbers.

G is the window matrix of a table (lower bound of the window form).  D = diag(d_i on internal, d_c on crossing links) is kept back for the losses of the
nonlinear estimates.  For every link and every square, with v its coordinate or its flat curl, the program finds an upper bound k of v^T (G - D)^(-1) v, so that

    x^T G x  >=  x^T D x  +  (v.x)^2 / k .

One factor L L^T of the matrix is computed with its exact remainder; then L y = v is solved with an exact residual rho:
(v.x)^2 <= (|y|^2 + |rho|^2 / e) (|L^T x|^2 + e |x|^2).
usage: python3 -I -B kappa.py WINDOW_PROGRAM TABLE ANGLE DI DC > file      (DI, DC in units of 10^-4)
The splittings themselves are tested by the window program, not here."""
import importlib.util
import sys
from math import isqrt
from operator import mul

prog, table, angle, di, dc = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5])
sys.dont_write_bytecode = True
sys.argv = [prog, table, angle]
spec = importlib.util.spec_from_file_location("window", prog)
w = importlib.util.module_from_spec(spec)
spec.loader.exec_module(w)
UNIT, N = w.UNIT, w.N
LIFT = 2 ** 24
RESERVE = 1000000                                 # rounding of G, as in the window test: ROOM["window"] over UNIT
EPS = 1000000                                     # e = EPS / UNIT = 10^-5
S = 10 ** 24


def need(ok, what):
    if not ok:
        raise ValueError(what)


need(w.ROOM["window"] == RESERVE, "reserve")
t = w.read_table(table)
m = w.Model(t)
plaq, pairs = [], []
for k, (r, images, stab) in enumerate(m.orbits):
    group = [m.group[g] for g in stab]
    plaq.append(w.splitting(group, w.ints(t["scale plaquette %d" % k]), t["plaquette %d" % k]))
    pairs.append(w.splitting(group, w.ints(t["scale pair %d" % k]), t["pair %d" % k]))
g = m.window(plaq, w.splitting(m.group, w.ints(t["scale multiplier"]), t["multiplier"]), pairs)
cross = [bool(c) for c in w.CROSS]
need(sum(cross) == 27 and N == 459, "window")
low, piv, room = [], [], [0] * N
for i in range(N):
    row = []
    for j in range(i):
        x = g[i][j] * LIFT - sum(map(mul, row, low[j]))
        u = w.near(x, piv[j])
        row.append(u)
        e = abs(x - u * piv[j])
        room[i] += e
        room[j] += e
    d = (g[i][i] - (dc if cross[i] else di) * (UNIT // 10 ** 4) - RESERVE - 2 * EPS) * LIFT - sum(map(mul, row, row))
    need(d > 0, "the budgets are too large")
    p = isqrt(d)
    room[i] += d - p * p
    piv.append(p)
    low.append(row)
need(max(room) <= EPS * LIFT, "remainder")        # G - D >= L L^T / (UNIT LIFT) + e


def bound(v):
    """upper bound of v^T (G - D)^(-1) v, times 10^6"""
    y = []
    for i in range(N):
        y.append(w.near(v.get(i, 0) * S - sum(map(mul, low[i], y)), piv[i]))
    rest = [v.get(i, 0) * S - sum(map(mul, low[i], y)) - piv[i] * y[i] for i in range(N)]
    a = sum(map(mul, y, y)) * UNIT * LIFT
    b = sum(map(mul, rest, rest)) * UNIT
    return w.up(a * EPS * 10 ** 6 + b * 10 ** 6, EPS * S * S)


print("budgets|%d %d" % (di, dc))
where = {l: i for i, l in enumerate(w.LINKS)}
for i, (x, a) in enumerate(w.LINKS):
    print("link|%d %d %d %d|%d|%d" % (x + (a, bound({i: 1}))))
for x, a, b in w.SQUARES:
    v = {where[x, a]: 1, where[w.move(x, a), b]: 1, where[w.move(x, b), a]: -1, where[x, b]: -1}
    print("square|%d %d %d %d|%d %d|%d" % (x + (a, b, bound(v))))
print("end|%d %d" % (N, len(w.SQUARES)))
