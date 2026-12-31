#!/usr/bin/env python3
"""Second program for the constants of single links and squares in one window.  It shares no code and no matrix with kappa.py.

The window matrix comes from the second window program (recon139.py), which builds it another way.  Let H = G - D - reserve.  First H >= e is tested with the
elimination of that program, in the opposite order.  Then an approximate inverse X is found (fixed point, not trusted).  For x = X v and r = v - H x

    v^T H^(-1) v  =  2 v.x - x^T H x + r^T H^(-1) r  <=  2 v.x - x^T H x + |r|^2 / e ,

where the right side is computed exactly.  usage: python3 -I -B own_kappa.py RECON_PROGRAM TABLE ANGLE DI DC > file      (DI, DC in units of 10^-4)
The candidates of the splittings are tested by the window program itself, not here."""
import sys
from operator import mul
from types import ModuleType

path, table, angle, di, dc = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5])
sys.argv = [path, table, angle]
P = ModuleType("second")
exec(compile(open(path, encoding="utf-8").read(), path, "exec"), P.__dict__)
U, M = P.U, P.M
decide = P.positive
kept = []


def keep(entry, n, reserve):
    rows = [entry(i) for i in range(n)]
    kept.append(([[rows[max(a, b)][min(a, b)] for b in range(n - 1, -1, -1)] for a in range(n - 1, -1, -1)], reserve))
    return True


proof = P.Proof(table)
proof.hermitian_ok = proof.pair_ok = lambda *a: True
P.positive = keep
sys.stdout, screen = sys.stderr, sys.stdout
proof.run(0)
sys.stdout = screen
P.positive = decide
(G, reserve), = kept
if len(G) != 459 or any(G[i][j] != G[j][i] for i in range(M) for j in range(i)):
    raise ValueError("window matrix")
E = 2000000                                                           # e = E / U
H = [r[:] for r in G]
for i in range(M):
    H[i][i] -= (dc if P.MID[i] else di) * (U // 10 ** 4) + reserve
if not decide(lambda n: H[n][:n + 1], M, E):                          # H - e >= 0
    raise ValueError("the budgets are too large")

ONE = 10 ** 18
a = [[t * (ONE // U) for t in r] + [ONE if i == j else 0 for j in range(M)] for i, r in enumerate(H)]
for k in range(M):                                                    # Gauss-Jordan in fixed point; nothing is assumed about its errors
    p = a[k][k]
    top = [t * ONE // p for t in a[k]]
    a[k] = top
    for i in range(M):
        f = a[i][k]
        if i != k and f:
            a[i] = [s - f * t // ONE for s, t in zip(a[i], top)]
X = [r[M:] for r in a]                                                # X H = 1 nearly, over ONE


def bound(v):
    """upper bound of v^T H^(-1) v, times 10^6, rounded up; v sparse with entries +-1"""
    x = [sum(s * X[j][i] for j, s in v) for i in range(M)]            # over ONE
    hx = [sum(map(mul, r, x)) for r in H]                             # over ONE U
    rest = [-t for t in hx]
    for j, s in v:
        rest[j] += s * ONE * U
    top = 2 * sum(s * x[j] for j, s in v) * ONE * U - sum(map(mul, x, hx))            # over ONE^2 U
    # |r|^2 / e = (sum rest^2 / (ONE U)^2) U / E = sum rest^2 / (ONE^2 U E)
    total = top * E + sum(map(mul, rest, rest))                       # over ONE^2 U E
    return -((-total * 10 ** 6) // (ONE * ONE * U * E))


print("budgets|%d %d" % (di, dc))
for i, (x, axis) in enumerate(P.EDGE):
    print("link|%d %d %d %d|%d|%d" % (tuple(x) + (axis, bound([(i, 1)]))))
for x, i, j in P.FACE:
    xi, xj = [tuple(t + (k == q) for k, t in enumerate(x)) for q in (i, j)]
    x = tuple(x)
    v = [(P.NR[x, i], 1), (P.NR[xi, j], 1), (P.NR[xj, i], -1), (P.NR[x, j], -1)]
    print("square|%d %d %d %d|%d %d|%d" % (x + (i, j, bound(v))))
print("end|%d %d" % (M, len(P.FACE)))
