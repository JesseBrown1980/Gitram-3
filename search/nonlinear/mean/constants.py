#!/usr/bin/env python3
"""Draft 4: the constants of Review 140 by class of link and square, as whole numbers over 10^12, rounded up.
It runs the merged program tests/review140/set140.py (background angle 1/360) and reads its variables; every bound also holds for smaller background angles.
usage: python3 -B constants.py REPOSITORY_4D > constants.txt"""
import contextlib
import io
import sys

ROOT = sys.argv[1]
sys.argv = ["set140", ROOT + "/docs/certificate-atlas/EXPECTED-YM4-R140-WINDOW-20261231.hbp"]
SRC = open(ROOT + "/tests/review140/set140.py", encoding="utf-8").read()
g, out = {"__name__": "set140"}, io.StringIO()
with contextlib.redirect_stdout(out):
    exec(compile(SRC, "set140", "exec"), g)
assert out.getvalue().rstrip().endswith("PASS") and (g["B_"], g["RR"], g["RS"], g["BETA"]) == (360, 173, 205, 9 ** 7)
Q, T = g["Q"], 10 ** 12
up = {}


def put(k, v):
    v = v.up(T)
    up[k] = max(up.get(k, 0), v)


for (x, a), c in zip(g["LINKS"], g["C_IN"]):
    put("i%d" % sum(abs(x[j]) for j in range(4) if j != a), c)
cross = [k for k in g["KAPPAS"] if k[1] == 0 and k[0][0] == 1]
assert len(cross) == len(g["C_CR"]) == 27
for (x, a), c in zip(cross, g["C_CR"]):
    put("c%d" % sum(map(abs, x[1:])), c)
i = 0
for (x, a, b) in g["SQUARES"]:
    if a == 0 and x[0] == 1:
        put("f%d" % sum(abs(x[j]) for j in (1, 2, 3) if j != b), g["FACE_SQ"][i] * g["FACE_SQ"][i])
        i += 1
i = 0
for x in g["BLOCK"]:
    for a in range(4):
        for b in range(a + 1, 4):
            if x[a] < 1 and x[b] < 1:
                put("s%d" % sum(abs(x[j]) for j in range(4) if j not in (a, b)), g["BLOCK_SQ"][i] * g["BLOCK_SQ"][i])
                i += 1
assert i == 216
for j in range(3):
    put("k%d" % j, g["CORNER"] * g["CORNER"])
put("X", g["X"])
put("Y", g["Y"])
put("INVALPHA", Q(1).over(g["alpha"]))
put("LOOSE", g["LOOSE"])
put("SC", g["SC"])
put("YF", g["YF"])
# the gradient of log det of one block: 3 (105/100) (|C_x| + |C_y|), C <= |K| + q/(1-q) max|K|, |K_x| + |K_y| <= 1 (resistance of one link)
KE, KP, ABSK, U = g["KE"], g["KP"], g["ABSK"], g["UNIT"]
q = Q(max(sum(a + (Q(11, 10) * g["X"] * b).up(1) for a, b in zip(r, s)) for r, s in zip(KE, KP)), U)
assert q < 1
top = Q(max(max(r) for r in ABSK), U)
ends = max(sum(ABSK[p][l] for p in g["ENDS"][l]) for l in range(216))
put("BLOCKGRAD", 3 * Q(105, 100) * (Q(ends, U) + 2 * top * q.over(1 - q)))
put("INVMEAN", Q(1).over(1 - 2 * g["small"](Q(101, 100) * g["d"])[0]))
assert 102 * g["LAMBDA"] <= 1                              # the factor 101/100 of response.c for 1/(1 - Lambda)
for k in sorted(up):
    print(k, up[k])
