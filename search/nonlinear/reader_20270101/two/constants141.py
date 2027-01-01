#!/usr/bin/env python3
"""Review 141: the constants of Review 140 by class of link and square, whole numbers over 10^12, rounded up, from the first constants program (background angle 1/360; every bound also holds for smaller angles).
A copy of tests/review140/set140.py, whose digest is tested, gets the lines below added at its end and runs as a child process.
usage: python3 -I -B constants141.py REPOSITORY > constants.txt"""
import hashlib
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(sys.argv[1]).resolve()
PROGRAM, DIGEST = ROOT / "tests" / "review140" / "set140.py", "87e8dc96bd8bdff1e1cade0b52a4e0eefe99673a0ceb7808a823f6514260b4af"
RECEIPT = ROOT / "docs" / "certificate-atlas" / "EXPECTED-YM4-R140-WINDOW-20261231.hbp"
TAIL = r'''
T = 10 ** 12
up = {}


def put(k, v):
    v = v.up(T)
    up[k] = max(up.get(k, 0), v)


for (x, a), c in zip(LINKS, C_IN):
    put("i%d" % sum(abs(x[j]) for j in range(4) if j != a), c)
cross = [k for k in KAPPAS if k[1] == 0 and k[0][0] == 1]
need(len(cross) == len(C_CR) == 27, "crossing links")
for (x, a), c in zip(cross, C_CR):
    put("c%d" % sum(map(abs, x[1:])), c)
i = 0
for (x, a, b) in SQUARES:
    if a == 0 and x[0] == 1:
        put("f%d" % sum(abs(x[j]) for j in (1, 2, 3) if j != b), FACE_SQ[i] * FACE_SQ[i])
        i += 1
i = 0
for x in BLOCK:
    for a in range(4):
        for b in range(a + 1, 4):
            if x[a] < 1 and x[b] < 1:
                put("s%d" % sum(abs(x[j]) for j in range(4) if j not in (a, b)), BLOCK_SQ[i] * BLOCK_SQ[i])
                i += 1
need(i == 216, "squares inside a block")
for j in range(3):
    put("k%d" % j, CORNER * CORNER)
put("X", X)
put("Y", Y)
put("INVALPHA", Q(1).over(alpha))
put("LOOSE", LOOSE)
put("SC", SC)
put("YF", YF)
# the gradient of log det of one block: 3 (105/100) (|C_x| + |C_y|), C <= |K| + q/(1-q) max|K|, |K_x| + |K_y| <= 1 (resistance of one link)
U = UNIT
q = Q(max(sum(a + (Q(11, 10) * X * b).up(1) for a, b in zip(r, s)) for r, s in zip(KE, KP)), U)
need(q < 1, "block operator")
top = Q(max(max(r) for r in ABSK), U)
ends = max(sum(ABSK[p][l] for p in ENDS[l]) for l in range(216))
put("BLOCKGRAD", 3 * Q(105, 100) * (Q(ends, U) + 2 * top * q.over(1 - q)))
put("INVMEAN", Q(1).over(1 - 2 * small(Q(101, 100) * d)[0]))
need(102 * LAMBDA <= 1, "the factor 101/100 of response141.c for 1/(1 - Lambda)")
for k in sorted(up):
    print(k, up[k])
'''

source = PROGRAM.read_bytes()
if hashlib.sha256(source).hexdigest() != DIGEST:
    raise SystemExit("set140.py is not the merged program")
with tempfile.TemporaryDirectory() as folder:
    copy = Path(folder) / "copy.py"
    copy.write_bytes(source + TAIL.encode())
    run = subprocess.run([sys.executable, "-I", "-B", str(copy), str(RECEIPT)], capture_output=True, text=True)
rows = run.stdout.split("\n")
if run.returncode or "PASS" not in rows:
    raise SystemExit("the merged program does not accept: " + run.stderr[-200:])
sys.stdout.write("\n".join(rows[rows.index("PASS") + 1:]))
