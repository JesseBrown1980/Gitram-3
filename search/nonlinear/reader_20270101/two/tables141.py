#!/usr/bin/env python3
"""Review 141: constants by class over 10^15 (rounded up) and two tables of the grounded block, from the second constants program of Review 140:
CONST name p; ABSK site link p, |(B*B)^-1 B*| over 10^15, up; GREEN site site p, (B*B)^-1 in units 2^-40, nearest.
A copy of tests/review140/own140.py, whose digest is tested, gets the lines below added at its end and runs as a child process.
usage: python3 -I -B tables141.py REPOSITORY > TABLES"""
import hashlib
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(sys.argv[1]).resolve()
PROGRAM, DIGEST = ROOT / "tests" / "review140" / "own140.py", "647eb5d092989cbfa90952b8ac317027a7004a18213acbaea7ce068fce5443af"
RECEIPT = ROOT / "docs" / "certificate-atlas" / "EXPECTED-YM4-R140-RECON-20261231.hbp"
TAIL = r'''
ONE = FINE
kept = {}


def keep(name, value):
    kept[name] = max(kept.get(name, 0), value)


nonzero = lambda x, skip: sum(1 for j in range(4) if j not in skip and x[j])
for (x, a), t in zip(links, c_in):
    keep("i%d" % nonzero(x, (a,)), t)
for (x, a), t in zip(cross, c_out):
    keep("c%d" % nonzero(x, (0,)), t)
n = 0
for sq in square_k:
    if any(e in cross for e in sq):
        directions = {a for _, a in sq}
        keep("f%d" % nonzero(min(x for x, _ in sq), directions), times(at_face[n], at_face[n]))
        n += 1
n = 0
for y, a in links:
    for b in range(a + 1, 4):
        if y[b] < 1:
            keep("s%d" % nonzero(y, (a, b)), times(inside[n], inside[n]))
            n += 1
for j in range(3):
    keep("k%d" % j, times(at_corner, at_corner))
keep("CAP", X)
keep("IALPHA", ia)
keep("SLACK", slack)
keep("ROUT", r_out)
keep("YONE", y_one)
keep("LAMBDA", lam)
keep("IMEAN", share(ONE, ONE - 2 * far_e))
# gradient of log det of one block: three colours, derivative of 1/J at most 105/100, resistance of a link, errors of the block operator
err = max(sum(again[i]) + times(fixed(11, 10), X, sum(plain[i])) for i in range(80))
big = max(max(r) for r in K)
resistance = max(sum(K[p][l] for p in tips[l]) for l in range(216))
keep("BLOCK", 3 * times(fixed(105, 100), resistance + 2 * times(big, share(err, ONE - err))))
green, det_ = bareiss(normal, [[int(i == j) for j in range(80)] for i in range(80)])
for k_ in sorted(kept):
    print("CONST", k_, kept[k_])
for i in range(80):
    for l in range(216):
        print("ABSK", i, l, K[i][l])
for i in range(80):
    for j in range(80):
        print("GREEN", i, j, (2 * green[i][j] * 2 ** 40 + det_) // (2 * det_))
print("DONE")
'''

source = PROGRAM.read_bytes()
if hashlib.sha256(source).hexdigest() != DIGEST:
    raise SystemExit("own140.py is not the merged program")
with tempfile.TemporaryDirectory() as folder:
    copy = Path(folder) / "copy.py"
    copy.write_bytes(source + TAIL.encode())
    run = subprocess.run([sys.executable, "-I", "-B", str(copy), str(RECEIPT)], capture_output=True, text=True)
rows = run.stdout.split("\n")
if run.returncode or "ACCEPTED: links 1/173, squares 1/205, background 1/360, beta 4782969" not in rows:
    raise SystemExit("the merged program does not accept: " + run.stderr[-200:])
sys.stdout.write("\n".join(rows[rows.index("ACCEPTED: links 1/173, squares 1/205, background 1/360, beta 4782969") + 1:]))
