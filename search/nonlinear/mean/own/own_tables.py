#!/usr/bin/env python3
"""Draft 4, second program, part 1: constants by class and two tables of the grounded block, from the second constants program of Review 140.
It runs tests/review140/own140.py and reads its variables.   usage: python3 -B own_tables.py REPOSITORY_4D OUTPUT
Output: lines CONST name p (over 10^15, rounded up), ABSK site link p (|(B*B)^-1 B*| over 10^15, up), GREEN site site p (2^-40, nearest)."""
import contextlib
import io
import sys

repo, target = sys.argv[1:3]
sys.argv = ["own140", repo + "/docs/certificate-atlas/EXPECTED-YM4-R140-RECON-20261231.hbp"]
v, said = {"__name__": "own140"}, io.StringIO()
with contextlib.redirect_stdout(said):
    exec(compile(open(repo + "/tests/review140/own140.py", encoding="utf-8").read(), "own140", "exec"), v)
if not said.getvalue().rstrip().split("\n")[-1].startswith("ACCEPTED: links 1/173, squares 1/205, background 1/360, beta 4782969"):
    raise SystemExit("own140 does not accept")
ONE = v["FINE"]
times, share, root, fixed = v["times"], v["share"], v["root"], v["fixed"]
out = {}


def keep(name, value):
    out[name] = max(out.get(name, 0), value)


nonzero = lambda x, skip: sum(1 for j in range(4) if j not in skip and x[j])
for (x, a), t in zip(v["links"], v["c_in"]):
    keep("i%d" % nonzero(x, (a,)), t)
for (x, a), t in zip(v["cross"], v["c_out"]):
    keep("c%d" % nonzero(x, (0,)), t)
n = 0
for sq in v["square_k"]:
    if any(e in v["cross"] for e in sq):
        directions = {a for _, a in sq}
        keep("f%d" % nonzero(min(x for x, _ in sq), directions), times(v["at_face"][n], v["at_face"][n]))
        n += 1
n = 0
for y, a in v["links"]:
    for b in range(a + 1, 4):
        if y[b] < 1:
            keep("s%d" % nonzero(y, (a, b)), times(v["inside"][n], v["inside"][n]))
            n += 1
for j in range(3):
    keep("k%d" % j, times(v["at_corner"], v["at_corner"]))
keep("CAP", v["X"])
keep("IALPHA", v["ia"])
keep("SLACK", v["slack"])
keep("ROUT", v["r_out"])
keep("YONE", v["y_one"])
keep("LAMBDA", v["lam"])
keep("IMEAN", share(ONE, ONE - 2 * v["far_e"]))
# gradient of log det of one block: three colours, derivative of 1/J at most 105/100, resistance of a link, errors of the block operator
err = max(sum(v["again"][i]) + times(fixed(11, 10), v["X"], sum(v["plain"][i])) for i in range(80))
big = max(max(r) for r in v["K"])
resistance = max(sum(v["K"][p][l] for p in v["tips"][l]) for l in range(216))
keep("BLOCK", 3 * times(fixed(105, 100), resistance + 2 * times(big, share(err, ONE - err))))
green, det = v["bareiss"](v["normal"], [[int(i == j) for j in range(80)] for i in range(80)])
with open(target, "w", encoding="utf-8") as f:
    for k in sorted(out):
        f.write("CONST %s %d\n" % (k, out[k]))
    for i in range(80):
        for l in range(216):
            f.write("ABSK %d %d %d\n" % (i, l, v["K"][i][l]))
    for i in range(80):
        for j in range(80):
            f.write("GREEN %d %d %d\n" % (i, j, (2 * green[i][j] * 2 ** 40 + det) // (2 * det)))
    f.write("DONE\n")
