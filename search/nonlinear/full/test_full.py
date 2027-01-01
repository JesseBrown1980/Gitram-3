#!/usr/bin/env python3
"""Runs the two programs of Draft 7, compares them with the stored outputs and with each other, and tries damaged copies.
Checked independently: the three quadratic inequalities, the kinds of squares, the paths, the single links, the Jacobian.  The estimates of section 5 are written twice from the same text.
A damaged copy has to be refused, or one of the twelve numbers that both programs print has to leave the value of the other program by more than the allowed part.
usage: python3 -B test_full.py [--write]"""
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
GOOD = {"full144.py": "PASS", "own144.py": "ACCEPTED"}
BAD = [
    ("full144.py", "BENT = 2800 ", "BENT = 2300 ", "bad squares from a larger angle"),
    ("full144.py", "RATE = 35 ", "RATE = 28 ", "weights that fall too fast"),
    ("full144.py", "RATE = 35 ", "RATE = 60 ", "weights that fall too slowly for this coupling"),
    ("full144.py", "POWER = 19\n", "POWER = 18\n", "smaller coupling constant beta"),
    ("full144.py", "COARSE = 333333333 ", "COARSE = 100000000 ", "coarse field too rough"),
    ("full144.py", "F * 100 // 199", "F * 100 // 201", "sum of b^2 below its true value"),
    ("full144.py", "F * 5 // 4", "F * 6 // 5", "weighted sum of b^2 below its true value"),
    ("full144.py", "F * 27 // 10", "F * 26 // 10", "face inequality below its true value"),
    ("full144.py", "(1, 1, -1, -1)", "(1, 1, -1, 1)", "sign in the curl"),
    ("full144.py", "- (F // 20 if", "- (F // 2 if", "lowest eigenvalue of the gradient"),
    ("full144.py", "24 * (SQ_IN + 8 * A2) + x(both", "0 * (SQ_IN + 8 * A2) + x(both", "curvature of the action left out"),
    ("full144.py", "w_cross = 12 * (cc + cf)", "w_cross = 12 * cf", "corner squares left out"),
    ("full144.py", "far = exp(2 * r)", "far = U", "weights of neighbours taken as equal"),
    ("full144.py", "(408 * (c4 - U) + 78", "(0 * (c4 - U) + 78", "Jacobian of the blocks left out"),
    ("full144.py", "exp(r), 54 * SUM1", "exp(r), 486 * SUM1", "more corner squares than there are"),
    ("full144.py", "3 * LOG_ETA * U", "0 * LOG_ETA * U", "cost of the smallest eta left out (reader)"),
    ("full144.py", "DENS = 12 * SUM1 + 8 * SUM1 // 10", "DENS = 0", "change of the densities left out (reader)"),
    ("full144.py", "x(864 * U, q(11, 2), e0, e0)", "0", "squares that touch a bad block left out (reader)"),
    ("full144.py", "x(q(55, 100), r, r))  ", "0)  ", "smaller constant at faces that touch a bad block (reader)"),
    ("own144.py", "ANGLE, COARSE_NUM, COARSE_DEN, STEP, CAP = 2800, 3, 10 ** 9, 35, 1300", "ANGLE, COARSE_NUM, COARSE_DEN, STEP, CAP = 2300, 3, 10 ** 9, 35, 1300", "bad squares from a larger angle"),
    ("own144.py", "STEP, CAP = 2800, 3, 10 ** 9, 35", "STEP, CAP = 2800, 3, 10 ** 9, 28", "weights that fall too fast"),
    ("own144.py", "NINES, PRICE = 10 ** 11, 10 ** 6, 19", "NINES, PRICE = 10 ** 11, 10 ** 6, 18", "smaller coupling constant beta"),
    ("own144.py", "inequality(ONE, 199, 100, 0", "inequality(ONE, 201, 100, 0", "sum of b^2 below its true value"),
    ("own144.py", "inequality(TWO, 100, 51, 270", "inequality(TWO, 100, 51, 260", "face inequality below its true value"),
    ("own144.py", "(1, 1, -1, -1)", "(1, -1, -1, -1)", "sign in the curl"),
    ("own144.py", "net[e] = net.get(e, 0) + s\n", "net[e] = net.get(e, 0) + 1\n", "steps back and forth not cancelled"),
    ("own144.py", "halt(near_one == 864", "halt(near_one == 486", "squares that touch a block miscounted"),
    ("own144.py", "mul(fr(6000001, 10 ** 6), flux)", "mul(fr(5000001, 10 ** 6), flux)", "constant of the crossing links"),
    ("own144.py", "per_cross = 4 * 3 * (corner + side)", "per_cross = 4 * 3 * side", "corner squares left out"),
    ("own144.py", "(408 * count[n] + 78 * faces[n])", "(408 * count[n])", "Jacobian of the faces left out"),
    ("own144.py", "out.append(u[n] + 2 * run)", "out.append(u[n] + run)", "blocks counted on one side only"),
    ("own144.py", "STEP << 40), 40)", "STEP << 40), 39)", "exponential with half the exponent"),
    ("own144.py", "3 * LOG_ETA * T", "0 * LOG_ETA * T", "cost of the smallest eta left out (reader)"),
    ("own144.py", "change = 13 * ALL_B + ALL_F // 10", "change = 0 * ALL_B", "change of the densities left out (reader)"),
    ("own144.py", "near_bad = near_one * mul(fr(11, 2), zero, zero)", "near_bad = 0 * near_one + 1", "squares that touch a bad block left out (reader)"),
]


def run(path):
    p = subprocess.run([sys.executable, "-I", "-B", str(path)], capture_output=True, text=True)
    return p.returncode, p.stdout


def value(t):
    """a printed number times 10^15"""
    a, _, e = t.partition("*10^")
    whole, _, part = a.partition(".")
    shift = 15 - len(part) + int(e or 0)
    return int(whole + part) * 10 ** shift if shift >= 0 else int(whole + part) // 10 ** -shift


def common(name, out):
    """links inside and between; share; angle on the way; action of a bad square; action added; of this near bad blocks; largest square; Jacobian; densities; the block itself; exponent"""
    w = [v.strip(",;:()") for v in out.replace("\n", " \n ").split(" ")]
    if name == "own144.py":
        return [value(t.split()[-1]) for t in out.split("\n") if "*10^" in t.split(" ")[-1]]
    after = lambda *key: value(next(w[i + len(key)] for i in range(len(w)) if tuple(w[i:i + len(key)]) == key and w[i + len(key)][:1].isdigit()))
    return [after("links", "inside"), after("between"), after("weights", "cost"), after("the", "way"), after("bad", "square", ">="), after("averages", "<="), after("a", "bad", "block"), after("field", "<="), after("Jacobian", "<="), after("densities", "<="), after("itself", "<="), after("exponent", "is")]


ALLOWED = [100] * 9 + [10, 100, 1000]                                 # the two programs bound the densities with different methods; the exponent has to agree to one part in a thousand



failures, seen = 0, {}
here = str(HERE.parent.joinpath("coverage", "cover143.py"))
for name, word in GOOD.items():
    code, out = run(HERE / name)
    store = HERE / ("EXPECTED-" + name[:-3] + ".txt")
    if "--write" in sys.argv:
        store.write_text(out)
    ok = code == 0 and out.rstrip("\n").split("\n")[-1] == word and store.read_text() == out
    failures += not ok
    seen[name] = common(name, out)
    print(name, "accepts, output as stored" if ok else "FAILS")
a, b = seen["full144.py"], seen["own144.py"]
close = lambda p, q: len(p) == len(q) == 12 and all(k * abs(s - t) <= max(s, t) for s, t, k in zip(p, q, ALLOWED))
failures += not close(a, b)
print("twelve numbers of both programs", "equal: ten to one part in a hundred, the densities to one in ten, the exponent to one in a thousand" if close(a, b) else "DIFFERENT %s %s" % (a, b))
with tempfile.TemporaryDirectory() as tmp:
    for i, (name, old, new, what) in enumerate(BAD):
        text = (HERE / name).read_text()
        if text.count(old) != 1:
            print("damage does not apply:", old)
            failures += 1
            continue
        path = Path(tmp) / ("%d_%s" % (i, name))
        path.write_text(text.replace(old, new).replace('Path(__file__).resolve().parent.parent / "coverage" / "cover143.py"', 'Path("%s")' % here))
        code, out = run(path)
        other = seen["own144.py" if name == "full144.py" else "full144.py"]
        if code:
            result = "refused"
        elif not close(common(name, out), other):
            result = "a number leaves the other program"
        else:
            result = "NOT NOTICED"
            failures += 1
        print("%-11s %-50s %s" % (name, what, result), flush=True)
print("failures", failures)
sys.exit(failures > 0)
