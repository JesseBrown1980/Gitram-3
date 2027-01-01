#!/usr/bin/env python3
"""Runs the two programs of Draft 9, compares them with the stored outputs and with each other, and tries damaged copies.
Both programs take the price of a bad block from the two programs of Draft 7 (Review 144), with other constants.  The curvature with weights is the same formula in both; squares, paths, sinh and the cut are computed with different methods.
A damaged copy has to be refused, or one of the eleven common numbers has to leave the value of the other program by more than three parts in a hundred.
usage: python3 -B test_decay.py [--write]"""
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
GOOD = {"decay146.py": "PASS", "own146.py": "ACCEPTED"}
BAD = [
    ("decay146.py", "BENT = 10 ** 5 ", "BENT = 5 * 10 ** 4 ", "bad squares from a larger angle"),
    ("decay146.py", "RATE = 25 ", "RATE = 20 ", "decay in 20 blocks"),
    ("decay146.py", "POWER = 22\n", "POWER = 21\n", "smaller coupling constant beta"),
    ("decay146.py", "COARSE = 10 ** 10 ", "COARSE = 3 * 10 ** 9 ", "coarse field too rough"),
    ("decay146.py", "CUT = 1500 ", "CUT = 900 ", "the repair cut too early"),
    ("decay146.py", "WALL_IN, WALL_CROSS = (16, 10 ** 6), (63, 10 ** 6)", "WALL_IN, WALL_CROSS = (16, 10 ** 6), (59, 10 ** 6)", "K smaller than the good fields"),
    ("decay146.py", "TIMES = 300 ", "TIMES = 200 ", "upper bound of the curvature too small"),
    ("decay146.py", "c = 12 * (four_k + four_f)", "c = 12 * four_f", "corner squares left out"),
    ("decay146.py", "push = x(54 * bend_k + 108 * bend_f,", "push = x(0 * bend_k + 0 * bend_f,", "force on the shifts left out"),
    ("decay146.py", "sh_c = x(grow - low(mu), grow - low(mu)) // 2 + 1", "sh_c = x(grow - T, grow - T) // 2 + 1", "weights at a corner too small"),
    ("decay146.py", "th_s, th_f, th_k = 4 * li, 2 * li + 2 * bc, 4 * bc + dC", "th_s, th_f, th_k = 4 * li, 4 * li, 4 * li", "angles on K too small"),
    ("own146.py", "BAD, ROUGH, SMEAR, NINES, LENGTH, PRICE, STOP = 10 ** 5,", "BAD, ROUGH, SMEAR, NINES, LENGTH, PRICE, STOP = 5 * 10 ** 4,", "bad squares from a larger angle"),
    ("own146.py", "10 ** 12, 22, 25, 3", "10 ** 12, 22, 20, 3", "decay in 20 blocks"),
    ("own146.py", "10 ** 12, 22, 25, 3", "10 ** 12, 21, 25, 3", "smaller coupling constant beta"),
    ("own146.py", "3 * 10 ** 10, 1500", "3 * 10 ** 10, 900", "the repair cut too early"),
    ("own146.py", "inner, outer = fr(16, 10 ** 6), fr(63, 10 ** 6)", "inner, outer = fr(15, 10 ** 6), fr(63, 10 ** 6)", "K smaller than the good fields"),
    ("own146.py", "term = mul(term, 2 * s, 2 * s)", "term = mul(term, s, s)", "sinh of half the angle"),
    ("own146.py", "push = mul(54 * bend[4] + 108 * bend[2],", "push = mul(54 * bend[2],", "force on the shifts too small"),
    ("own146.py", "out.append(len(corners))", "out.append(min(2, len(corners)))", "corner squares taken for face squares"),
    ("own146.py", "+ 8 * mul(c, Q_INSIDE)", "+ 1 * mul(c, Q_INSIDE)", "one face for each block"),
]


def run(path):
    p = subprocess.run([sys.executable, "-I", "-B", str(path)], capture_output=True, text=True)
    if p.returncode < 0 or "MemoryError" in p.stderr:
        raise SystemExit("a program was killed: " + str(path))
    return p.returncode, p.stdout


def value(t):
    """a printed number times 10^12"""
    a, _, e = t.strip(",;:()").partition("*10^")
    whole, _, part = a.partition(".")
    k = 12 - len(part) + int(e or 0)
    return int(whole + part) * 10 ** k if k >= 0 else int(whole + part) // 10 ** -k


def common(out):
    """links near good blocks (2); lost by bending (2) and weights (2); left (2); floor; upper bound; exponent"""
    rows = out.split("\n")
    first = lambda *keys: [t for t in rows if any(t.startswith(k) for k in keys)][0]
    dotted = lambda t: [v for v in t.replace(",", " ").replace(";", " ").split() if "." in v and v[0].isdigit()]
    near = dotted(first("links near good blocks", "K: internal"))
    near = near[:2] if out.startswith("price of a bad block:\n") else near[-2:]
    lost = dotted(first("lost:", "curvature:"))
    return [value(v) for v in near + lost[:4] + lost[6:8] + dotted(first("floor"))[:1] + dotted(first("upper bound"))[:1] + dotted(first("exponent of a bad block"))[:1]]


failures, seen = 0, {}
for name, word in GOOD.items():
    code, out = run(HERE / name)
    store = HERE / ("EXPECTED-" + name[:-3] + ".txt")
    if "--write" in sys.argv:
        store.write_text(out)
    ok = code == 0 and out.rstrip("\n").split("\n")[-1] == word and store.read_text() == out
    failures += not ok
    seen[name] = common(out) if ok else []
    print(name, "accepts, output as stored" if ok else "FAILS")
a, b = seen["decay146.py"], seen["own146.py"]
close = lambda p, q: len(p) == len(q) == 11 and all(100 * abs(s - t) <= 3 * max(s, t) for s, t in zip(p, q))
failures += not close(a, b)
print("eleven numbers of both programs", "equal to three parts in a hundred" if close(a, b) else "DIFFERENT %s %s" % (a, b))
with tempfile.TemporaryDirectory() as tmp:
    for i, (name, old, new, what) in enumerate(BAD):
        text = (HERE / name).read_text()
        if text.count(old) != 1:
            print("damage does not apply:", old)
            failures += 1
            continue
        path = Path(tmp) / ("%d_%s" % (i, name))
        path.write_text(text.replace(old, new).replace("HERE = Path(__file__).resolve().parent\n", "HERE = Path(%r)\n" % str(HERE)).replace("FOLDER = Path(__file__).resolve().parent.parent", "FOLDER = Path(%r)" % str(HERE.parent)))
        code, out = run(path)
        other = seen["own146.py" if name == "decay146.py" else "decay146.py"]
        state = "refused" if code else "a number leaves the other program" if not close(common(out), other) else "NOT NOTICED"
        failures += state == "NOT NOTICED"
        print("%-12s %-45s %s" % (name, what, state), flush=True)
print("damaged copies", len(BAD), "failures", failures)
sys.exit(failures > 0)
