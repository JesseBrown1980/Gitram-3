#!/usr/bin/env python3
"""Draft 4: average.py accepts the stored responses and refuses damaged ones.   usage: python3 -B test_average.py constants.txt DIRECTORY"""
import os
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
CONST, DIR = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
SOURCE = open(HERE + "/average.py", encoding="utf-8").read()


def run(change=None, const=None, code=None):
    """change = (file, function of the list of rows)"""
    with tempfile.TemporaryDirectory() as tmp:
        shutil.copytree(DIR, tmp + "/r")
        text, src = open(CONST, encoding="utf-8").read(), SOURCE
        if change:
            p = tmp + "/r/" + change[0] + ".txt"
            rows = change[1](open(p, encoding="utf-8").read().split("\n"))
            open(p, "w", encoding="utf-8").write("\n".join(rows))
        if const:
            assert text.count(const[0]) == 1
            text = text.replace(*const)
        if code:
            assert src.count(code[0]) == 1, code[0]
            src = src.replace(*code)
        open(tmp + "/c", "w", encoding="utf-8").write(text)
        open(tmp + "/a.py", "w", encoding="utf-8").write(src)
        r = subprocess.run([sys.executable, "-I", "-B", tmp + "/a.py", tmp + "/c", tmp + "/r"], capture_output=True, text=True)
        return r.returncode == 0 and r.stdout.rstrip().endswith("PASS"), r.stdout, r.stderr.strip().split("\n")[-1]


def scale(key, p, q=1):
    return lambda rows: [key + " " + str(int(t.split()[-1]) * p // q) if t.rsplit(" ", 1)[0] == key else t for t in rows]


ok, out, _ = run()
assert ok
if os.path.exists(HERE + "/EXPECTED-average.txt"):
    assert out == open(HERE + "/EXPECTED-average.txt", encoding="utf-8").read(), "stored output"
CASES = [
    ("a row is missing", dict(change=("c3", lambda r: [t for t in r if not t.startswith("A 7 ")]))),
    ("a row stands twice", dict(change=("c3", lambda r: r[:5] + [r[4]] + r[5:]))),
    ("a negative number", dict(change=("k2", scale("VS", -1)))),
    ("the output was cut", dict(change=("s1", lambda r: r[:60]))),
    ("a response for another background", dict(change=("i0", lambda r: [r[0].replace("B 3000", "B 2000")] + r[1:]))),
    ("a response for another class", dict(change=("i0", lambda r: [r[0].replace("NAME i0", "NAME i1")] + r[1:]))),
    ("feedback of the hardest class on itself four times larger", dict(change=("c3", scale("A 7", 4)))),
    ("violation of the mean conditions ten times larger", dict(change=("c3", scale("VS", 10)))),
    ("multipliers ten times larger", dict(change=("k0", scale("LAM", 10)))),
    ("constant of the hardest link five times larger", dict(const=("c3 2257", "c3 11257"))),
    ("coupling 9^6", dict(code=("9 ** 7, 173", "9 ** 6, 173"))),
    ("one sixteenth and one twenty-second", dict(code=("fr(1, 15 * RR)] * 8 + [fr(1, 20 * RS)", "fr(1, 16 * RR)] * 8 + [fr(1, 22 * RS)"))),
]
bad = 0
for name, kw in CASES:
    ok, _, why = run(**kw)
    print("ACCEPTED, wrong" if ok else "refused", "|", name, "|", why)
    bad += ok
print("cases", len(CASES), "refused", len(CASES) - bad)
sys.exit(1 if bad else 0)
