#!/usr/bin/env python3
"""Runs the two programs of Draft 6, compares them with the stored outputs and with each other, and tries damaged copies.
Both programs follow the same text: the certificates and the identity of section 2 are checked independently, the nonlinear estimates are written twice from the same formulas.
A damaged copy has to be refused, or a number that both programs print has to change.
usage: python3 -B test_cover.py [--write]"""
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
GOOD = {"cover143.py": "PASS", "own143.py": "ACCEPTED"}
BAD = [
    ("cover143.py", "(20000, 1300, 173, 205, 0, 0, 0)", "(20000, 1200, 173, 205, 0, 0, 0)", "field too rough"),
    ("cover143.py", "(20000, 7400, 820, 205, 3000", "(20000, 7100, 820, 205, 3000", "field too rough"),
    ("cover143.py", "(22000, 22000, 820", "(20000, 22000, 820", "background rougher than the field"),
    ("cover143.py", "C = q(11, 10) ", "C = q(1, 10) ", "constant of Lemma 2"),
    ("cover143.py", "CAP = q(15, 100)", "CAP = q(15, 1000)", "the lengths have to stay below the cap"),
    ("cover143.py", "x(q(8 * k + k * (k - 1), 4), delta), 8 * delta", "x(q(8 * k + k * (k - 1), 4), delta), 0 * delta", "area of the path mean"),
    ("cover143.py", "+ 2 * y, sq([max(b_cr)] * 4) + 4 * y", "+ 2 * y, sq([max(b_cr)] * 0) + 0 * y", "corner squares left out"),
    ("cover143.py", "link_cr = max(b_in), max(b_cr) + y", "link_cr = max(b_in), max(b_cr)", "lift left out"),
    ("cover143.py", "m[e] = m.get(e, 0) + s * w", "m[e] = m.get(e, 0) + w", "visits without signs"),
    ("cover143.py", "w[i] + w[j] - w[k] - w[l]", "w[i] + w[j] - w[k] + w[l]", "sign in the curl"),
    ("cover143.py", "return -(-sum(map(abs, g)) // W)", "return -(-sum(map(abs, g)) // (2 * W))", "certificate halved"),
    ("cover143.py", "x(g, large) + m + x(r", "x(g, large) + x(r", "mean over the paths left out"),
    ("cover143.py", "+ pairs([top(ui)] * 2 + [top(uc)] * 2)", "", "second order of the background left out"),
    ("own143.py", "check(20000, 1300, 173, 205)", "check(20000, 1200, 173, 205)", "field too rough"),
    ("own143.py", "(20000, 7400, 820, 205), (3000", "(20000, 7100, 820, 205), (3000", "field too rough"),
    ("own143.py", "halt(20 * sum(lengths) <= 3 * T", "halt(200 * sum(lengths) <= 3 * T", "the lengths have to stay below the cap"),
    ("own143.py", "return (11 * (sum(lengths)", "return (1 * (sum(lengths)", "constant of Lemma 2"),
    ("own143.py", "near(8 * d)", "near(0 * d)", "area of the path mean"),
    ("own143.py", "+ lift, max(b[k] for k in inside)", ", max(b[k] for k in inside)", "lift left out"),
    ("own143.py", "times(GAIN[k][0], flux) + drift", "times(GAIN[k][0], flux)", "mean over the paths left out"),
    ("own143.py", "VISITS[p, a] = VISITS.get((p, a), 0) + s", "VISITS[p, a] = VISITS.get((p, a), 0) + abs(s)", "visits without signs"),
]


def run(path):
    p = subprocess.run([sys.executable, "-I", "-B", str(path)], capture_output=True, text=True)
    return p.returncode, p.stdout


def common(out):
    """the numbers that both programs print, for the three cases: first bound, links inside and between, squares, lift, shift, |x|"""
    rows = [t for t in out.split("\n") if t.startswith("background")]
    sets = [t for t in out.split("\n") if t.strip().startswith("product set")]
    number = lambda t: t.strip(",;:()")
    got = []
    for t in rows:
        w = [number(v) for v in t.split()]
        for key, skip in (("start", 1), ("bound", 4), ("links", None), ("squares", 1), ("lift", 1)):
            if key == "links":
                i = w.index("links")
                v = [v for v in w[i:] if v.count(".") == 1][:2]
            elif key in w:
                v = [w[w.index(key) + skip]] if w[w.index(key) + skip].count(".") == 1 else []
            else:
                v = []
            got += v
    for t in sets:
        v = [number(v) for v in t.split() if number(v).count(".") == 1]
        got += v[-2:]
    return got


failures, seen = 0, {}
for name, word in GOOD.items():
    code, out = run(HERE / name)
    store = HERE / ("EXPECTED-" + name[:-3] + ".txt")
    if "--write" in sys.argv:
        store.write_text(out)
    ok = code == 0 and out.rstrip("\n").split("\n")[-1] == word and store.read_text() == out
    failures += not ok
    seen[name] = common(out)
    print(name, "accepts, output as stored" if ok else "FAILS")
a, b = seen["cover143.py"], seen["own143.py"]
value = lambda t: int(t.replace(".", ""))
last = lambda p, q: len(p) == len(q) and all(len(s) == len(t) and 1000 * abs(value(s) - value(t)) <= max(3000, value(s)) for s, t in zip(p, q))
failures += not last(a, b) or len(a) != 19
print("numbers of both programs", len(a), "equal to one part in a thousand or three units of the last digit" if last(a, b) else "DIFFERENT")
with tempfile.TemporaryDirectory() as tmp:
    for i, (name, old, new, what) in enumerate(BAD):
        text = (HERE / name).read_text()
        if text.count(old) != 1:
            print("damage does not apply:", old)
            failures += 1
            continue
        path = Path(tmp) / ("%d_%s" % (i, name))
        path.write_text(text.replace(old, new))
        code, out = run(path)
        state = "refused" if code else "changes a common number" if common(out) != seen[name] else "NOT NOTICED"
        failures += state == "NOT NOTICED"
        print(state, "|", name, "|", what)
print("damaged copies", len(BAD), "failures", failures)
sys.exit(failures != 0)
