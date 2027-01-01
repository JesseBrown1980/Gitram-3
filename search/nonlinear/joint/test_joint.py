#!/usr/bin/env python3
"""Runs the four programs of Draft 5 and tries damaged copies of them; every damage has to be refused, or to change a number that the other program also computes.
usage: python3 -B test_joint.py REPOSITORY [--write]"""
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE, REPO = Path(__file__).resolve().parent, sys.argv[1]
GOOD = {"joint142.py": "PASS", "own142.py": "ACCEPTED", "decay142.py": "DECAY PASS", "owndecay142.py": "DECAY ACCEPTED"}
BAD = [
    ("joint142.py", "LIMITS, WALLS = (15, 20), (1200, 700)", "LIMITS, WALLS = (15, 20), (1100, 700)", "density at a wall too small"),
    ("joint142.py", "LIMITS, WALLS = (15, 20), (1200, 700)", "LIMITS, WALLS = (16, 20), (1200, 700)", "averages asked below what closes"),
    ("joint142.py", "WALL = (4, 5)", "WALL = (39, 50)", "wall further in"),
    ("joint142.py", "24, 96, 96, 24, 96, 96, 6, 24, 24]", "24, 96, 96, 24, 96, 96, 6, 24, 12]", "squares of a block"),
    ("joint142.py", "KX, KC, KI = 1700, 3200, 820", "KX, KC, KI = 1600, 3200, 820", "K too large"),
    ("joint142.py", "KX, KC, KI = 1700, 3200, 820", "KX, KC, KI = 2000, 3200, 820", "K too small for the probability"),
    ("joint142.py", "((11, 10 ** 7), (4, 10 ** 7)", "((1, 10 ** 6), (4, 10 ** 7)", "probability asked too small"),
    ("decay142.py", "RATE = 100 ", "RATE = 95 ", "rate too fast"),
    ("decay142.py", "360, 820, 205, 3800, 230, 9 ** 7", "360, 820, 205, 3800, 250, 9 ** 7", "floor too high"),
    ("decay142.py", "360, 820, 205, 3800, 230, 9 ** 7", "360, 800, 205, 3800, 230, 9 ** 7", "squares no longer follow from the links"),
    ("decay142.py", "(CORNERS if n == 2 else SIDED if n == 1 else [])", "(CORNERS if n == 1 else SIDED if n == 2 else [])", "the two kinds of squares exchanged"),
    ("decay142.py", "FX = F_CR * (1 - LAMBDA) * (1 - LAMBDA)", "FX = 2 * F_CR", "floor of x_f twice too high"),
    ("decay142.py", "I0 = Q(1).over(1 - LAMBDA)", "I0 = Q(1, 2)", "shift of the crossing links halved"),
    ("owndecay142.py", "STEPS = 100 ", "STEPS = 95 ", "rate too fast"),
    ("owndecay142.py", "820, 205, 3800, 230, 4782969", "820, 205, 3800, 250, 4782969", "floor too high"),
    ("owndecay142.py", "weak_out = weak_out - 2 * times(lam, weak_out) - 1 ", "weak_out = 2 * weak_out ", "floor of x_f twice too high"),
    ("owndecay142.py", "pairs[i][j] += wide_ if faces_ == 4 else close_", "pairs[i][j] += wide_", "all squares with the larger weight"),
    ("own142.py", "averages(BETA, 1200, 700, 15, 20)", "averages(BETA, 1200, 700, 16, 20)", "averages asked below what closes"),
    ("own142.py", "averages(BETA, 1200, 700, 15, 20)", "averages(BETA, 12000, 7000, 15, 20)", "density at the walls ten times larger"),
    ("own142.py", "gap = 78 * E // 100", "gap = 72 * E // 100", "value used for the density at a wall"),
    ("own142.py", "XW, CW, IW = 1700, 3200, 820", "XW, CW, IW = 1600, 3200, 820", "K too large"),
    ("own142.py", "XW, CW, IW = 1700, 3200, 820", "XW, CW, IW = 2000, 3200, 820", "K too small for the probability"),
]


def run(path):
    p = subprocess.run([sys.executable, "-I", "-B", str(path), REPO], capture_output=True, text=True)
    return p.returncode, p.stdout


def numbers(name, out):
    """the two gradients of one component, printed by both decay programs; they have to be equal"""
    row = [t for t in out.split("\n") if "one component" in t]
    return [t.strip("|,;^") for t in row[0].split() if t.strip("|,;^").count(".") == 1 and t[0].isdigit()][-2:] if row else None


failures, SEEN = 0, {}
for name, word in GOOD.items():
    code, out = run(HERE / name)
    ok = code == 0 and out.rstrip("\n").split("\n")[-1] == word
    if "decay" in name:
        SEEN[name] = numbers(name, out)
    store = HERE / ("EXPECTED-" + name[:-3] + ".txt")
    if "--write" in sys.argv:
        store.write_text(out)
    same = store.read_text() == out
    failures += not (ok and same)
    print(name, "accepts" if ok else "REFUSES", "output as stored" if same else "OUTPUT CHANGED")
failures += SEEN["decay142.py"] != SEEN["owndecay142.py"] or len(SEEN["decay142.py"]) != 2
print("one component, both programs", SEEN["decay142.py"], SEEN["owndecay142.py"])
with tempfile.TemporaryDirectory() as tmp:
    jobs = []
    for i, (name, old, new, what) in enumerate(BAD):
        text = (HERE / name).read_text()
        assert text.count(old) == 1, (name, old)
        path = Path(tmp) / ("%d_%s" % (i, name))
        path.write_text(text.replace(old, new))
        jobs.append((name, what, path))
    with ThreadPoolExecutor(4) as pool:
        for (name, what, _), (code, out) in zip(jobs, pool.map(lambda j: run(j[2]), jobs)):
            bad = code != 0
            other = not bad and "decay" in name and numbers(name, out) != SEEN[name]
            failures += not (bad or other)
            print("refused " if bad else "differs from the other program" if other else "ACCEPTED", name, "|", what)
print("damaged copies", len(BAD), "failures", failures)
sys.exit(failures != 0)
