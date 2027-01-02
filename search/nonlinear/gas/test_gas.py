#!/usr/bin/env python3
"""Runs the two programs of Draft 10, compares them with the stored outputs and with each other, and tries damaged copies.
The curvature on K comes from the two programs of Draft 9, the price of a defect block from the two programs of Review 144, with other constants.  Interaction, influence, cut, lattice sums and the numbers of the blocked action are computed with different methods.
A damaged copy has to be refused, or one of the sixteen common numbers has to leave the value of the other program by more than three parts in a hundred.
usage: python3 -B test_gas.py [--write]"""
import os
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
GOOD = {"gas147.py": "PASS", "own147.py": "ACCEPTED"}
BAD = [
    ("gas147.py", "POWER = 23\n", "POWER = 22\n", "smaller coupling constant beta"),
    ("gas147.py", "COARSE = 25 * 10 ** 9 ", "COARSE = 15 * 10 ** 9 ", "coarse field too rough"),
    ("gas147.py", "BENT = 10 ** 5 ", "BENT = 2 * 10 ** 5 ", "bent squares from a smaller angle"),
    ("gas147.py", "BOUND = (26, 10 ** 5)", "BOUND = (25, 10 ** 5)", "squares on K larger than stated"),
    ("gas147.py", "SHARED = 9 ", "SHARED = 18 ", "a bent square pays for more defects"),
    ("gas147.py", "REPAIR = 28 ", "REPAIR = 25 ", "repair too short"),
    ("gas147.py", "CUT = 1500 ", "CUT = 900 ", "the repair cut too early"),
    ("gas147.py", "FAST, SLOW = 24, 25", "FAST, SLOW = 20, 25", "decay on K too fast"),
    ("gas147.py", "FAST, SLOW = 24, 25", "FAST, SLOW = 25, 25", "no room between the two rates"),
    ("gas147.py", "TIMES = 300 ", "TIMES = 340 ", "larger curvature"),
    ("gas147.py", "LEFT = 4 * 10 ** 11 ", "LEFT = 3 * 10 ** 11 ", "nothing left for the gas"),
    ("gas147.py", "differ = 4 * ball[3] * frozen", "differ = 4 * ball[2] * frozen", "rim too thin"),
    ("gas147.py", "FIRST = 110000 ", "FIRST = 100000 ", "constant of the theorem too small"),
    ("own147.py", "NINES, ROUGH, PRICE, LEFT, STEP, STOP = 23,", "NINES, ROUGH, PRICE, LEFT, STEP, STOP = 22,", "smaller coupling constant beta"),
    ("own147.py", "3 * 10 ** 11, 4 * 10 ** 11, 28, 1500", "3 * 10 ** 11, 4 * 10 ** 11, 25, 1500", "repair too short"),
    ("own147.py", "3 * 10 ** 11, 4 * 10 ** 11, 28, 1500", "2 * 10 ** 11, 4 * 10 ** 11, 28, 1500", "price too high"),
    ("own147.py", "3 * 10 ** 11, 4 * 10 ** 11, 28, 1500", "3 * 10 ** 11, 4 * 10 ** 11, 28, 900", "the repair cut too early"),
    ("own147.py", "WEIGHT = 24\\n", "WEIGHT = 18\\n", "decay on K too fast"),
    ("own147.py", "999999 // 10 ** 6 // 9", "999999 // 10 ** 6 // 18", "a bent square pays for more defects"),
    ("own147.py", "differ = 4 * 129 * 486", "differ = 4 * 41 * 486", "rim too thin"),
    ("own147.py", "fr(300 ** 4 * differ, 10 ** 10), rise(14)", "fr(300 ** 4 * differ, 10 ** 10), rise(20)", "influence from a larger distance"),
    ("own147.py", "fr(26, 10 ** 5), fr(16, 10 ** 6)", "fr(40, 10 ** 5), fr(16, 10 ** 6)", "larger squares on K"),
    ("gas147.py", "diam = -(-SEP * 1000 // SLOW)", "diam = 0 * SLOW", "diameters of clusters left out (reader)"),
    ("gas147.py", "ln(NEAR) + 3000 + diam ", "ln(1) + 3000 + diam ", "blocks near a block not counted (after the reader)"),
    ("gas147.py", "TAIL = (2 * SLOW * FAST // (SLOW - FAST) + 1) ** 4", "TAIL = 1", "lattice sum of section 5 left out (reader)"),
    ("gas147.py", "shell = 486 * sum(", "shell = 0 * sum(", "squares at the cut left out (reader)"),
    ("own147.py", "across = e(120)", "across = 0", "diameters of clusters left out (reader)"),
    ("own147.py", "near = bits(sum(count[:3001]))", "near = 0", "blocks near a block not counted (reader)"),
    ("own147.py", "spread = bits(spread // N + 1)", "spread = 0", "lattice sum of section 5 left out (reader)"),
    ("own147.py", "print(\"cut: %d squares, below a hundred-thousandth of the price\" % (486 *", "print(\"cut: %d squares, below a hundred-thousandth of the price\" % (0 *", "squares at the cut left out (after the reader)"),
    ("gas147.py", "FLAT, BENDED = q(4, 10 ** 8), q(1, 10 ** 7)", "FLAT, BENDED = q(3, 10 ** 8), q(1, 10 ** 7)", "the cutoff reaches into K"),
    ("gas147.py", "FLAT, BENDED = q(4, 10 ** 8), q(1, 10 ** 7)", "FLAT, BENDED = q(4, 10 ** 8), q(2, 10 ** 7)", "the cutoff at larger squares"),
    ("gas147.py", "force = 6 * x(SPEED, sine)", "force = 1 * x(SPEED, sine)", "one square at the axial link instead of six"),
    ("own147.py", "whole_ = 6 * part +", "whole_ = 3 * part +", "three squares at the axial link instead of six"),
    ("own147.py", "constant = mul(4 * 110002 * N,", "constant = mul(2 * 110002 * N,", "two of the four errors left out"),
]


def run(path):
    p = subprocess.run([sys.executable, "-I", "-B", str(path)], capture_output=True, text=True)
    if p.returncode < 0 or "MemoryError" in p.stderr:
        raise SystemExit("a program was killed: " + str(path))
    return p.returncode, p.stdout


def value(t):
    """a printed number times 10^15"""
    a, _, e = t.strip(",;:()").partition("*10^")
    whole, _, part = a.partition(".")
    k = 15 - len(part) + int(e or 0)
    return int(whole + part) * 10 ** k if k >= 0 else int(whole + part) // 10 ** -k


def common(out):
    """floor, upper bound; share of the weights, added action, Jacobian, exponent; interaction, square of the influence; squares at the cut; four needed exponents and what is left; force and constant of the blocked action"""
    rows = [t.strip() for t in out.split("\n")]
    first = lambda key: [t for t in rows if t.startswith(key)][0]
    number = lambda t, k=0: value([v for v in t.replace(",", " ").split() if v[0].isdigit() and ("." in v or "/" in v)][k].split("/")[0])
    last = lambda key: value(first(key).split()[-1])
    gas = [int(v) * 10 ** 9 for v in first("gas:").split("needed ")[1].replace(",", " ").replace(";", " ").split() if v.isdigit()]
    if any(t.startswith("repair:") for t in rows):
        seen = value(first("interaction").split("influence <= ")[1].split()[0])
        got = [number(first("floor")), number(first("upper")), number(first("repair:")), number(first("action of one bent"), 1), value(first("per defect").split("Jacobian <= ")[1].split(",")[0]), last("so for beta"),
               value(first("interaction").split("<= ")[1].split()[0]), seen * seen // 10 ** 15, int(first("the cut at").split(": ")[1].split()[0])]
        end = first("blocked action").replace("constant ", "").split("<= ")[1].split(" beta, ")
        return got + gas + [value(v) for v in end]
    end = first("blocked action").split("force ")[1].split("/10000 beta, constant ")
    return [number(first("floor")), number(first("upper")), last("share"), last("action added"), last("Jacobian"), last("exponent"), value(first("interaction").split()[1].split("/")[0]) // 1000, value(first("interaction").split()[3].split("/")[0]) // 1000,
            int(first("cut:").split()[1])] + gas + [value(end[0]) // 10000, value(end[1])]


def main():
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
    a, b = seen["gas147.py"], seen["own147.py"]
    close = lambda p, q: len(p) == len(q) == 16 and all(100 * abs(s - t) <= 3 * max(s, t) for s, t in zip(p, q))
    failures += not close(a, b)
    print("sixteen common numbers", "equal up to 3 in 100" if close(a, b) else "DIFFERENT: %s %s" % (a, b), flush=True)
    with tempfile.TemporaryDirectory() as tmp:
        box = Path(tmp) / "gas"
        box.mkdir()
        for folder in ("decay", "full", "coverage"):
            (Path(tmp) / folder).symlink_to(HERE.parent / folder)

        def one(item):
            i, (name, old, new, what) = item
            s = (HERE / name).read_text()
            if s.count(old) != 1:
                return name, what, "DOES NOT APPLY"
            p = box / ("%d_%s" % (i, name))
            p.write_text(s.replace(old, new))
            code, out = run(p)
            if code:
                return name, what, "refused"
            return name, what, "NOT NOTICED" if close(common(out), b if name == "gas147.py" else a) else "a number leaves the other program"
        with ThreadPoolExecutor(max(1, (os.cpu_count() or 2) // 2)) as jobs:
            for name, what, state in jobs.map(one, enumerate(BAD)):
                failures += state.isupper()
                print("%-10s %-45s %s" % (name, what, state), flush=True)
    print("damaged copies", len(BAD), "failures", failures)
    sys.exit(failures > 0)


if __name__ == "__main__":
    main()
