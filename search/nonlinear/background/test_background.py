#!/usr/bin/env python3
"""Replay of Draft 8: makes the seventeen witnesses, runs both chains from the sources, compares them with the stored outputs and with each other, and tries damaged copies.
Chain 1: witness145.c, sums145.c, close145.py.  Chain 2: the same witnesses, own145.c, own145.py.  A witness is only a list of whole numbers; each chain computes its exact remainder.
A damaged copy has to be refused, or a number has to leave the other chain: rows of the sums by more than one part in a million (the remainder by more than one in a thousand), closing numbers by more than 0.01.
usage: python3 -B test_background.py [--write] [--witnesses DIRECTORY]      (about ten minutes on two processors; an existing directory of witnesses is used again)"""
import os
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
NAMES = "s0 s1 s2 f0 f1 f2 k0 k1 k2 i0 i1 i2 i3 c0 c1 c2 c3".split()
LAST = {"close145.py": "PASS", "own145.py": "ACCEPTED"}
C_BAD = [  # program, old, new, what; tried on the witnesses k2 and c3
    ("sums145.c", "+w[4*(s+str[a])+b]-w[4*(s+str[b])+a]-w[4*s+b]; } } }", "+w[4*(s+str[a])+b]-w[4*(s+str[b])+a]+w[4*s+b]; } } }", "sign in the curl"),
    ("sums145.c", "OWN[o][q][K[nb]]+=2*W[fa_];", "OWN[o][q][K[nb]]+=W[fa_];", "way around the square too short"),
    ("sums145.c", "if(m!=a) ta+=", "if(m==a) ta+=", "turn from the wrong distance"),
    ("sums145.c", "int sa=o>>a&1,sb=o>>b&1;", "int sa=0,sb=0;", "mirror images forgotten"),
    ("sums145.c", "home[o][a]=block(p0[a]+", "home[o][a]=block(p0[a]+0*", "corner of the observed square not moved"),
    ("sums145.c", "-=(i128)v*lam[f]; }", "+=(i128)v*lam[f]; }", "sign of the multipliers"),
    ("sums145.c", "gr[6*h+k]+=f;", "gr[6*h+k]+=af;", "no cancellation in a coarse square"),
    ("sums145.c", "s[n-1]==-m) n--;", "s[n-1]==m) n--;", "steps back and forth not cancelled"),
    ("own145.c", "WAY[corner][ks][kv]+=2*ab(v);", "WAY[corner][ks][kv]+=ab(v);", "one link passed only once on the way"),
    ("own145.c", "if((corner>>b&1)==side) continue;", "if(side==0) continue;", "mirror images forgotten"),
    ("own145.c", "if(mine<4) force+=pot[s]-pot[s+step[a]];", "", "flow inside the blocks left out"),
    ("own145.c", "int sign=role<2?1:-1;", "int sign=1;", "sign of the force"),
    ("own145.c", "DEFECT+=ab(g-(here?ONE:0));", "DEFECT+=ab(g);", "the defect itself left out"),
]
P_BAD = [
    ("close145.py", "((2500, 680),", "((2380, 1),", "coarse field too rough"),
    ("close145.py", "(60000, 20000)", "(57000, 20000)", "angle above the stated one"),
    ("close145.py", "C = q(11, 10)", "C = q(1, 10)", "constant of the logarithm"),
    ("close145.py", "force = 54 * max(angle[6:]) + 108 * x(bc + bi, max(angle[3:6]))", "force = 54 * 0", "force on a face left out"),
    ("close145.py", "+ 4 * s] * 3\n", "] * 3\n", "shifts at a corner left out"),
    ("close145.py", "sum(x(angle[k], dot(t[\"WAY\", o, k], b)) for k in range(9)),", "0,", "turn of the velocities left out"),
    ("close145.py", "for o in range(16)]", "for o in range(1)]", "one corner only, no mirror images"),
    ("close145.py", "dot(t[\"REST\"], sig),", "0,", "remainder of the witness left out"),
    ("own145.py", "((2500, 680),", "((2380, 1),", "coarse field too rough"),
    ("own145.py", "quadratic = 11 * sum(t[\"pairs\"]", "quadratic = 1 * sum(t[\"pairs\"]", "constant of the logarithm"),
    ("own145.py", "push = 54 * max(size[6:])", "push = 0 * max(size[6:])", "corner force on a face left out"),
    ("own145.py", "up(t[\"GROUP\"][0] * N, Q) + common", "common", "source left out"),
    ("own145.py", "common += up(inside(t[\"REST\"], link), Q)", "", "remainder of the witness left out"),
    ("own145.py", "zip(t[\"ways\"], t[\"turns\"]):", "zip(t[\"ways\"][:1], t[\"turns\"]):", "one corner only, no mirror images"),
]
# rows of the witness k2, factor 2 for the largest entry.  CURL, TURNW and TURNB enter only small terms: doubling one of their numbers moves no closing number by 0.01; they are protected by the comparison of the two tables
T_BAD = ["GROUP", "DEFECT", "WAY 5 8", "PAIR 7", "EDGE", "WORD"]


def call(*a):
    return subprocess.run(list(map(str, a)), capture_output=True, text=True)


def compile_(source, target):
    r = call("gcc", "-O2", "-o", target, source)
    if r.returncode:
        raise SystemExit("compiler: " + r.stderr[-500:])


def rows(text):
    return [t.split() for t in text.split("\n") if t]


def same(a, b):
    """the rows of two tables, up to one part in a million, the remainder up to one in a thousand; small numbers up to 100 units"""
    p, q = rows(a), rows(b)
    return len(p) == len(q) and all(len(s) == len(t) and all(u == v or (u.isdigit() and v.isdigit() and abs(int(u) - int(v)) <= max(100, max(int(u), int(v)) // (1000 if s[0] == "REST" else 1000000))) for u, v in zip(s, t)) for s, t in zip(p, q))


def numbers(name, out):
    """the 90 closing numbers, in thousandths: nine squares, eight links and the shift, for five coarse angles"""
    got = []
    lines = out.split("\n")
    if name == "own145.py":
        for t in lines:
            if t.startswith("coarse angle"):
                got += [v.strip(",;") for v in t.split() if v.strip(",;").count(".") == 1]
    else:
        for i, t in enumerate(lines):
            if t.startswith("coarse squares"):
                got += [v.strip(",;") for v in t.split() if v.strip(",;").count(".") == 1]
                got += [v.strip(",;") for v in lines[i + 1].split("parts")[0].split() if v.strip(",;").count(".") == 1]
    return [int(v.replace(".", "")) for v in got]


def close(a, b):
    return len(a) == len(b) == 90 and all(abs(s - t) <= 10 for s, t in zip(a, b))


def main():
    failures = 0
    jobs = ThreadPoolExecutor(max(1, os.cpu_count() or 1))
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        place = Path(sys.argv[sys.argv.index("--witnesses") + 1]) if "--witnesses" in sys.argv else tmp
        place.mkdir(exist_ok=True)
        for p in ("witness145", "sums145", "own145"):
            compile_(HERE / (p + ".c"), tmp / p)

        def chain(k):
            w = place / (k + ".w")
            if not w.exists():
                r = call(tmp / "witness145", 1, 4, k, w)
                if r.returncode:
                    raise SystemExit("witness " + k + ": " + r.stderr)
            a, b = call(tmp / "sums145", k, w), call(tmp / "own145", k, w)
            return a.stdout if a.returncode == 0 else "", b.stdout if b.returncode == 0 else ""
        both = list(jobs.map(chain, NAMES))
        first, second = "".join(a for a, _ in both), "".join(b for _, b in both)
        ok = same(first, second) and first.count("END") == 17
        failures += not ok
        print("sums of the two chains", "equal" if ok else "DIFFERENT")
        (tmp / "1").write_text(first)
        (tmp / "2").write_text(second)
        out = {}
        for p, t in (("close145.py", "1"), ("own145.py", "2")):
            r = call(sys.executable, "-I", "-B", HERE / p, tmp / t)
            ok = r.returncode == 0 and r.stdout.rstrip("\n").split("\n")[-1] == LAST[p]
            out[p] = r.stdout
            store = HERE / ("EXPECTED-" + p[:-3] + ".txt")
            if "--write" in sys.argv:
                store.write_text(r.stdout)
            ok = ok and store.read_text() == r.stdout
            failures += not ok
            print(p, "accepts, output as stored" if ok else "FAILS " + r.stderr[-200:])
        store = HERE / "EXPECTED-TABLES.txt"
        if "--write" in sys.argv:
            store.write_text(first)
        ok = store.read_text() == first
        good = {k: numbers(k, v) for k, v in out.items()}
        ok = ok and close(good["close145.py"], good["own145.py"])
        failures += not ok
        print("tables as stored, 90 closing numbers of both chains equal up to 0.01" if ok else "tables or closing numbers DIFFERENT")

        def c_bad(item):
            i, (name, old, new, what) = item
            text = (HERE / name).read_text()
            if text.count(old) != 1:
                return name, what, "DOES NOT APPLY"
            (tmp / ("b%d.c" % i)).write_text(text.replace(old, new))
            compile_(tmp / ("b%d.c" % i), tmp / ("b%d" % i))
            for k in ("k2", "c3"):
                r = call(tmp / ("b%d" % i), k, place / (k + ".w"))
                if r.returncode or not same(r.stdout, both[NAMES.index(k)][1 if name == "sums145.c" else 0]):
                    return name, what, "refused" if r.returncode else "a row leaves the other chain"
            return name, what, "NOT NOTICED"

        def p_bad(item):
            i, (name, old, new, what) = item
            text = (HERE / name).read_text()
            if text.count(old) != 1:
                return name, what, "DOES NOT APPLY"
            (tmp / ("p%d.py" % i)).write_text(text.replace(old, new))
            r = call(sys.executable, "-I", "-B", tmp / ("p%d.py" % i), tmp / ("1" if name == "close145.py" else "2"))
            if r.returncode:
                return name, what, "refused"
            other = good["own145.py" if name == "close145.py" else "close145.py"]
            return name, what, "NOT NOTICED" if close(numbers(name, r.stdout), other) else "a number leaves the other chain"

        def t_bad(key):
            lines, now = first.split("\n"), ""
            for i, t in enumerate(lines):
                now = t if t.startswith("NAME") else now
                if now == "NAME k2" and t.startswith(key + " "):
                    w = t.split()
                    j = max(range(len(key.split()), len(w)), key=lambda j: int(w[j]))
                    w[j] = str(2 * int(w[j]))
                    lines[i] = " ".join(w)
            (tmp / ("t" + key)).write_text("\n".join(lines))
            r = call(sys.executable, "-I", "-B", HERE / "close145.py", tmp / ("t" + key))
            seen = r.returncode or not close(numbers("close145.py", r.stdout), good["own145.py"])
            return "table", key + " of k2 doubled", ("refused" if r.returncode else "a number leaves the other chain") if seen else "NOT NOTICED"

        def w_bad(shift):
            """one number of a witness changed: both chains have to find a larger remainder"""
            data = bytearray((place / "k2.w").read_bytes())
            sites = int.from_bytes(data[:8], "little")
            j = 128 + 8 * (4 * (sites // 2 + 5) + 1)
            v = int.from_bytes(data[j:j + 8], "little", signed=True) + shift
            data[j:j + 8] = v.to_bytes(8, "little", signed=True)
            (tmp / "bad.w").write_bytes(data)
            res = []
            for p, k in (("sums145", 0), ("own145", 1)):
                r = call(tmp / p, "k2", tmp / "bad.w")
                take = lambda t: sum(int(v) for w in rows(t) if w[0] == "REST" for v in w[1:])
                res.append(r.returncode or take(r.stdout) > take(both[NAMES.index("k2")][k]) + 4 * shift)
            return "witness", "one number changed by %d/2^32" % shift, "larger remainder in both chains" if all(res) else "NOT NOTICED"
        found = list(jobs.map(c_bad, enumerate(C_BAD))) + list(jobs.map(p_bad, enumerate(P_BAD))) + list(jobs.map(t_bad, T_BAD)) + [w_bad(1 << 24)]
        for name, what, state in found:
            failures += state.isupper()
            print("%-12s %-45s %s" % (name, what, state))
    print("damaged copies", len(found), "failures", failures)
    sys.exit(failures > 0)


if __name__ == "__main__":
    main()
