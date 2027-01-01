#!/usr/bin/env python3
"""Draft 4: damage tests of the second program.  usage: python3 -B own/test_own.py TABLES DIRECTORY_OF_SUMS WITNESS_OF_k2_SMALL_BOX
The last argument is a witness written by `response 3000 2 k2 FILE`."""
import os
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
TABLES, SUMS, WITNESS = map(os.path.abspath, sys.argv[1:4])
CODE = open(HERE + "/own_average.py", encoding="utf-8").read()
CSRC = open(HERE + "/own_sums.c", encoding="utf-8").read()
bad = 0


def average(name=None, edit=None, code=None, table=None):
    with tempfile.TemporaryDirectory() as tmp:
        shutil.copytree(SUMS, tmp + "/s")
        if name:
            p = tmp + "/s/" + name + ".txt"
            t = edit(open(p, encoding="utf-8").read())
            open(p, "w", encoding="utf-8").write(t)
        src, tab = CODE, open(TABLES, encoding="utf-8").read()
        for pair, text in ((code, "code"), (table, "table")):
            if pair:
                old = src if text == "code" else tab
                assert old.count(pair[0]) == 1, pair[0]
                if text == "code":
                    src = old.replace(*pair)
                else:
                    tab = old.replace(*pair)
        open(tmp + "/a.py", "w", encoding="utf-8").write(src)
        open(tmp + "/t", "w", encoding="utf-8").write(tab)
        r = subprocess.run([sys.executable, "-I", "-B", tmp + "/a.py", tmp + "/t", tmp + "/s"], capture_output=True, text=True)
        return r.returncode == 0 and r.stdout.endswith("ACCEPTED\n"), (r.stderr or r.stdout).strip().split("\n")[-1]


def factor(key, k):
    return lambda t: "\n".join(key + " " + str(int(r.split()[-1]) * k) if r.rsplit(" ", 1)[0] == key else r for r in t.split("\n"))


def report(ok, name, why):
    global bad
    print("ACCEPTED, wrong" if ok else "refused", "|", name, "|", why)
    bad += ok


ok, why = average()
assert ok, why
for name, kw in (
        ("a row is missing", dict(name="c3", edit=lambda t: "\n".join(r for r in t.split("\n") if not r.startswith("repair ")))),
        ("the end is missing", dict(name="c3", edit=lambda t: t[:len(t) // 2])),
        ("another kind", dict(name="f1", edit=lambda t: t.replace("CLASS f1", "CLASS f2"))),
        ("another background", dict(name="f1", edit=lambda t: t.replace("BACKGROUND 3000", "BACKGROUND 2999"))),
        ("repairs ten times larger", dict(name="c3", edit=factor("repair", 10))),
        ("feedback four times larger", dict(name="c3", edit=factor("feedback 7", 4))),
        ("multipliers ten times larger", dict(name="k0", edit=factor("lambda", 10))),
        ("coupling 9^6", dict(code=("BETA = 4782969", "BETA = 531441"))),
        ("a sharper claim", dict(code=("15 * 173 * b", "16 * 173 * b"))),
        ("tables cut", dict(table=("DONE\n", "")))):
    ok, why = average(**kw)
    report(ok, name, why)


def sums(change=None, witness=WITNESS, kind="k2", angle="3000"):
    with tempfile.TemporaryDirectory() as tmp:
        src = CSRC
        if change:
            assert src.count(change[0]) == 1, change[0]
            src = src.replace(*change)
        open(tmp + "/s.c", "w", encoding="utf-8").write(src)
        subprocess.run(["gcc", "-O2", "-w", "-o", tmp + "/s", tmp + "/s.c"], check=True)
        r = subprocess.run([tmp + "/s", angle, kind, witness, TABLES], capture_output=True, text=True)
        return r.returncode, r.stdout, r.stderr.strip()


code, good, _ = sums()
assert code == 0 and good.rstrip().split("\n")[-1].startswith("ROWS ")
value = lambda t, k: [int(r.split()[-1]) for r in t.split("\n") if r.startswith(k + " ")][0]
with tempfile.TemporaryDirectory() as tmp:
    raw = open(WITNESS, "rb").read()
    open(tmp + "/cut", "wb").write(raw[:-48])
    code, _, why = sums(witness=tmp + "/cut")
    report(code == 0, "witness cut", why)
code, _, why = sums(angle="2999")
report(code == 0, "witness for another background", why)
code, out, _ = sums(kind="k1")
report(value(out, "remainder") < 10 * value(good, "remainder"), "witness of another class", "remainder %.1f instead of %.3f" % (value(out, "remainder") / 2 ** 60, value(good, "remainder") / 2 ** 60))
for name, old, new, key in (("sign of a link of a square", "SG[4]={1,1,-1,-1}", "SG[4]={1,1,1,-1}", "part_first"),
                            ("faces with the other sign against the squares", "acc[pos[g][e]]-=(Y)la", "acc[pos[g][e]]+=(Y)la", "part_first"),
                            ("order of the paths", "order[a][b]+=(j<i?1:-1)", "order[a][b]+=(j<i?1:1)", "part_first")):
    code, out, why = sums((old, new))
    report(code == 0 and value(out, key) == value(good, key), name, why if code else "%s %.4f instead of %.4f" % (key, value(out, key) / 2 ** 60, value(good, key) / 2 ** 60))
print("wrongly accepted", bad)
sys.exit(1 if bad else 0)
