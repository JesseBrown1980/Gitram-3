"""second reader: my own damages of the stored data and of average.py; which are noticed?   usage: damage.py (in the copied folder)"""
import os, re, shutil, subprocess, sys, tempfile
HERE = os.path.dirname(os.path.abspath(__file__)); DIR = HERE + "/responses"; CONST = HERE + "/constants.txt"
NAMES = "i0 i1 i2 i3 c0 c1 c2 c3 s0 s1 s2 f0 f1 f2 k0 k1 k2".split()
EXP = open(HERE + "/EXPECTED-average.txt").read()


def run(files=None, const=None, code=None):
    with tempfile.TemporaryDirectory() as tmp:
        shutil.copytree(DIR, tmp + "/r"); text = open(CONST).read(); src = open(HERE + "/average.py").read()
        for n, fn in (files or {}).items():
            p = tmp + "/r/" + n + ".txt"; rows = fn(open(p).read().split("\n")); open(p, "w").write("\n".join(rows))
        if const: text = const(text)
        if code:
            for a, b in code:
                assert src.count(a) >= 1, a
                src = src.replace(a, b, 1)
        open(tmp + "/c", "w").write(text); open(tmp + "/a.py", "w").write(src)
        r = subprocess.run([sys.executable, "-I", "-B", tmp + "/a.py", tmp + "/c", tmp + "/r"], capture_output=True, text=True)
        ok = r.returncode == 0 and r.stdout.rstrip().endswith("PASS")
        return ok, r.stdout == EXP, (r.stderr.strip().split("\n")[-1] if not ok else "")


def sc(key, p, q=1): return lambda rows: [t.rsplit(" ", 1)[0] + " " + str(int(t.split()[-1]) * p // q) if t and t.split()[0] == key else t for t in rows]


def drop(key):
    def fn(rows):
        keep = [t for t in rows if not t.startswith(key + " ")]; n = len(rows) - len(keep)
        return [("END " + str(int(t.split()[1]) - n)) if t.startswith("END") else t for t in keep]
    return fn


ALL = lambda fn: {n: fn for n in NAMES}
CASES = [
    ("DATA all rows A halved (feedback halved) in all 17 files", dict(files=ALL(sc("A", 1, 2)))),
    ("DATA all rows A set to zero", dict(files=ALL(sc("A", 0)))),
    ("DATA T1, T2, TR rows left out and the count corrected, c3 only", dict(files={"c3": lambda r: drop("TR")(drop("T2")(drop("T1")(r)))})),
    ("DATA one row A 7 left out and the count corrected", dict(files={"c3": drop("A 7")})),
    ("DATA multiplier MU zero in all files", dict(files=ALL(sc("MU", 0)))),
    ("DATA MU zero in one file", dict(files={"c3": sc("MU", 0)})),
    ("DATA residual row ten thousand times larger, A unchanged", dict(files={"c3": sc("RESIDUAL", 10000)})),
    ("DATA printed parts do not add up to A (PARTS first times 10)", dict(files={"c3": lambda r: [t if not t.startswith("PARTS first") else "PARTS first " + str(10 * int(t.split()[-1])) for t in r]})),
    ("DATA head says 1/3000, rows of c3 replaced by rows of c0", dict(files={"c3": lambda r: [r[0]] + open(DIR + "/c0.txt").read().split("\n")[1:]})),
    ("DATA all heads changed from 3000 to 30000", dict(files=ALL(lambda r: [r[0].replace("B 3000", "B 30000")] + r[1:]))),
    ("CONSTANTS all constants of links and squares halved", dict(const=lambda t: re.sub(r"(?m)^([icfks]\d) (\d+)$", lambda m: m[1] + " " + str(int(m[2]) // 2), t))),
    ("CONSTANTS gradient of the density zero", dict(const=lambda t: re.sub(r"BLOCKGRAD \d+", "BLOCKGRAD 0", t))),
    ("CONSTANTS a second row c3 with value 1", dict(const=lambda t: t + "c3 1\n")),
    ("CODE the force on a face: 54 LOOSE left out", dict(code=[("root(54 * U + mul(54 * C[\"LOOSE\"], 54 * C[\"LOOSE\"]))", "root(54 * U)")])),
    ("CODE cubic terms of the squares left out", dict(code=[("t += sum(mul(q, P(i, j)) for i, j, q in o[\"T1\"]) + sum(mul(q, Pq(i, k)) for i, k, q in o[\"T2\"])", "pass")])),
    ("CODE value of the lift at the observed link or corner left out", dict(code=[("t += {\"c\": near, \"k\": 4 * near, \"f\": 2 * mul(KAP, Y2) + 5 * mul(DB, Y2)}.get(name[0], 0)", "pass")])),
    ("CODE density and boundary left out", dict(code=[("t += b1(mul(C[\"BLOCKGRAD\"]", "0 * b1(mul(C[\"BLOCKGRAD\"]"), ("t += b1(mul(EDGE_L", "0 * b1(mul(EDGE_L")])),
    ("CODE boundary alone left out", dict(code=[("t += b1(mul(EDGE_L, sum(o[\"W\"])) + mul(EDGE_S, sum(o[\"SF\"])))", "pass")])),
    ("CODE fourth derivative left out", dict(code=[("t += div(sum(mul(o[\"SW\"][k], sq(La, k), sq(La, k), sq(La, k)) for k in range(9)), 6)", "pass")])),
    ("CODE products of averages left out of P", dict(code=[("b1(2 * mul(sc[i], sc[j])) + mul(M[i], M[j])", "b1(2 * mul(sc[i], sc[j]))")])),
    ("CODE one of two products in P", dict(code=[("b1(2 * mul(sc[i], sc[j]))", "b1(mul(sc[i], sc[j]))")])),
    ("CODE three components counted as one in S", dict(code=[("S = [root(b1(3 * c[i])", "S = [root(b1(c[i])")])),
    ("CODE limits 1/15 and 1/20 replaced by one tenth", dict(code=[("fr(1, 15 * RR)] * 8 + [fr(1, 20 * RS)", "fr(1, 10 * RR)] * 8 + [fr(1, 10 * RS)")])),
]
for name, kw in CASES:
    ok, same, why = run(**kw)
    print(("ACCEPTED" + (", output as stored" if same else ", output changed")) if ok else "refused", "|", name, "|", why, flush=True)
