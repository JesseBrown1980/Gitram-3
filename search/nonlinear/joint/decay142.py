#!/usr/bin/env python3
"""Review 142, first program for sections 6 to 8: the floors of the curvature where all links are at most 1/820, and the rate at which correlations decay.  Whole numbers only.
A copy of tests/review140/set140.py, whose digest is tested, runs as a child process with one line changed (links 1/820, other floors), cut off before its section on single links;
the lines below are added at its end.
usage: python3 -I -B decay142.py REPOSITORY"""
import hashlib
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(sys.argv[1]).resolve()
PROGRAM, DIGEST = ROOT / "tests" / "review140" / "set140.py", "87e8dc96bd8bdff1e1cade0b52a4e0eefe99673a0ceb7808a823f6514260b4af"
RECEIPT, RECEIPT_DIGEST = ROOT / "docs" / "certificate-atlas" / "EXPECTED-YM4-R140-WINDOW-20261231.hbp", "1e90151ff660ca11a49cf75c591064bd1a78f4544acf8342852bf171a82d4162"
OLD = "B_, RR, RS, FI4, FC4, BETA = 360, 173, 205, 900, 60, 9 ** 7"
NEW = "B_, RR, RS, FI4, FC4, BETA = 360, 820, 205, 3800, 230, 9 ** 7"
CUT = "# ---------------------------------------------------------------- one link:"
TAIL = r'''
# ================================================================ Review 142
RATE = 100                                                            # correlations fall by e^(-1/RATE) from block to block
need(4 * R <= r, "four links of 1/820 make a square of at most 1/205")
I0 = Q(1).over(1 - LAMBDA)                                            # |A_f(0)^-1|
FX = F_CR * (1 - LAMBDA) * (1 - LAMBDA)                               # oblique projection: |x_f| <= |w_cr| / (1 - Lambda)
BIG = 10 ** 15
up = lambda t: t.up(BIG)
G_IN, G_X = up(Q(1).over(root_down(F_IN))), up(Q(1).over(root_down(FX)))    # one over the root of the floors
m3 = lambda x: tuple((t + 1) % 3 - 1 for t in x)
# the links of one block and the 108 links behind it, all positions modulo the block
ALL = [(x, a) for x in BLOCK for a in AX]
SPOT = {e: i for i, e in enumerate(ALL)}
need(len(ALL) == 324 and sum(x[a] == 1 for x, a in ALL) == 108, "links of a block")


def turned(e, a):
    """a link of the window of direction 0 seen in the window of direction a, modulo the block"""
    swap = lambda k: a if k == 0 else (0 if k == a else k)
    x, b = e
    return SPOT[m3(tuple(x[swap(k)] for k in AX)), swap(b)]


MX = [[(turned(e, a), up(I0 * v)) for e, v in M_.items() if not crossing(e)] for a in AX]
SHARE = up(X.over(alpha))
NX = [[(turned(e, a), up(v)) for e, v in N_.items()] for a in AX]
CROSS = [[SPOT[x, a] for x, b in ALL if b == a and x[a] == 1] for a in AX]
AWAY = lambda a, b: -((-a * b) // BIG)


def forward(v):
    """bounds of |a'| on all links from bounds of the components: w = v inside, w <= v + C_f across, a' <= w + |y'_f|"""
    w = v[:]
    for a in AX:
        c = sum(AWAY(m, v[i]) for i, m in MX[a])
        for i in CROSS[a]:
            w[i] += c
    o = w[:]
    for a in AX:
        y = AWAY(SHARE, sum(AWAY(n, w[i]) for i, n in NX[a]))
        for i in CROSS[a]:
            o[i] += y
    return o


def backward(o):
    """the transposed map"""
    w = o[:]
    for a in AX:
        y = AWAY(SHARE, sum(o[i] for i in CROSS[a]))
        for i, n in NX[a]:
            w[i] += AWAY(n, y)
    v = w[:]
    for a in AX:
        c = sum(w[i] for i in CROSS[a])
        for i, m in MX[a]:
            v[i] += AWAY(m, c)
    return v


CORNERS, SIDED = [], []
for x in BLOCK:
    for a in AX:
        for b in range(a + 1, 4):
            four = [SPOT[x, a], SPOT[m3(move(x, a)), b], SPOT[m3(move(x, b)), a], SPOT[x, b]]
            n = (x[a] == 1) + (x[b] == 1)
            need(sum(ALL[i][0][ALL[i][1]] == 1 for i in four) == 2 * n, "crossing links of a square")
            (CORNERS if n == 2 else SIDED if n == 1 else []).append(four)
need((len(CORNERS), len(SIDED)) == (54, 216), "squares between blocks")
PATHS = []
for w, p in WORDS:
    PATHS.append((w.up(46656), [e for e, _ in p]))
need(sum(w for w, _ in PATHS) == 46656, "weights of the paths")


def path_form(o, a):
    """gradient/2 of the mean over the paths of (sum of a' over the path)^2, face in direction a"""
    at = {e: turned(e, a) for e in M_}
    val = {e: o[i] for e, i in at.items()}
    got = dict.fromkeys(M_, 0)
    for w, p in PATHS:
        s = w * sum(val[e] for e in p)
        for e in p:
            got[e] += s
    out = [0] * 324
    for e, t in got.items():
        out[at[e]] -= (-t) // 46656
    return out


def apply(v, far, near):
    """bound of the form of section 7 applied to a positive vector: far = 2 sinh^2(1/RATE) for corners, near = 2 sinh^2(1/2RATE) for what belongs to one face"""
    o = forward([AWAY(t, G_X if x[a] == 1 else G_IN) for t, (x, a) in zip(v, ALL)])
    t = [0] * 324
    for group, c in ((CORNERS, far), (SIDED, near)):
        for four in group:
            s = AWAY(c, sum(o[i] for i in four))
            for i in four:
                t[i] += s
    lift = AWAY(far, up(54 * ANG_CORNER * IA)) + AWAY(near, up(108 * ANG_FACE * IA)) + AWAY(near, up(DENSITY.over(BETA)))
    for a in AX:
        for i, s in enumerate(path_form(o, a)):
            t[i] += AWAY(lift, s)
        for i in CROSS[a]:
            t[i] += AWAY(near, up(Q(1, BETA) * Q(o[i], BIG)))
    return [AWAY(s, G_X if x[a] == 1 else G_IN) for s, (x, a) in zip(backward(t), ALL)]


IA = Q(1).over(alpha)
R0 = 1 - 2 * small(Q(101, 100) * d)[0]                                # lower bound of |V_f|, as in D_MEAN
DENSITY = 3 * ((1 + IA) * IA + IA * IA) + 3 * ((1 + IA).over(R0) + Q(1).over(R0 * R0)) + 27 * X * IA
sinh2 = lambda t: 2 * t * t * (1 + (t * t).over(2)) * (1 + (t * t).over(2))  # 2 sinh^2 t <= 2 t^2 (1 + t^2/2)^2 for t <= 1
FAR_, NEAR_ = up(sinh2(Q(1, RATE))), up(sinh2(Q(1, 2 * RATE)))
v = [BIG] * 324
for _ in range(60):
    w = apply(v, FAR_, NEAR_)
    top = max(w)
    v = [-((-t * BIG) // top) + BIG // 10 ** 6 for t in w]
w = apply(v, FAR_, NEAR_)
LOSS_ = max((Q(a, b) for a, b in zip(w, v)), key=lambda t: t.up(BIG))
print("floors where links are at most 1/%d: internal %d/10^4, crossing %d/10^4, for x_f %s; 1/(1-Lambda) <= %s" % (RR, FI4, FC4, dec(FX, 7, True), dec(I0, 7)))
print("rate 1/%d: the weights cost at most %s of the floor" % (RATE, dec(LOSS_)))
need(2 * LOSS_ <= 1, "at most one half")
ONEX = Q(1).over(FX) + 2 * (I0 * I0 * sum((v_ * v_ for e, v_ in M_.items() if not crossing(e)), Q(0)) * Q(1, 2)).over(F_IN)
print("one component of a link: |gradient|^2 at most %s inside, %s across" % (dec(Q(1).over(F_IN), 3), dec(ONEX, 3)))
print("LAMBDA", LAMBDA.p, LAMBDA.q)
print("DECAY PASS")
'''

source = PROGRAM.read_bytes()
receipt = RECEIPT.read_bytes()
if hashlib.sha256(source).hexdigest() != DIGEST or hashlib.sha256(receipt).hexdigest() != RECEIPT_DIGEST:
    raise SystemExit("set140.py or its input is not the merged one")
text = source.decode()
if text.count(OLD) != 1 or text.count(CUT) != 1:
    raise SystemExit("the line to be changed")
with tempfile.TemporaryDirectory() as folder:
    copy = Path(folder) / "copy.py"
    copy.write_text(text.replace(OLD, NEW).split(CUT)[0] + TAIL)
    run = subprocess.run([sys.executable, "-I", "-B", str(copy), str(RECEIPT)], capture_output=True, text=True)
rows = run.stdout.split("\n")
if run.returncode or rows[-2:] != ["DECAY PASS", ""]:
    raise SystemExit("not accepted: " + run.stderr[-400:])
keep = [t for t in rows if t.startswith(("lift ", "multiplier <=", "injective", "losses inside"))] + rows[[i for i, t in enumerate(rows) if t.startswith("floors where")][0]:-1]
print("\n".join(keep))
