#!/usr/bin/env python3
"""Review 142, second program for sections 6 and 7, derived again from the text.  Whole numbers only, no code of decay142.py.
A copy of tests/review140/own140.py, whose digest is tested, runs as a child process with one line changed, cut off before its section on one link.
The lines added below write down the whole matrix of the loss for one block (324 links, coarse momentum zero) and test that one half minus the matrix is a product L L^T.
usage: python3 -I -B owndecay142.py REPOSITORY"""
import hashlib
import subprocess
import sys
import tempfile
from pathlib import Path

HOME = Path(sys.argv[1]).resolve()
SOURCE = (HOME / "tests" / "review140" / "own140.py").read_bytes()
TABLE = HOME / "docs" / "certificate-atlas" / "EXPECTED-YM4-R140-RECON-20261231.hbp"
if hashlib.sha256(SOURCE).hexdigest() != "647eb5d092989cbfa90952b8ac317027a7004a18213acbaea7ce068fce5443af" or hashlib.sha256(TABLE.read_bytes()).hexdigest() != "3a27dc4b460ce3357f67d29b632d126d928def8f0a8b9bf8a91c1a62f450c416":
    raise SystemExit("REFUSED: not the merged program or table")
MORE = r'''
sure(4 * SQUARE <= LINK, "the squares follow from the links")
STEPS = 100                                                                                   # the weights change by 1/100 from block to block
inv = share(FINE, FINE - lam)                                                                 # inverse of the pairing at the background
weak_in, weak_out = FI * FINE // 10 ** 4, FC * FINE // 10 ** 4
weak_out = weak_out - 2 * times(lam, weak_out) - 1                                            # (1 - Lambda)^2 f_c from below
sure(0 < weak_out < weak_in, "floors")
unit_in, unit_out = root(share(FINE, weak_in)), root(share(FINE, weak_out))

# every link of the torus is written as a link whose first site is in the middle block
names = [(v, a) for v in product(H, repeat=4) for a in range(4)]
index = {e: i for i, e in enumerate(names)}
outward = [v[a] == 1 for v, a in names]
sure(len(names) == 324 and outward.count(True) == 108, "links")


def bring(p, a):
    return index[tuple((t + 1) % 3 - 1 for t in p), a]


def image(e, mu):
    """link of the standard window, turned so that the face looks in direction mu"""
    p, a = list(e[0]), e[1]
    p[0], p[mu] = p[mu], p[0]
    return bring(p, mu if a == 0 else 0 if a == mu else a)


# rows: how the velocity of a link is bounded by the components (weights 1/sqrt(floor) included)
plain_row = []
for i in range(324):
    r = [0] * 324
    r[i] = unit_out if outward[i] else unit_in
    plain_row.append(r)
shift_row, lift_row = [], []
for mu in range(4):
    r = [0] * 324
    for e, c in visits.items():
        if e not in cross:
            r[image(e, mu)] += times(inv, fixed(c, WHOLE), unit_in)
    shift_row.append(r)
before_lift = []                                                                              # rows of w
for i, (v, a) in enumerate(names):
    before_lift.append([p + q for p, q in zip(plain_row[i], shift_row[a])] if outward[i] else plain_row[i])
for mu in range(4):
    r = [0] * 324
    for e, c in load.items():
        f = times(share(X, alpha), fixed(c, WHOLE))
        for j, t in enumerate(before_lift[image(e, mu)]):
            r[j] += times(f, t) if t else 0
    lift_row.append(r)
speed_row = [[p + q for p, q in zip(before_lift[i], lift_row[a])] if outward[i] else before_lift[i] for i, (v, a) in enumerate(names)]


def two_sinh2(n):
    """2 sinh^2(1/n) = cosh(2/n) - 1 = sum of (2/n)^(2k) / (2k)!; the terms after the third are below the last one written"""
    return fixed(2, n * n) + fixed(2, 3 * n ** 4) + 2 * fixed(4, 45 * n ** 6)


wide_, close_ = two_sinh2(STEPS), two_sinh2(2 * STEPS)
# the loss in the velocities: a symmetric matrix over pairs of links
pairs = [[0] * 324 for _ in range(324)]
counted = [0, 0]
for v in product(H, repeat=4):
    for a in range(4):
        for b in range(a):
            w = [v, v]
            four = [bring(v, a), bring(v, b), bring([t + (k_ == a) for k_, t in enumerate(v)], b), bring([t + (k_ == b) for k_, t in enumerate(v)], a)]
            faces_ = sum(outward[i] for i in four)
            if faces_:
                counted[faces_ == 4] += 1
                for i in four:
                    for j in four:
                        pairs[i][j] += wide_ if faces_ == 4 else close_
sure(counted == [216, 54], "squares between blocks")
# mean over the paths of (sum of the velocities)^2, as a table of pairs of links
together_ = {}
for z in product(H, repeat=4):
    used = [a for a in range(4) if z[a]]
    ways = list(permutations(used))
    c = (24 // len(ways)) ** 2
    for go in ways:
        for back in ways:
            w = [(x, a) for x, a, _ in reduce_word(walk([(a, z[a]) for a in go] + [(0, 1)] * 3 + [(a, -z[a]) for a in back[::-1]]))]
            for e in w:
                for f in w:
                    together_[e, f] = together_.get((e, f), 0) + c
inverse_r = share(FINE, FINE - 2 * far_e)
haar = 3 * (times(FINE + ia, ia) + times(ia, ia)) + 3 * (times(FINE + ia, inverse_r) + times(inverse_r, inverse_r)) + 27 * times(X, ia)
second = times(wide_, 54 * times(corner_angle, ia)) + times(close_, 108 * times(face_angle, ia)) + times(close_, cdiv(haar, BETA))
for mu in range(4):
    spot = {e: image(e, mu) for e in visits}
    for (e, f), c in together_.items():
        pairs[spot[e]][spot[f]] += times(second, fixed(c, WHOLE))
for i in range(324):
    if outward[i]:
        pairs[i][i] += times(close_, cdiv(FINE, BETA))
half = []
for i in range(324):
    r = [0] * 324
    for j, t in enumerate(pairs[i]):
        if t:
            s = speed_row[j]
            for k_ in range(324):
                if s[k_]:
                    r[k_] += t * s[k_]
    half.append([cdiv(t, FINE) for t in r])
columns_ = list(zip(*speed_row))
loss_ = [[cdiv(sum(p * q for p, q in zip(c, h) if p), FINE) for h in zip(*half)] for c in columns_]
for i in range(324):
    for j in range(i):
        loss_[i][j] = loss_[j][i] = max(loss_[i][j], loss_[j][i])
sure(psd(FINE // 2, loss_, FINE), "one half minus the loss is not positive")
sure(psd(4834 * FINE // 10 ** 4, loss_, FINE) and not psd(4830 * FINE // 10 ** 4, loss_, FINE), "bracket of the loss")
gradient = share(FINE, weak_out) + share(sum(times(inv, inv, times(fixed(c, WHOLE), fixed(c, WHOLE))) for e, c in visits.items() if e not in cross), weak_in)
print("floors at links 1/%d: %d/10^4 and %d/10^4; rate 1/%d: loss at most 1/2: yes; at most 0.4834: yes; at most 0.4830: no; one component: %s and %s" % (LINK, FI, FC, STEPS, text(share(FINE, weak_in), 3), text(gradient, 3)))
print("DECAY ACCEPTED")
'''
text_ = SOURCE.decode()
old = "BG, LINK, SQUARE, FI, FC, BETA = 360, 173, 205, 900, 60, 4782969"
cut = "# one link.  The eight windows of a block link are found from the window links"
if text_.count(old) != 1 or text_.count(cut) != 1:
    raise SystemExit("REFUSED: the line to be changed")
with tempfile.TemporaryDirectory() as box:
    child = Path(box) / "child.py"
    child.write_text(text_.replace(old, "BG, LINK, SQUARE, FI, FC, BETA = 360, 820, 205, 3800, 230, 4782969").split(cut)[0] + MORE)
    done = subprocess.run([sys.executable, "-I", "-B", str(child), str(TABLE)], capture_output=True, text=True)
lines = done.stdout.split("\n")
if done.returncode or lines[-2:] != ["DECAY ACCEPTED", ""]:
    raise SystemExit("REFUSED: " + done.stderr[-400:])
print("\n".join(t for t in lines if t.startswith(("cap", "change of slice", "injective", "floors at", "DECAY"))))
