#!/usr/bin/env python3
"""Draft 4: the sums of the two programs for the same witness, side by side.   usage: compare.py FILE_1 FILE_2 [all]"""
import sys

a, b = {}, {}
for t in open(sys.argv[1]):
    p = t.split()
    if p[0] not in ("NAME", "END"):
        a[" ".join(p[:-1])] = int(p[-1])
for t in open(sys.argv[2]):
    p = t.split()
    if p[0] not in ("CLASS", "ROWS"):
        b[" ".join(p[:-1])] = int(p[-1])
W, H = 2.0 ** 32, 2.0 ** 62
pairs = [("NORM", "norm", W), ("NORM2", "norm_repaired", W), ("RESIDUAL", "remainder", W), ("PARTS first", "part_first", H), ("PARTS second", "part_second", H), ("PARTS curvature", "part_curvature", H), ("PARTS multiplier", "part_multiplier", H),
         ("PARTS means", "part_means", H), ("PARTS gauge", "part_flow", H), ("PARTS vfirst", "violation_first", H), ("PARTS vsecond", "violation_second", H), ("PARTS block", "violation_block", H), ("MU", "mu", 2.0 ** 30), ("TMAX", "kappa", 2.0 ** 30),
         ("VS", "repair", W), ("MW", "visits", W), ("LAM", "lambda", W), ("LAMk", "lambda_kappa", H)]
for i in range(8):
    pairs += [("A %d" % i, "feedback %d" % i, H), ("W %d" % i, "w %d" % i, W), ("E1 %d" % i, "pairs %d" % i, W), ("E1s %d" % i, "pairs_signed %d" % i, W), ("E1k %d" % i, "pairs_kappa %d" % i, H)]
    pairs += [("T1 %d %d" % (i, j), "cubic_f %d %d" % (i, j), W) for j in range(i, 8)] + [("T2 %d %d" % (i, j), "cubic_w %d %d" % (i, j), W) for j in range(9)] + [("TR %d %d" % (i, j), "triple %d %d" % (i, j), W * 46656) for j in range(8)]
for k in range(9):
    pairs += [("SW %d" % k, "square_w %d" % k, W), ("SF %d" % k, "square_f %d" % k, W)]
worst = 0
done = set()
for x, y, u in pairs:
    p, q = a.get(x, 0) / u, b.get(y, 0) / 2.0 ** 60
    done.add(x), done.add(y)
    d = (q - p) / max(p, q) if max(p, q) > 1e-9 else 0
    if len(sys.argv) > 3 or abs(d) > 2e-3:
        print("%-18s %-20s %.6f %.6f  %+.2f%%" % (x, y, p, q, 100 * d))
    worst = max(worst, abs(d))
print("compared", len(pairs), "largest relative difference %.4f" % worst, "| not compared:", sorted((set(a) | set(b)) - done))
