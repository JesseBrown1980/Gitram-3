#!/usr/bin/env python3
"""Integer-only verifier: plane-local dual certificate on an 8^4 product grid of rational momenta (Claude review 60).

Statement.  On axis j take the eight angles theta_{j,t} with tan(theta_{j,t}/2) = AXES[j][t] (integers below); the even ones are
exact quarter turns of review 53's k_q, so the 4^4 grid of the Review 59 addendum is a sub-grid.  For the 4096 momenta
k_t = (theta_{0,t0}, ..., theta_{3,t3}) suppose Hermitian Y_{p,u,w} (plane p, plane grid point (u, w)) satisfy
Y_{p,u,w} >= +-M_p(u, w) (original anchor) and sum_p Y_{p,t_m,t_n} <= C H(k_t).  Then C > target.  Every plane-local certificate
(each plane's correction a function of that plane's two momenta, any degree or support) restricts to such Y.

Proof (weak duality, as in the Review 59 addendum).  The certificate gives Gaussian-integer factors B_k (r columns per momentum)
and Hermitian integer J_q with ||J_q|| <= s (checked: every absolute row sum of J_q^2, |Re|+|Im| per entry, is at most s^2).  With
X_q = [B_k : k over q], P_{q,+-} = X_q (I +- J_q/s) X_q^* / 2 are positive semidefinite and sum to sum_{k over q} B_k B_k^*; pairing
gives C >= sum_q tr(J_q X_q^* M_q X_q) / (s sum_q tr(X_q^* H_q X_q)).  At plane point q every phase has denominator
D_q = n_{m,u} n_{n,w} (n = a^2 + b^2); each term is scaled by Dall / D_q, Dall the product of all 32 axis denominators.

Exact products use Kronecker packing of rows into Python integers (signed slots, balanced decoding, explicit width bounds).
Integers only: no float, no fractions, no true division, no matrix library.  Usage: python3 -I -B verify8.py CERT TARGET_NUM TARGET_DEN"""
import gzip
import hashlib
import itertools
import pathlib
import struct
import sys
from collections import defaultdict

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import vol14c as V

N = 240
TAN_Q = ((5404, 3839), (-6785, 3664), (-1123, 1805), (494, 1405))
AXES = (
    ((5404, 3839), (6961, 1593), (-9243, 1565), (-4277, 2684), (-3839, 5404), (-119, 520), (1565, 9243), (1882, 2999)),
    ((-6785, 3664), (-2413, 2966), (-3121, 10449), (304, 2957), (3664, 6785), (3674, 2989), (10449, 3121), (-5311, 546)),
    ((-1123, 1805), (-477, 2885), (341, 1464), (2042, 2851), (1805, 1123), (14177, 2344), (-1464, 341), (-2851, 2042)),
    ((494, 1405), (320, 357), (1899, 911), (30026, 1641), (-1405, 494), (-357, 320), (-911, 1899), (-37, 677)),
)
G = 8


def gcd(a, b):
    while b:
        a, b = b, a % b
    return abs(a)


def plus_quarter(a, b):
    a, b = b + a, b - a
    if b < 0:
        a, b = -a, -b
    g = gcd(a, b)
    return a // g, b // g


def check_axes():
    for j in range(4):
        a, b = TAN_Q[j]
        for t in range(0, 8, 2):
            assert AXES[j][t] == (a, b), (j, t)
            a, b = plus_quarter(a, b)
        for t in range(8):
            assert AXES[j][t][1] > 0 and gcd(*AXES[j][t]) == 1


def packed_rows(rows_r, rows_i, width):
    """Pack each row (length L) of a Gaussian-integer matrix into two signed integers, slot width bits."""
    pr = []
    pi = []
    for xr, xi in zip(rows_r, rows_i):
        a = 0
        b = 0
        for j in range(len(xr)):
            a += xr[j] << (width * j)
            b += xi[j] << (width * j)
        pr.append(a)
        pi.append(b)
    return pr, pi


def left_multiply(ar, ai, n_rows, n_inner, pr, pi, width, length):
    """(A X) for A given as flat n_rows x n_inner Gaussian lists and X given by packed rows; returns decoded rows."""
    out_r = []
    out_i = []
    for i in range(n_rows):
        sr = 0
        si = 0
        base = i * n_inner
        for j in range(n_inner):
            u = ar[base + j]
            v = ai[base + j]
            if u:
                sr += u * pr[j]
                si += u * pi[j]
            if v:
                sr -= v * pi[j]
                si += v * pr[j]
        out_r.append(V.unpack_signed(sr, length, width))
        out_i.append(V.unpack_signed(si, length, width))
    return out_r, out_i


def width_for(bound):
    w = 64
    while bound >= (1 << (w - 1)):
        w += 64
    return w


def maxabs(rows):
    return max(max(map(abs, r)) for r in rows)


def read_certificate(path):
    raw = pathlib.Path(path).read_bytes()
    data = gzip.decompress(raw)
    assert len(data) % 8 == 0
    vals = struct.unpack("<" + "q" * (len(data) >> 3), data)
    g, r, s = vals[0], vals[1], vals[2]
    assert g == G and r > 0 and s > 0
    nk = G * G * G * G
    pos = 3
    B = []
    for k in range(nk):
        cols = []
        for c in range(r):
            re = list(vals[pos:pos + N])
            pos += N
            im = list(vals[pos:pos + N])
            pos += N
            cols.append((re, im))
        B.append(cols)
    L = r * G * G
    J = []
    for q in range(6 * G * G):
        jr = [[0] * L for _ in range(L)]
        ji = [[0] * L for _ in range(L)]
        for a in range(L):
            for b in range(a + 1):
                jr[a][b] = jr[b][a] = vals[pos]
                pos += 1
            for b in range(a):
                ji[a][b] = vals[pos]
                ji[b][a] = -vals[pos]
                pos += 1
        J.append((jr, ji))
    assert pos == len(vals)
    return hashlib.sha256(raw).hexdigest(), r, s, B, J


def contraction_ok(jr, ji, s):
    L = len(jr)
    width = width_for(2 * L * maxabs(jr + ji) * maxabs(jr + ji) + 1)
    pr, pi = packed_rows(jr, ji, width)
    flat_r = [x for row in jr for x in row]
    flat_i = [x for row in ji for x in row]
    sq_r, sq_i = left_multiply(flat_r, flat_i, L, L, pr, pi, width, L)
    worst = max(sum(abs(x) + abs(y) for x, y in zip(a, b)) for a, b in zip(sq_r, sq_i))
    return worst <= s * s, s * s - worst


def main():
    V.controls()
    check_axes()
    path, tnum, tden = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    digest, r, s, B, J = read_certificate(path)
    L = r * G * G
    print("CERTIFICATE|sha256=%s|grid=8^4|momenta=4096|plane_points=384|columns_per_momentum=%d|s_bits=%d|PASS" % (digest, r, s.bit_length()), flush=True)
    nrm = [[a * a + b * b for a, b in AXES[j]] for j in range(4)]
    zz = [[(b * b - a * a, 2 * a * b) for a, b in AXES[j]] for j in range(4)]
    dall = 1
    for j in range(4):
        for t in range(8):
            assert zz[j][t][0] * zz[j][t][0] + zz[j][t][1] * zz[j][t][1] == nrm[j][t] * nrm[j][t]
            dall *= nrm[j][t]
    K = list(itertools.product(range(G), repeat=4))
    row = V.row_builder()
    sys.path.insert(0, str(HERE))
    from stencil_fold import plane_stencils
    v_total = 0
    q_total = 0
    min_slack = None
    nq = 0
    for p, (m, n) in enumerate(V.PLANES):
        hst, mst = plane_stencils(row, (m, n))
        for u, w in itertools.product(range(G), repeat=2):
            num = {}
            for d in V.LOC:
                if sum(map(abs, d)) > 2 or any(d[j] for j in range(4) if j not in (m, n)):
                    continue
                acc = (1, 0)
                for j, t in ((m, u), (n, w)):
                    f = zz[j][t] if d[j] == 1 else ((zz[j][t][0], -zz[j][t][1]) if d[j] == -1 else (nrm[j][t], 0))
                    acc = V.gaussian_mul(acc, f)
                num[d] = acc
            dq = nrm[m][u] * nrm[n][w]
            weight = dall // dq
            assert weight * dq == dall
            hr = [0] * (N * N)
            hi = [0] * (N * N)
            for (d, a, b), c in hst.items():
                nr, ni = num[d]
                hr[a * N + b] += c * nr
                hi[a * N + b] += c * ni
            gr = [0] * (N * N)
            gi = [0] * (N * N)
            for (d, a, b), c in mst.items():
                nr, ni = num[d]
                gr[a * N + b] += c * nr
                gi[a * N + b] += c * ni
            mr, mi = gi, [-x for x in gr]          # D_q M = -i D_q (Omega/2)
            assert V.hermitian(hr, hi) and V.hermitian(mr, mi)
            fiber = [i for i, t in enumerate(K) if (t[m], t[n]) == (u, w)]
            assert len(fiber) == G * G
            xr = [[B[k][c][0][i] for k in fiber for c in range(r)] for i in range(N)]
            xi = [[B[k][c][1][i] for k in fiber for c in range(r)] for i in range(N)]
            xb = maxabs(xr + xi)
            wx = width_for(2 * N * max(max(map(abs, mr)), max(map(abs, mi)), max(map(abs, hr)), max(map(abs, hi))) * xb + 1)
            pr, pi = packed_rows(xr, xi, wx)
            yr, yi = left_multiply(mr, mi, N, N, pr, pi, wx, L)          # (D_q M) X
            hxr, hxi = left_multiply(hr, hi, N, N, pr, pi, wx, L)       # (D_q H) X
            den_q = sum(V.dot(a, c) + V.dot(b, e) for a, b, c, e in zip(xr, xi, hxr, hxi))
            # G = X^* (D_q M X): row a of G = sum_i conj(X_ia) * row i of Y
            wg = width_for(2 * N * xb * maxabs(yr + yi) + 1)
            qr, qi = packed_rows(yr, yi, wg)
            cxr = [x for i in range(L) for x in [xr[j][i] for j in range(N)]]
            cxi = [-x for i in range(L) for x in [xi[j][i] for j in range(N)]]
            g_r, g_i = left_multiply(cxr, cxi, L, N, qr, qi, wg, L)
            jr, ji = J[nq]
            num_q = sum(V.dot(a, c) + V.dot(b, e) for a, b, c, e in zip(jr, ji, g_r, g_i))
            ok, slack = contraction_ok(jr, ji, s)
            assert ok, "contraction bound failed at q=%d" % nq
            min_slack = slack if min_slack is None else min(min_slack, slack)
            v_total += num_q * weight
            q_total += den_q * weight
            nq += 1
        print("PLANE|%d%d|plane_points=%d|PASS" % (m, n, G * G), flush=True)
    q_total *= s
    assert q_total > 0
    print("VALUE|contraction_slack_min=%d|V/Q=%s" % (min_slack, V.decimal_digits(v_total, q_total, 12)), flush=True)
    if v_total * tden > tnum * q_total:
        print("VERDICT|PASS|C_plane>%d/%d_on_8^4_grid|original_anchor_only" % (tnum, tden))
    else:
        print("VERDICT|FAIL")
        sys.exit(1)


if __name__ == "__main__":
    main()
