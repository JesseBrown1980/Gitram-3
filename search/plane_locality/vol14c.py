#!/usr/bin/env python3
"""Integer-only verifier: the all-anchor family cannot certify C = 11 (Claude review 56, 18 December 2026).

Statement.  Take the Pythagorean momentum k_q with tan(k_j/2) = 5404/3839, -6785/3664, -1123/1805, 494/1405.  Let H(k) be the
flat curl symbol and M_{p,r}(k) = -(i/2) Om_{p,r}(k) the magnetic symbol of plane p whose plaquette edge sequence starts at
corner r (r = 0..3; r = 0 is review 53's form), both on the 240-dimensional block basis of the VOL14-C constrained space.
If Hermitian Y_p (one for each of the six planes) satisfy Y_p >= M_{p,r} and Y_p >= -M_{p,r} for every anchor r, and
sum_p Y_p <= t H(k_q), then t > 11.  So the reduced all-anchor family cannot certify the harmonic coefficient C_h <= 11.

Proof, by weak duality.  The certificate file gives Gaussian-integer matrices F_{p,r,s} (s = +, -) and G and a positive integer
eta.  Put P_{p,r,s} = F F^*, S_p = sum_{r,s} P_{p,r,s} and Z = S_0 + G G^* + eta I.
  (a) Every P_{p,r,s} and Z is positive semidefinite, being a Gram matrix (plus eta I with eta > 0).
  (b) Z - S_p is positive definite for each of the six planes.  Checked here: a rounded integer Cholesky factor L of
      A 4^k - tau I, with A = Z - S_p and tau = eta 2^(2k-1), and an exact residual E = A 4^k - tau I - L L^* whose largest
      Gershgorin row sum (|Re| + |Im| per entry) is below tau.  Then A 4^k >= (tau - |E|) I > 0.
  (c) Y_p >= 0, since 2 Y_p = (Y_p - M) + (Y_p + M).  With (b), tr(Z Y_p) >= tr(S_p Y_p).
  (d) tr(P_{p,r,+} (Y_p - M_{p,r})) >= 0 and tr(P_{p,r,-} (Y_p + M_{p,r})) >= 0.  Summed over r and s:
      tr(S_p Y_p) >= sum_r tr((P_{p,r,+} - P_{p,r,-}) M_{p,r}).
  (e) tr(Z (t H - sum_p Y_p)) >= 0.
So t tr(Z H) >= sum_p tr(Z Y_p) >= sum_{p,r} tr((P_{p,r,+} - P_{p,r,-}) M_{p,r}).  With D = prod_j (a_j^2 + b_j^2) the common
denominator of the phases, V = sum Re tr((P_+ - P_-) D M) and Q = Re tr(Z D H).  The script checks Q > 0 and V > 11 Q.

Everything is rebuilt here from the VOL14-C path definition: the 80-link tree, the 240 basis vectors (136 interior links and
26 face differences per direction), the path-averaged coarse links over 46656, the constrained rows 46656 h - R(L h), and the
plane forms folded onto the 33 block offsets by exact packed integer products.  The forms carry an overall factor 1/729
relative to review 53's data (no 27 on the projector); V and Q scale alike, so the ratio is unchanged.  The phase of offset
d is e^{i k.d} = num(d) / D, with num(d) = prod_j (z_j if d_j = 1, conj z_j if d_j = -1, a_j^2 + b_j^2 if d_j = 0) and
z_j = (b_j^2 - a_j^2) + 2 a_j b_j i.

Integers only: no float, no fractions, no true division, no matrix library.  The certificate came from an untrusted
floating-point interior-point search; nothing here trusts it beyond the integers it holds.
Scope: one momentum, the reduced all-anchor family only.  It says nothing against C_h <= 11 itself or against the
original-anchor system, which review 53's colour lemma needs alone.
Usage: python3 -I -B tests/ym4_anchor_family_nogo.py [CERTIFICATE]   (prints a receipt; exits 1 on any failure)."""
import gzip
import hashlib
import itertools
import operator
import pathlib
import struct
import sys
from collections import defaultdict
from math import isqrt

DEN = 46656
N = 240
TAN_HALF = ((5404, 3839), (-6785, 3664), (-1123, 1805), (494, 1405))
TARGET = 11
CERT_NAME = "HARMONIC-ANCHOR-FAMILY-NOGO-CERTIFICATE-20261218.txt.gz"
CERT_SHA256 = "812e7da1e670e44f41e6da2b71b1082adb718b254cc212169fcb95144fb7a95b"
LOC = list(itertools.product((-1, 0, 1), repeat=4))
PLANES = list(itertools.combinations(range(4), 2))
ZERO = (0, 0, 0, 0)
SIGNS = (1, 1, -1, -1)
MUL = operator.mul


def add(x, y):
    return tuple(map(operator.add, x, y))


def sub(x, y):
    return tuple(map(operator.sub, x, y))


def unit(i):
    return tuple(int(j == i) for j in range(4))


def block(x):
    return tuple((v + 1) // 3 for v in x)


def local(x):
    return tuple((v + 1) % 3 - 1 for v in x)


def dot(x, y):
    return sum(map(MUL, x, y))


# ---------------------------------------------------------------- the VOL14-C construction

def tree():
    t = set()
    for z in LOC:
        x = ZERO
        for i, v in enumerate(z):
            if v == 1:
                t.add((x, i))
                x = add(x, unit(i))
            if v == -1:
                x = sub(x, unit(i))
                t.add((x, i))
    assert len(t) == 80
    return t


def coarse_links():
    """L[mu]: the coarse link from block centre 0 to 3 e_mu, averaged over the VOL14-C paths, weights over DEN."""
    out = []
    for mu in range(4):
        row = defaultdict(int)
        count = 0
        total = 0
        for z in LOC:
            steps = [(i, v) for i, v in enumerate(z) if v]
            orders = list(itertools.permutations(steps))
            w, rem = divmod(DEN, 81 * len(orders) * len(orders))
            assert rem == 0
            for p in orders:
                for q in orders:
                    x = ZERO
                    for i, s in list(p) + [(mu, 1)] * 3 + [(i, -v) for i, v in reversed(q)]:
                        if s < 0:
                            x = sub(x, unit(i))
                        row[x, i] += s * w
                        if s > 0:
                            x = add(x, unit(i))
                    assert x == tuple(3 * int(i == mu) for i in range(4))
                    count += 1
                    total += w
        assert count == 10473 and total == DEN
        out.append({k: v for k, v in row.items() if v})
    return out


def basis():
    t = tree()
    b = defaultdict(dict)
    j = 0
    for x in LOC:
        for i in range(4):
            if x[i] != 1 and (x, i) not in t:
                b[x, i][j] = 1
                j += 1
    assert j == 136
    for mu in range(4):
        f = [x for x in LOC if x[mu] == 1]
        assert len(f) == 27
        for x in f[:-1]:
            b[x, mu][j] = 1
            b[f[-1], mu][j] = -1
            j += 1
    assert j == N
    return b


def row_builder():
    b = basis()
    L = coarse_links()
    face = []
    for mu in range(4):
        f = defaultdict(int)
        for (x, i), v in L[mu].items():
            for j, c in b[local(x), i].items():
                f[block(x), j] += v * c
        assert sum(v for (x, i), v in L[mu].items() if i == mu and x[mu] == 1) == DEN
        face.append({k: v for k, v in f.items() if v})

    def row(x, i):
        X = block(x)
        r = defaultdict(int)
        for j, c in b[local(x), i].items():
            r[X, j] += DEN * c
        if local(x)[i] == 1:
            for (Y, j), c in face[i].items():
                r[add(X, Y), j] -= c
        return {k: v for k, v in r.items() if v}
    return row


# ---------------------------------------------------------------- exact phases

def gaussian_mul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def phase_numerators():
    z = [((b * b - a * a), 2 * a * b) for a, b in TAN_HALF]
    n = [a * a + b * b for a, b in TAN_HALF]
    for (zr, zi), m in zip(z, n):
        assert zr * zr + zi * zi == m * m
    num = {}
    for d in LOC:
        if sum(map(abs, d)) > 2:
            continue
        acc = (1, 0)
        for j, v in enumerate(d):
            acc = gaussian_mul(acc, z[j] if v == 1 else ((z[j][0], -z[j][1]) if v == -1 else (n[j], 0)))
        num[d] = acc
    assert len(num) == 33
    den = 1
    for m in n:
        den *= m
    return num, den


# ---------------------------------------------------------------- packed exact products

BIAS = {}


def unpack_signed(value, n, width):
    """Balanced digits of a packed row: n signed slots of the given bit width (a multiple of 64)."""
    half = 1 << (width - 1)
    words = width >> 6
    if (n, width) not in BIAS:
        bias = 0
        for j in range(n):
            bias |= half << (width * j)
        BIAS[n, width] = bias
    v = value + BIAS[n, width]
    assert 0 <= v and v.bit_length() <= width * n
    raw = struct.unpack("<" + "Q" * (n * words), v.to_bytes(8 * n * words, "little"))
    if words == 1:
        return [c - half for c in raw]
    out = []
    for j in range(n):
        acc = 0
        for t in range(words):
            acc |= raw[j * words + t] << (64 * t)
        out.append(acc - half)
    return out


def fold_symbol(pairs, num, width=64):
    """sum over pairs of x^T y (sparse rows keyed (block, j)), folded to block offsets and evaluated at k: D times the form."""
    blocks = sorted({X for x, y in pairs for (X, j) in list(x) + list(y)})
    bi = {X: t for t, X in enumerate(blocks)}
    n = N * len(blocks)
    acc = defaultdict(int)
    budget = 0
    for x, y in pairs:
        if not x or not y:
            continue
        budget += max(map(abs, x.values())) * max(map(abs, y.values()))
        p = 0
        for (Y, j), v in y.items():
            p += v << (width * (bi[Y] * N + j))
        for (X, a), v in x.items():
            acc[bi[X] * N + a] += v * p
    assert budget < (1 << (width - 1))
    re = [0] * (N * N)
    im = [0] * (N * N)
    for i, value in acc.items():
        X = blocks[i // N]
        a = i % N
        digits = unpack_signed(value, n, width)
        for t in range(len(blocks)):
            d = sub(blocks[t], X)
            nr, ni = num[d]
            base = a * N
            seg = digits[t * N:(t + 1) * N]
            for bcol, c in enumerate(seg):
                if c:
                    re[base + bcol] += c * nr
                    im[base + bcol] += c * ni
    return re, im


def plane_symbols(row, num, plane):
    """D H_p(k) and the four D M_{p,r}(k) for one plane; M = -(i/2) Om and the folded magnetic sum is Om / 2."""
    m, n = plane
    pairs_h = []
    pairs_m = [[] for _ in range(4)]
    for x in LOC:
        rr = [row(x, m), row(add(x, unit(m)), n), row(add(x, unit(n)), m), row(x, n)]
        a = [{k: s * v for k, v in r.items()} for s, r in zip(SIGNS, rr)]
        curl = defaultdict(int)
        for r in a:
            for k, v in r.items():
                curl[k] += v
        curl = {k: v for k, v in curl.items() if v}
        pairs_h.append((curl, curl))
        for anchor in range(4):
            for i in range(4):
                y = defaultdict(int)
                for j in range(4):
                    sign = ((j - anchor) % 4 > (i - anchor) % 4) - ((j - anchor) % 4 < (i - anchor) % 4)
                    if sign:
                        for k, v in a[j].items():
                            y[k] += sign * v
                pairs_m[anchor].append((a[i], {k: v for k, v in y.items() if v}))
    h = fold_symbol(pairs_h, num)
    mags = []
    for anchor in range(4):
        re, im = fold_symbol(pairs_m[anchor], num)
        mags.append((im, [-v for v in re]))
    return h, mags


# ---------------------------------------------------------------- matrix helpers

def hermitian(re, im):
    for i in range(N):
        if im[i * N + i]:
            return False
        for j in range(i):
            if re[i * N + j] != re[j * N + i] or im[i * N + j] != -im[j * N + i]:
                return False
    return True


def retrace(ar, ai, br, bi):
    """Re tr(A B) for Hermitian A and B: sum of Re A_ij Re B_ij + Im A_ij Im B_ij."""
    return dot(ar, br) + dot(ai, bi)


def gram_budget(cols_r, cols_i):
    """A bound on every entry of F F^* (real and imaginary parts): sum over columns of 2 max|entry|^2."""
    budget = 0
    for cr, ci in zip(cols_r, cols_i):
        top = max(max(map(abs, cr)), max(map(abs, ci)))
        budget += 2 * top * top
    return budget


def gram_rows(cols_r, cols_i, width):
    """Packed rows of F F^* (real and imaginary parts) for F given by its columns."""
    pr = []
    pi = []
    for cr, ci in zip(cols_r, cols_i):
        a = 0
        b = 0
        for j in range(N):
            a += cr[j] << (width * j)
            b += ci[j] << (width * j)
        pr.append(a)
        pi.append(b)
    rows_r = []
    rows_i = []
    for i in range(N):
        sr = 0
        si = 0
        for cr, ci, a, b in zip(cols_r, cols_i, pr, pi):
            u = cr[i]
            v = ci[i]
            if u:
                sr += u * a
                si -= u * b
            if v:
                sr += v * b
                si += v * a
        rows_r.append(sr)
        rows_i.append(si)
    return rows_r, rows_i


def decode_rows(rows, width):
    out = []
    for r in rows:
        out.extend(unpack_signed(r, N, width))
    return out


def positive_definite(ar, ai, k, tau):
    """Rounded integer Cholesky of A 4^k - tau I, then the exact residual and its Gershgorin bound."""
    s = 2 * k
    lr = [[] for _ in range(N)]
    li = [[] for _ in range(N)]
    for j in range(N):
        rj = lr[j]
        ij = li[j]
        d = (ar[j * N + j] << s) - tau - dot(rj, rj) - dot(ij, ij)
        if d <= 0:
            return False, "pivot %d not positive" % j
        ljj = isqrt(d)
        for i in range(j + 1, N):
            ri = lr[i]
            ii = li[i]
            re = (ar[i * N + j] << s) - dot(ri, rj) - dot(ii, ij)
            im = (ai[i * N + j] << s) - dot(ii, rj) + dot(ri, ij)
            ri.append((2 * re + ljj) // (2 * ljj))
            ii.append((2 * im + ljj) // (2 * ljj))
        rj.append(ljj)
        ij.append(0)
    rowsum = [0] * N
    for i in range(N):
        for j in range(i + 1):
            m = j + 1
            er = (ar[i * N + j] << s) - (tau if i == j else 0) - dot(lr[i][:m], lr[j][:m]) - dot(li[i][:m], li[j][:m])
            ei = (ai[i * N + j] << s) - dot(li[i][:m], lr[j][:m]) + dot(lr[i][:m], li[j][:m])
            e = abs(er) + abs(ei)
            rowsum[i] += e
            if i != j:
                rowsum[j] += e
    worst = max(rowsum)
    if worst >= tau:
        return False, "residual row sum not below tau"
    return True, "residual_bits=%d|tau_bits=%d" % (worst.bit_length(), tau.bit_length())


def decimal_digits(num, den, digits):
    q, r = divmod(num, den)
    out = []
    for _ in range(digits):
        r *= 10
        d, r = divmod(r, den)
        out.append(str(d))
    return "%d.%s" % (q, "".join(out))


# ---------------------------------------------------------------- certificate

def read_certificate(path):
    raw = pathlib.Path(path).read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    text = gzip.decompress(raw).decode("ascii")
    lines = text.split("\n")
    assert lines[-1] == ""
    lines.pop()
    pos = 0

    def take():
        nonlocal pos
        line = lines[pos]
        pos += 1
        return line

    assert take() == "YM4-FAMILY-NOGO-CERTIFICATE v1"
    head, scale = take().split()
    assert head == "S"
    tan = take().split()
    assert tan[0] == "TAN" and [int(v) for v in tan[1:]] == [v for ab in TAN_HALF for v in ab]
    head, eta = take().split()
    assert head == "ETA"
    eta = int(eta)
    assert eta > 0

    def columns(count):
        cr = []
        ci = []
        for _ in range(count):
            vals = [int(v) for v in take().split()]
            assert len(vals) == 2 * N
            cr.append(vals[0::2])
            ci.append(vals[1::2])
        return cr, ci

    factors = {}
    for p in range(6):
        for r in range(4):
            for s in range(2):
                parts = take().split()
                assert parts[0] == "F" and [int(v) for v in parts[1:4]] == [p, r, s]
                factors[p, r, s] = columns(int(parts[4]))
    parts = take().split()
    assert parts[0] == "GE"
    ge = columns(int(parts[1]))
    assert take() == "END" and pos == len(lines)
    return digest, int(scale), eta, factors, ge


def gram_width(budget):
    width = 64
    while budget >= (1 << (width - 1)):
        width += 64
    return width


def controls():
    """Small checks of the packed decoder, the Gram rows and the positive-definiteness test."""
    assert unpack_signed((-5) + (7 << 64) + ((-1) << 128), 3, 64) == [-5, 7, -1]
    rng = [((i * 7919 + j * 104729) % 2001) - 1000 for i in range(4) for j in range(N)]
    cr = [rng[t * N:(t + 1) * N] for t in range(2)]
    ci = [rng[(t + 2) * N:(t + 3) * N] for t in range(2)]
    assert gram_budget(cr, ci) < (1 << 63)
    rows_r, rows_i = gram_rows(cr, ci, 64)
    gr = decode_rows(rows_r, 64)
    gi = decode_rows(rows_i, 64)
    for i in (0, 17, 239):
        for j in (0, 101, 239):
            er = sum(cr[t][i] * cr[t][j] + ci[t][i] * ci[t][j] for t in range(2))
            ei = sum(ci[t][i] * cr[t][j] - cr[t][i] * ci[t][j] for t in range(2))
            assert (gr[i * N + j], gi[i * N + j]) == (er, ei)
    eye = [0] * (N * N)
    zero = [0] * (N * N)
    for i in range(N):
        eye[i * N + i] = 1 << 40
    ok, _ = positive_definite(eye, zero, 8, 1 << 47)
    assert ok
    bad = list(eye)
    bad[5 * N + 5] = -1
    ok, _ = positive_definite(bad, zero, 8, 1 << 47)
    assert not ok
    near = list(eye)
    near[3 * N + 4] = near[4 * N + 3] = 1 << 40
    ok, _ = positive_definite(near, zero, 8, 1 << 47)
    assert not ok
    print("CONTROLS|packed_decoder=PASS|gram_rows=PASS|positive_definite_accepts_identity=PASS|rejects_negative_pivot=PASS|rejects_singular_pair=PASS", flush=True)


def main():
    controls()
    path = sys.argv[1] if len(sys.argv) > 1 else str(pathlib.Path(__file__).resolve().parent.parent.joinpath("docs", "certificate-atlas", CERT_NAME))
    digest, scale, eta, factors, ge = read_certificate(path)
    assert digest == CERT_SHA256, digest
    cols = sum(len(c[0]) for c in factors.values())
    print("CERTIFICATE|sha256=%s|scale_bits=%d|columns=%d|correction_columns=%d|eta_bits=%d|PASS" % (digest, scale, cols, len(ge[0]), eta.bit_length()), flush=True)

    num, den = phase_numerators()
    print("PHASES|offsets=33|denominator_digits=%d|unit_modulus=PASS" % len(str(den)), flush=True)
    row = row_builder()

    # Z = S_0 + G G^* + eta I.
    def plane_sum(p):
        """S_p and the four differences P_{p,r,+} - P_{p,r,-}, decoded from packed rows under one entry bound."""
        budget = sum(gram_budget(*factors[p, r, s]) for r in range(4) for s in range(2))
        width = gram_width(budget)
        rows_r = [0] * N
        rows_i = [0] * N
        diffs = []
        for r in range(4):
            pr, pi = gram_rows(*factors[p, r, 0], width)
            mr, mi = gram_rows(*factors[p, r, 1], width)
            rows_r = [a + u + v for a, u, v in zip(rows_r, pr, mr)]
            rows_i = [a + u + v for a, u, v in zip(rows_i, pi, mi)]
            diffs.append((decode_rows([u - v for u, v in zip(pr, mr)], width), decode_rows([u - v for u, v in zip(pi, mi)], width)))
        return decode_rows(rows_r, width), decode_rows(rows_i, width), diffs

    s0r, s0i, diffs0 = plane_sum(0)
    width = gram_width(gram_budget(*ge))
    gr, gi = gram_rows(ge[0], ge[1], width)
    ger = decode_rows(gr, width)
    gei = decode_rows(gi, width)
    zr = [a + c for a, c in zip(s0r, ger)]
    zi = [a + c for a, c in zip(s0i, gei)]
    for i in range(N):
        zr[i * N + i] += eta
    assert hermitian(zr, zi)
    print("DUAL|Z=S_0+GG*+eta_I|hermitian=PASS|gram_construction=PSD", flush=True)

    k = 24
    tau = eta << (2 * k - 1)
    v_total = 0
    dhr = [0] * (N * N)
    dhi = [0] * (N * N)
    for p, plane in enumerate(PLANES):
        if p == 0:
            spr, spi, diffs = s0r, s0i, diffs0
        else:
            spr, spi, diffs = plane_sum(p)
        ar = [a - c for a, c in zip(zr, spr)]
        ai = [a - c for a, c in zip(zi, spi)]
        assert hermitian(ar, ai)
        ok, info = positive_definite(ar, ai, k, tau)
        if not ok:
            print("PLANE|%d%d|Z-S_p_positive_definite=FAIL|%s" % (plane[0], plane[1], info), flush=True)
            sys.exit(1)
        (hr, hi), mags = plane_symbols(row, num, plane)
        assert hermitian(hr, hi)
        dhr = [a + c for a, c in zip(dhr, hr)]
        dhi = [a + c for a, c in zip(dhi, hi)]
        part = 0
        for anchor in range(4):
            mr, mi = mags[anchor]
            assert hermitian(mr, mi)
            wr, wi = diffs[anchor]
            assert hermitian(wr, wi)
            part += retrace(mr, mi, wr, wi)
        v_total += part
        print("PLANE|%d%d|Z-S_p_positive_definite=PASS|%s|anchors=4|magnetic_hermitian=PASS" % (plane[0], plane[1], info), flush=True)
    assert hermitian(dhr, dhi)
    q_total = retrace(dhr, dhi, zr, zi)
    assert q_total > 0
    print("VALUE|Q=Re_tr(Z_DH)_positive=PASS|V/Q=%s" % decimal_digits(v_total, q_total, 10), flush=True)
    if v_total > TARGET * q_total:
        print("VERDICT|PASS|all_anchor_family_needs_t>11_at_k_q")
    else:
        print("VERDICT|FAIL")
        sys.exit(1)
    print("SCOPE|one_momentum|reduced_all_anchor_family_only|C_h<=11_itself_OPEN|original_anchor_system_OPEN")


if __name__ == "__main__":
    main()
