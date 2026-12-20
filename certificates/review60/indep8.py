"""Independent recheck of an 8^4-grid certificate (Claude, review 60): symbols from review 53's symbol_exact.npz (bgH
construction, 729 x repository scale), exact per-axis Gaussian-rational phases, numpy object arrays of Python integers.
Usage: indep8.py CERT.i64.gz"""
import os, sys, gzip, itertools, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); from verify8 import AXES
D53 = np.load(os.path.join(HERE, '..', 'review63', 'symbol_exact.npz')); OFFS = [tuple(int(x) for x in o) for o in D53['offs']]
H0X = D53['H0X']; OMX = D53['OMX']; PL = [(a, b) for a in range(4) for b in range(a + 1, 4)]
sp = np.load(os.path.join(HERE, 'stencils_planes.npz')); HPm = sp['HP'] * 729          # per-plane curl, review-53 scale (only used for Q)
spo = [tuple(int(x) for x in o) for o in sp['OFFS']]; HP = np.zeros((6, len(OFFS), 240, 240), dtype=np.int64)
for i, d in enumerate(spo): HP[:, OFFS.index(d)] = HPm[:, i]
assert np.array_equal(HP.sum(0), H0X)          # per-plane split sums exactly to review 53's H
def gm(a, b): return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])
Z = [[(b * b - a * a, 2 * a * b) for a, b in AXES[j]] for j in range(4)]; NN = [[a * a + b * b for a, b in AXES[j]] for j in range(4)]
def form(stack, m, n, u, w):
    re = np.zeros((240, 240), dtype=object); im = np.zeros((240, 240), dtype=object)
    for o, d in enumerate(OFFS):
        if any(d[j] for j in range(4) if j not in (m, n)) or not np.any(stack[o]): continue
        acc = (1, 0)
        for j, t in ((m, u), (n, w)):
            acc = gm(acc, Z[j][t] if d[j] == 1 else ((Z[j][t][0], -Z[j][t][1]) if d[j] == -1 else (NN[j][t], 0)))
        A = stack[o].astype(object); re = re + A * acc[0]; im = im + A * acc[1]
    return re, im
raw = gzip.decompress(open(sys.argv[1], 'rb').read()); v = np.frombuffer(raw, dtype='<i8')
G, r, s = int(v[0]), int(v[1]), int(v[2]); assert G == 8; L = r * 64; pos = 3
Bv = v[pos:pos + 4096 * r * 2 * 240].reshape(4096, r, 2, 240); pos += 4096 * r * 2 * 240
K = list(itertools.product(range(8), repeat=4)); Vt = 0; Qt = 0; Dall = 1
for j in range(4):
    for t in range(8): Dall *= NN[j][t]
nq = 0; worst_ok = True
for p, (m, n) in enumerate(PL):
    for u, w in itertools.product(range(8), repeat=2):
        cnt = L * (L + 1) // 2 + L * (L - 1) // 2; blk = v[pos:pos + cnt]; pos += cnt
        Jr = np.zeros((L, L), dtype=object); Ji = np.zeros((L, L), dtype=object); c = 0
        for a in range(L):
            Jr[a, :a + 1] = blk[c:c + a + 1]; c += a + 1; Ji[a, :a] = blk[c:c + a]; c += a
        Jr = Jr + np.tril(Jr, -1).T; Ji = Ji - Ji.T
        J2r = Jr.dot(Jr) - Ji.dot(Ji); J2i = Jr.dot(Ji) + Ji.dot(Jr)
        worst_ok &= max(sum(abs(int(x)) + abs(int(y)) for x, y in zip(J2r[k], J2i[k])) for k in range(L)) <= s * s
        fib = [i for i, t in enumerate(K) if (t[m], t[n]) == (u, w)]
        Xr = np.concatenate([Bv[k, :, 0, :].T for k in fib], axis=1).astype(object); Xi = np.concatenate([Bv[k, :, 1, :].T for k in fib], axis=1).astype(object)
        o_r, o_i = form(OMX[p], m, n, u, w); assert all(int(x) % 2 == 0 for x in o_r.flat) and all(int(x) % 2 == 0 for x in o_i.flat)
        mr, mi = o_i // 2, -(o_r // 2)
        MXr = mr.dot(Xr) - mi.dot(Xi); MXi = mr.dot(Xi) + mi.dot(Xr)
        Gr = Xr.T.dot(MXr) + Xi.T.dot(MXi); Gi = Xr.T.dot(MXi) - Xi.T.dot(MXr)
        hr, hi = form(HP[p], m, n, u, w)
        HXr = hr.dot(Xr) - hi.dot(Xi); HXi = hr.dot(Xi) + hi.dot(Xr)
        wq = Dall // (NN[m][u] * NN[n][w])
        Vt += int((Jr * Gr).sum() + (Ji * Gi).sum()) * wq          # Re tr(J G) for Hermitian J, G
        Qt += int((Xr * HXr).sum() + (Xi * HXi).sum()) * wq
        nq += 1
    print('plane', (m, n), 'done', flush=True)
assert pos == len(v); Qt *= s
q, rem = divmod(Vt, Qt); dg = ''
for _ in range(12): rem *= 10; d, rem = divmod(rem, Qt); dg += str(d)
print(f'INDEPENDENT_8x8x8x8|norm(J)<=s: {worst_ok}|V/Q = {q}.{dg}', flush=True)
