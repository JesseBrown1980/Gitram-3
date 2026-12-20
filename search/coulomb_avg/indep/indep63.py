"""Review 63 independent check of an exported Gram certificate (cert_*.npz from export63.py).
Fold check in Python integers (object arrays, no overflow possible), written separately from export63's re-fold;
positive definiteness by pd63 (separate C implementation).  Reads only the certificate and review 53's symbol."""
import os, sys, subprocess, struct, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
cert = np.load(sys.argv[1], allow_pickle=False); D = np.load(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'symbol_exact.npz'))
CN, CD = int(cert['CN']), int(cert['CD']); PM = [[tuple(int(t) for t in m) for m in P] for P in cert['PM']]
RM = [tuple(int(t) for t in m) for m in cert['RM']]; n = 240
H = {tuple(int(t) for t in o): D['H0X'][i].astype(object) for i, o in enumerate(D['offs'])}
OM = [{tuple(int(t) for t in o): D['OMX'][p, i].astype(object) for i, o in enumerate(D['offs'])} for p in range(6)]
Sr = [cert['Sr'][p].astype(object) for p in range(6)]; Si = [cert['Si'][p].astype(object) for p in range(6)]; R = cert['R'].astype(object)
zero = np.zeros((n, n), dtype=object)
real, imag = {}, [{} for _ in range(6)]
def add(dct, d, X): dct[d] = dct.get(d, zero) + X
for p in range(6):
    for a, ma in enumerate(PM[p]):
        for c, mc in enumerate(PM[p]):
            d = tuple(y - x for x, y in zip(ma, mc))
            add(real, d, Sr[p][a*n:(a+1)*n, c*n:(c+1)*n]); add(imag[p], d, Si[p][a*n:(a+1)*n, c*n:(c+1)*n])
for a, ma in enumerate(RM):
    for c, mc in enumerate(RM):
        add(real, tuple(y - x for x, y in zip(ma, mc)), R[a*n:(a+1)*n, c*n:(c+1)*n])
bad = 0
for d, X in real.items():
    want = CN * H[d] if d in H else zero
    bad += int(not (X == want).all())
for d in H: bad += int(d not in real)
for p in range(6):
    for d, X in imag[p].items():
        want = -(CD * OM[p][d]) // 2 if d in OM[p] else zero
        bad += int(not (X == want).all())
    for d in OM[p]:
        if any(v != 0 for v in OM[p][d].ravel()): bad += int(d not in imag[p])
assert all((2 * OM[p][d] % 2 == 0).all() for p in range(6) for d in OM[p])
print(f'FOLDS: {len(real)} real offsets, {sum(len(x) for x in imag)} imaginary plane offsets, mismatches {bad}', flush=True)
assert bad == 0
def pd(Ar, Ai):
    nn = Ar.shape[0]; buf = struct.pack('<2q', nn, int(Ai is not None)) + np.ascontiguousarray(Ar.astype(np.int64)).astype('<i8').tobytes()
    if Ai is not None: buf += np.ascontiguousarray(Ai.astype(np.int64)).astype('<i8').tobytes()
    return subprocess.run([os.path.join(HERE, 'pd63')], input=buf, capture_output=True).stdout.decode().strip()
ok = True
for p in range(6):
    r = pd(cert['Sr'][p], cert['Si'][p]); print(f'S{p}: {r}', flush=True); ok &= r.startswith('PD')
r = pd(cert['R'], None); print(f'R: {r}', flush=True); ok &= r.startswith('PD')
print('INDEPENDENT CHECK', 'PASS' if ok else 'FAIL', f'C = {CN}/{CD}')
