"""Review 64: exact spectrum structure of the curl Gram symbol at all 16 symmetric momenta (python-flint, integer only).
Natural units: A^*A = H0X / S^2 (S = 27 * 46656).  Reports factor degrees and every rational eigenvalue with multiplicity."""
import os, itertools, numpy as np, flint, json
HERE = os.path.dirname(os.path.abspath(__file__))
D = np.load(os.path.join(HERE, '..', 'review63', 'symbol_exact.npz')); offs = [tuple(int(t) for t in o) for o in D['offs']]; H0X = D['H0X']; S2 = int(D['S']) ** 2
out = {}
for t in itertools.product((0, 1), repeat=4):
    sgn = [(-1) ** sum(a * b for a, b in zip(t, d)) for d in offs]
    Hk = sum(int(s) * H0X[i].astype(object) for i, s in enumerate(sgn))
    fac = flint.fmpz_mat([[int(v) for v in row] for row in Hk]).charpoly().factor()
    rat, irr = {}, []
    for f, e in fac[1]:
        if f.degree() == 1:
            c = f.coeffs(); q = flint.fmpq(-c[0], c[1]) / S2; rat[str(q)] = e
        else: irr.append((f.degree(), e))
    lam = np.linalg.eigvalsh(Hk.astype(float))[0] / S2
    nrat = sum(rat.values()); out[''.join(map(str, t))] = {'rational': rat, 'irreducible (deg, mult)': sorted(irr, reverse=True), 'lambda_min_natural': lam}
    print(''.join(map(str, t)), f'#pi={sum(t)}  rational eigenvalues {dict(sorted(rat.items(), key=lambda kv: float(flint.fmpq(*map(int, kv[0].split("/"))) if "/" in kv[0] else float(kv[0]))))}  ({nrat} of 240)  irreducible {sorted(irr, reverse=True)}  lambda_min {lam:.8f}', flush=True)
json.dump(out, open(os.path.join(HERE, 'algid_symmetric.json'), 'w'), indent=1, default=str)
