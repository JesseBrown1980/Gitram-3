"""CJS-01E/F driver (floating point, exploratory, untrusted).
python3 cjs_f.py N colour(0|1) m1 [m2 ...]   with each m written as four digits, e.g. 1000 0100.
Several coarse waves at once (one chain over the subgroup they generate); colour=1 gives each wave an independent SU(2)
polarisation, colour=0 the aligned charged sector."""
import sys, os, numpy as np, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
exec(open(os.path.join(HERE, 'bloch_cjs.py')).read())
exec(open(os.path.join(HERE, 'multi_cjs.py')).read())
N = int(sys.argv[1]); colour = bool(int(sys.argv[2])); ms = [tuple(int(c) for c in a) for a in sys.argv[3:]]
log = lambda s: print(s, flush=True)
W = MultiWave(ms, N, colour=colour)
log(f'waves {ms} N={N} colour={colour}: nodes {len(W.nodes)}, dim {len(W.nodes) * W.nc * 240}, parameters {W.nx} [{time.time()-t0:.0f}s]')
rng = np.random.default_rng(11)
kseeds = [np.zeros(4), np.array([0, 0, np.pi, 0.]), np.full(4, np.pi)] + [rng.uniform(0, 2 * np.pi, 4) for _ in range(5)]
xseeds = [rng.normal(size=W.nx) for _ in range(6)]
if not any(ms[0]):            # constant field first: seed at the harmonic optimum (all six planes, one colour) plus a small wave
    kseeds.append(np.array([0, 0, 0, np.pi]))
    for sc in (0.0, 0.2, 0.5):
        x = sc * rng.normal(size=W.nx); x[:6] = 0; x[(2 if colour else 0) * 6:(2 if colour else 0) * 6 + 6] = 1
        if colour: x[:18] += 0.05 * rng.normal(size=18)
        xseeds.append(x)
scr = sorted(((W.solve(k, x / W.angle(x))[0], ki, xi) for ki, k in enumerate(kseeds) for xi, x in enumerate(xseeds)), reverse=True)
log(f'screen best {scr[0][0]:.4f} [{time.time()-t0:.0f}s]')
res = []
for lam, ki, xi in scr[:5]:
    best, k, x = W.optimise(kseeds[ki], xseeds[xi], iters=(25 if colour else 12), log=log); res.append((best, k, x))
    log(f'   seed ({ki},{xi}) {lam:.4f} -> {best:.5f} [{time.time()-t0:.0f}s]')
b_ = max(res, key=lambda r: r[0])
tag = f'{N}_{int(colour)}_' + '_'.join(''.join(map(str, m)) for m in ms)
log(f'RESULT-F {tag} slope {b_[0]:.5f} k {np.round(np.mod(b_[1], 2*np.pi), 5).tolist()}')
os.makedirs(os.path.join(HERE, 'results'), exist_ok=True); np.save(os.path.join(HERE, 'results', f'cjsf_{tag}.npy'), np.array([b_[0], *b_[1], *b_[2]]))
