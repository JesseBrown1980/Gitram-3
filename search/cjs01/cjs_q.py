"""CJS-01 (floating point, exploratory, untrusted). Driver: python3 cjs_q.py N m0 m1 m2 m3 [nseed] [ntop]  -> best averaged joint slope for the wave q = 2 pi m / N."""
import sys, numpy as np, itertools, time
import os; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); exec(open(os.path.join(HERE, 'bloch_cjs.py')).read())
N = int(sys.argv[1]); m = [int(t) for t in sys.argv[2:6]]; nseed = int(sys.argv[6]) if len(sys.argv) > 6 else 6
ntop = int(sys.argv[7]) if len(sys.argv) > 7 else 4
W = Wave(m, N)
rng = np.random.default_rng(1)
log = lambda s: print(s, flush=True)
results = []
kseeds = [np.zeros(4), np.full(4, np.pi), np.array([0, 0, np.pi, 0.])] + [rng.uniform(0, 2 * np.pi, 4) for _ in range(nseed)]
xseeds = [np.eye(W.nx)[j] for j in range(min(W.nx, 4))] + [rng.normal(size=W.nx) for _ in range(2)]
# quick screen: every (k seed, x seed) once, then optimise the best few
scr = []
for ki, k in enumerate(kseeds):
    for xi, x in enumerate(xseeds):
        lam = W.solve(k, x / W.angle(x))[0]; scr.append((lam, ki, xi))
scr.sort(reverse=True)
log(f'q = 2pi*{m}/{N}: screen best {scr[0][0]:.4f} [{time.time()-t0:.0f}s]')
for lam, ki, xi in scr[:ntop]:
    best, k, x = W.optimise(kseeds[ki], xseeds[xi], log=log)
    results.append((best, k, x)); log(f'   seed ({ki},{xi}) screen {lam:.4f} -> {best:.5f} [{time.time()-t0:.0f}s]')
best = max(results, key=lambda r: r[0])
log(f'RESULT N={N} m={m} slope {best[0]:.5f} k {np.round(np.mod(best[1], 2*np.pi), 5).tolist()} x {np.round(best[2], 5).tolist()}')
os.makedirs(os.path.join(HERE, 'results'), exist_ok=True); np.save(f'{HERE}/results/cjsq_{N}_{"".join(map(str, m))}.npy', np.array([best[0], *best[1], *best[2]]))
