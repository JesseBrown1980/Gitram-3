"""Review 65f, sixfold grid shard: the 18^4 periodic lattice (6 blocks per side) splits exactly into the 1296 coarse
momenta k = 2*pi*m/6, m in {0..5}^4; every phase is a sixth root of unity, so the harmonic pencil has entries in the
Eisenstein integers (tern65.py, N = 6).  This shard takes the momenta with index = shard (mod nshards) and
  1. estimates lambda_max(M_sigma(k), H0(k)) for all 64 aligned sign patterns with the integer search pwr65t (untrusted);
  2. proves c*Hs - Ms > 0, i.e. lambda_max < c/sqrt(3) with c = cn/cd, for every pair it owns up to the exact
     conjugation symmetry (k, sigma) <-> (-k, -sigma), with the independent integer checker pd63.
Usage: shard6.py OMX_KEY DIV SHARD NSHARDS CN CD OUT"""
import sys, itertools, subprocess
import numpy as np
from tern65 import Form, run_pd63

key, div, shard, nsh, cn, cd, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]), sys.argv[7]
d = np.load('symbol_coulomb_anchors.npz')
with open('sym_H.bin', 'wb') as f: f.write(d['offs'].astype(np.int32).tobytes()); f.write(d['H0X'].astype(np.int64).tobytes())
open(f'sym_{key}.bin', 'wb').write(d[key].astype(np.int64).tobytes())
moms = [m for i, m in enumerate(itertools.product(range(6), repeat=4)) if i % nsh == shard]
q = ''.join(' '.join(f'{x} -2' for x in m) + f' {s} 70 0\n' for m in moms for s in range(64))
res = subprocess.run(['./pwr65t', 'sym_H.bin', f'sym_{key}.bin', str(div)], input=q, capture_output=True, text=True).stdout.split('\n')
est = {}
for (m, s), line in zip([(m, s) for m in moms for s in range(64)], res):
    est[(m, s)] = int(line.split()[1]) if line.startswith('LAMBDA') else None
top = sorted(est.items(), key=lambda kv: -(kv[1] or 0))[:5]
form = Form('symbol_coulomb_anchors.npz', key, div, N=6)
canon = [(m, s) for m in moms for s in range(64) if (m, s) <= (tuple((-x) % 6 for x in m), s ^ 63)]
fails = []
for (m, s) in canon:
    T, sh = form.pd_matrix(m, s, cn, cd)
    r = run_pd63(T)
    if not r.startswith('PD'): fails.append((m, s, est.get((m, s)), r[:30]))
with open(out, 'w') as f:
    f.write(f'SHARD6|form={key}/{div}|shard={shard}/{nsh}|momenta={len(moms)}|pairs_searched={len(est)}|c={cn}/{cd}'
            f'|pd_pairs={len(canon)}|pd_failures={len(fails)}\n')
    for (m, s), v in top: f.write(f'TOP m={m} sigma={s} estimate_micro={v}\n')
    for fl in fails: f.write(f'FAIL {fl}\n')
print(open(out).read())
