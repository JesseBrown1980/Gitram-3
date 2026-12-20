"""Review 65f driver: exact bracket of max over the 81 ternary momenta and the 64 aligned sign patterns of
lambda_max(M_sigma(k), H0(k)), i.e. the aligned-field harmonic coefficient on the 9^4 periodic lattice.
Usage: tdrive.py OMX_KEY DIV search_output margin_micro
Lower bound: exact Rayleigh quotient of an integer witness (found by the integer search pwr65t) in Eisenstein form.
Upper bound: one c = cn/cd for every (k, sigma); positive definiteness of cn*Hs - cd*Ms by pd63 at every pair, up to the
exact conjugation symmetry (k, sigma) <-> (-k, -sigma). Integer arithmetic only."""
import sys, itertools, subprocess
from math import isqrt
from tern65 import Form, run_pd63, rayleigh

key, div, sout, margin = sys.argv[1], int(sys.argv[2]), sys.argv[3], int(sys.argv[4])
form = Form('symbol_coulomb_anchors.npz', key, div)
pts = [(m, s) for m in itertools.product(range(3), repeat=4) for s in range(64)]
vals = [int(l.split()[1]) for l in open(sout)]
assert len(vals) == len(pts)
best = max(range(len(pts)), key=lambda i: vals[i])
(mb, sb), lam_micro = pts[best], vals[best]
print(f'search: best momentum m = {mb} (k = 2 pi m / 3), sigma mask {sb}, estimate {lam_micro / 1e6:.6f}' if False else
      f'search: best momentum m = {mb}, sigma mask {sb}, estimate {lam_micro} x 1e-6', flush=True)
# witness at the best pair
q = ' '.join(f'{x} -1' for x in mb) + f' {sb} 300 1\n'
out = subprocess.run(['./pwr65t', 'sym_H.bin', f'sym_{key}.bin', str(div)], input=q, capture_output=True, text=True).stdout.split('\n')
xy = [tuple(int(t) for t in l.split()) for l in out[1:241]]
R3 = isqrt(3 * 10 ** 12)                       # sqrt(3) * 10^6, integer
u = [x for x, y in xy]; v = [(y * 10 ** 6 + R3 // 2) // R3 for x, y in xy]   # psi ~ x + i y = u + sqrt(-3) v
num, den = rayleigh(form, mb, sb, u, v)        # sqrt(3) * lambda_max >= num/den
low_1e8 = isqrt((num * num * 10 ** 16) // (3 * den * den)) if num > 0 else 0   # floor(1e8 * num/(den*sqrt3)) (up to 1)
print(f'LOWER: lambda_max(M_sigma, H0) at m={mb}, sigma={sb} >= num/(den*sqrt3) = {low_1e8} x 1e-8 (exact witness)', flush=True)
# upper bound: c/sqrt3 with c = cn/cd, chosen from the search maximum plus a margin
cd = 10 ** 4
target = lam_micro + margin                    # micro units, for lambda
cn = isqrt(3 * target * target * cd * cd // 10 ** 12) + 1   # cn/cd >= sqrt(3) * target * 1e-6
up_1e8 = isqrt((cn * cn * 10 ** 16) // (3 * cd * cd)) + 1
print(f'UPPER candidate: c = {cn}/{cd}, c/sqrt3 <= {up_1e8} x 1e-8', flush=True)
canon = [(m, s) for (m, s) in pts if (m, s) <= (tuple((-x) % 3 for x in m), s ^ 63)]
fails = []
for i, (m, s) in enumerate(canon):
    T, sh = form.pd_matrix(m, s, cn, cd)
    r = run_pd63(T)
    if not r.startswith('PD'): fails.append((m, s, r[:40]))
    if i % 200 == 0: print(f'  checked {i}/{len(canon)}, failures {len(fails)}', flush=True)
print(f'UPPER: pairs checked {len(canon)} (of {len(pts)}, conjugation symmetry), failures {len(fails)}', flush=True)
for f in fails[:10]: print('  FAIL', f)
if not fails:
    print(f'RESULT|form={key}/{div}|grid=ternary_81|aligned_sigma=64|lower_1e8={low_1e8}|upper_1e8={up_1e8}|c={cn}/{cd}|PASS')
