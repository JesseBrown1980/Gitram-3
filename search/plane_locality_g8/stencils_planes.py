"""Exact plane stencils from the VOL14-C path definition (integer construction from vol14c.py; numpy only to store).
Writes stencils.npz: OFFS (33 x 4), H (33 x 240 x 240, all planes summed), OM (6 x 33 x 240 x 240, anchor 0, Omega itself),
in the repository's scale (1/729 of review 53's symbol data).  M_p(k) = -(i/2) sum_d e^{i k.d} OM[p, d]."""
import sys, itertools, numpy as np
from collections import defaultdict
import vol14c as V
N = V.N
OFFS = [d for d in V.LOC if sum(map(abs, d)) <= 2]; OI = {d: i for i, d in enumerate(OFFS)}
def fold_offsets(pairs, out, scale=1):
    blocks = sorted({X for x, y in pairs for (X, j) in list(x) + list(y)}); bi = {X: t for t, X in enumerate(blocks)}
    n = N * len(blocks); width = 64; acc = defaultdict(int); budget = 0
    for x, y in pairs:
        if not x or not y: continue
        budget += max(map(abs, x.values())) * max(map(abs, y.values()))
        p = 0
        for (Y, j), v in y.items(): p += v << (width * (bi[Y] * N + j))
        for (X, a), v in x.items(): acc[bi[X] * N + a] += v * p
    assert budget < (1 << 63)
    for i, value in acc.items():
        X = blocks[i // N]; a = i % N; digits = V.unpack_signed(value, n, width)
        for t in range(len(blocks)):
            o = OI[V.sub(blocks[t], X)]; seg = np.array(digits[t * N:(t + 1) * N], dtype=object)
            nz = np.nonzero(seg)[0]
            for b in nz: out[o, a, b] += scale * int(seg[b])
def main():
    row = V.row_builder()
    H = np.zeros((6, len(OFFS), N, N), dtype=object); OM = np.zeros((6, len(OFFS), N, N), dtype=object)
    for p, (m, n) in enumerate(V.PLANES):
        pairs_h, pairs_m = [], []
        for x in V.LOC:
            rr = [row(x, m), row(V.add(x, V.unit(m)), n), row(V.add(x, V.unit(n)), m), row(x, n)]
            a = [{k: s * v for k, v in r.items()} for s, r in zip(V.SIGNS, rr)]
            curl = defaultdict(int)
            for r in a:
                for k, v in r.items(): curl[k] += v
            curl = {k: v for k, v in curl.items() if v}; pairs_h.append((curl, curl))
            for i in range(4):
                y = defaultdict(int)
                for j in range(4):
                    if j != i:
                        for k, v in a[j].items(): y[k] += (1 if j > i else -1) * v
                pairs_m.append((a[i], {k: v for k, v in y.items() if v}))
        fold_offsets(pairs_h, H[p]); fold_offsets(pairs_m, OM[p], 2)
        print('plane', (m, n), 'folded', flush=True)
    assert max(abs(int(v)) for v in H.flat) < (1 << 62) and max(abs(int(v)) for v in OM.flat) < (1 << 62)
    np.savez_compressed(sys.argv[1] if len(sys.argv) > 1 else 'stencils_planes.npz', OFFS=np.array(OFFS), HP=H.astype(np.int64), OM=OM.astype(np.int64))
if __name__ == '__main__': main()
