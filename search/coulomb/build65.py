"""Review 65: per-plaquette data. Rebuilds S*G (integer) exactly as review 53's symbol_exact.py, then for each
of the 486 plaquette classes (81 base positions in a block x 6 planes) stores the integer rows of S*G on the
plaquette's 4 links with TRUE block offsets (relative to block 0). Checks: H0 and the plane magnetic forms
rebuilt from the classes equal review 53's symbol_exact.npz exactly (integers)."""
import os, sys, time
os.environ['YM_MC'] = '3'
import numpy as np, scipy.sparse as sp
sys.path.insert(0, '/home/claude/r52/struct'); sys.path.insert(0, '/home/claude/r52')
import bgH as b
from census52 import paths, occurrences
t0 = time.time(); DEN = 46656; S = 27 * DEN
rows, cols, vals = [], [], []
for mu in range(4):
    acc = {}
    for w, seq in paths(mu):
        occ, _ = occurrences(seq)
        for (x, ax), s in occ:
            acc[(x, ax)] = acc.get((x, ax), 0) + w * s
    for X in range(b.NB):
        base = 3 * b.COARSE[X]; e = X * 4 + mu
        for (x, ax), v in acc.items():
            if v:
                rows.append(e); cols.append(int(b.sidx(base + np.array(x))) * 4 + ax); vals.append(v)
Lint = sp.csr_matrix((np.array(vals, dtype=np.int64), (rows, cols)), shape=(b.NB * 4, b.NLK)); Lint.sum_duplicates()
inner = np.nonzero(b.KIND == 0)[0]
r, c, v = list(inner), list(inner), [27] * len(inner)
for fl in b.FACES:
    for i in fl:
        for j in fl:
            r.append(i); c.append(j); v.append((27 if i == j else 0) - 1)
P27 = sp.csr_matrix((np.array(v, dtype=np.int64), (r, c)), shape=(b.NLK, b.NLK))
r, c = [], []
for e, fl in enumerate(b.FACES):
    r += list(fl); c += [e] * 27
R = sp.csr_matrix((np.ones(len(r), dtype=np.int64), (r, c)), shape=(b.NLK, b.NB * 4))
TS = (DEN * P27 - R @ (Lint @ P27)).tocsr()
inner_types = sorted({int(b.LINK_TYPE[l]) for l in inner})
lt = {(int(b.LINK_BLOCK[l]), int(b.LINK_TYPE[l])): l for l in range(b.NLK)}
r, c, v = [], [], []
for X in range(b.NB):
    base = X * 240
    for j, t in enumerate(inner_types):
        r.append(lt[(X, t)]); c.append(base + j); v.append(1)
    for mu in range(4):
        fl = b.FACES[X * 4 + mu]; fl = fl[np.argsort([b.LINK_TYPE[l] for l in fl])]
        for j in range(26):
            r += [fl[j], fl[26]]; c += [base + 136 + mu * 26 + j] * 2; v += [1, -1]
Q = sp.csr_matrix((np.array(v, dtype=np.int64), (r, c)), shape=(b.NLK, b.NB * 240))
GS = (TS @ Q).tocsr()
print(f'S*G built [{time.time()-t0:.0f}s]', flush=True)
rep = (b.COARSE + 1) % 3 - 1
def blk_rel(Y, B):   # true offset of block Y relative to block B (assumes |coord| <= 1)
    return ((b.COARSE[Y] - b.COARSE[B] + 1) % 3) - 1
# G row support check: every link's columns lie within {-1,0,1}^4 of its own block
maxoff = 0
for l in range(b.NLK):
    row = GS.getrow(l); B = b.LINK_BLOCK[l]
    for Y in set(row.indices // 240):
        d = b.COARSE[Y] - b.COARSE[B]
        dd = ((d + 1) % 3) - 1
        maxoff = max(maxoff, np.abs(dd).sum())
print('max l1 offset of a G row from its link block:', maxoff, flush=True)
planes = [(m, n) for m in range(4) for n in range(m + 1, 4)]
sgn = [1, 1, -1, -1]
blk0 = np.nonzero(b.BLOCK_OF_SITE == 0)[0]
CL = []   # per class: plane index, base site, 4 links, and rows dict {offset tuple: 4x240 int array}
for x in blk0:
    for pi, (m, n) in enumerate(planes):
        xm = int(b.sidx(b.SITES[x] + b.unit(m))); xn = int(b.sidx(b.SITES[x] + b.unit(n)))
        Lk = [x * 4 + m, xm * 4 + n, xn * 4 + m, x * 4 + n]
        blocks = {}
        for i, l in enumerate(Lk):
            row = GS.getrow(l).tocoo(); Bl = b.LINK_BLOCK[l]
            off_link = blk_rel(Bl, 0)
            for cc, vv in zip(row.col, row.data):
                Y = cc // 240
                d = tuple(int(t) for t in (off_link + blk_rel(Y, Bl)))
                blocks.setdefault(d, np.zeros((4, 240), dtype=np.int64))[i, cc % 240] += vv
        CL.append((pi, int(x), Lk, blocks))
print(f'{len(CL)} classes; max blocks per class {max(len(c[3]) for c in CL)} [{time.time()-t0:.0f}s]', flush=True)
# exact check: H0X and OMX from classes. H0 = sum_P (K_P G)^T (K_P G); Om_p = sum_P G^T Om_P G
D = np.load('/home/claude/r53/symbol_exact.npz'); offs = [tuple(o) for o in D['offs']]; oi = {o: i for i, o in enumerate(offs)}
Om4 = np.zeros((4, 4), dtype=np.int64)
for i in range(4):
    for j in range(i + 1, 4):
        Om4[i, j] = 2 * sgn[i] * sgn[j]; Om4[j, i] = -2 * sgn[i] * sgn[j]
H0c = np.zeros_like(D['H0X']); OMc = np.zeros_like(D['OMX']); bad = 0
for (pi, x, Lk, blocks) in CL:
    kv = {d: np.array(sgn, dtype=np.int64) @ Bm for d, Bm in blocks.items()}
    for d1, B1 in blocks.items():
        for d2, B2 in blocks.items():
            # block-row-0 entry at offset (d2 - d1) after translating by -d1: rows of block d1 couple to block d2
            dd = tuple(int(t) for t in np.array(d2) - np.array(d1))
            if dd not in oi: bad += 1; continue
            H0c[oi[dd]] += np.outer(kv[d1], kv[d2])
            OMc[pi, oi[dd]] += B1.T @ Om4 @ B2
print('offsets outside the 33:', bad)
print('H0 exact match:', np.array_equal(H0c, D['H0X']), ' Om exact match:', np.array_equal(OMc, D['OMX']), f'[{time.time()-t0:.0f}s]')
np.savez_compressed('classes65.npz', pi=np.array([c[0] for c in CL]), x=np.array([c[1] for c in CL]),
    loc=np.array([b.LOC_OF_SITE[c[1]] for c in CL]),
    offs=np.array([[d for d in c[3]] for c in CL], dtype=object) if False else np.zeros(1),
    **{f'c{ci}_{"_".join(str(t+1) for t in d)}': Bm for ci, c in enumerate(CL) for d, Bm in c[3].items()})
print('saved')
