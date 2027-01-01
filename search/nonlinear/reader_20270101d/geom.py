# Own geometry: one block, two blocks; paths of a face; identity; inequalities (a),(b),(c); Lemma 1. Floating point.
import numpy as np
from itertools import product, permutations
from collections import defaultdict
AX = range(4)
def add(x, a, k=1):
    y = list(x); y[a] += k; return tuple(y)
def block_sites(c): return list(product(*[(c[j]-1, c[j], c[j]+1) for j in AX]))
def block_links(c): return [(x, a) for x in block_sites(c) for a in AX if x[a] < c[a]+1]
def face_links(c, mu): return [(x, mu) for x in block_sites(c) if x[mu] == c[mu]+1]
def squares(links):
    S = set(links); out = []
    for x in sorted({l[0] for l in links}):
        for a in AX:
            for b in range(a+1, 4):
                q = [((x, a), 1), ((add(x, a), b), 1), ((add(x, b), a), -1), ((x, b), -1)]
                if all(l in S for l, _ in q): out.append(q)
    return out
def face_paths(mu=0):
    """list of (weight, reduced word [(link,sign),...]) for face from block 0 to block 3e_mu"""
    out = []
    for z in product((-1, 0, 1), repeat=4):
        od = list(permutations([a for a in AX if z[a]]))
        for l in od:
            for r in od:
                steps = [(a, z[a]) for a in l] + [(mu, 1)]*3 + [(a, -z[a]) for a in reversed(r)]
                x = (0, 0, 0, 0); w = []
                for a, s in steps:
                    y = add(x, a, s); e = ((x if s > 0 else y), a)
                    if w and w[-1] == (e, -s): w.pop()
                    else: w.append((e, s))
                    x = y
                assert x == add((0, 0, 0, 0), mu, 3)
                out.append((1/81/len(od)**2, w))
    return out
def incidence(links, sites):
    """B: (B eta)_l = eta_x - eta_y"""
    ix = {s: i for i, s in enumerate(sites)}
    M = np.zeros((len(links), len(sites)))
    for i, (x, a) in enumerate(links):
        if x in ix: M[i, ix[x]] += 1
        y = add(x, a)
        if y in ix: M[i, ix[y]] -= 1
    return M
def curlmat(links, sq):
    ix = {l: i for i, l in enumerate(links)}
    D = np.zeros((len(sq), len(links)))
    for p, q in enumerate(sq):
        for l, s in q: D[p, ix[l]] += s
    return D
def nullspace(A):
    u, s, vt = np.linalg.svd(A, full_matrices=True)
    r = (s > 1e-9).sum(); return vt[r:].T
if __name__ == '__main__':
    O = (0, 0, 0, 0); L = block_links(O); sq = squares(L)
    print('links, squares in block', len(L), len(sq))
    sites = [s for s in block_sites(O) if s != O]
    B = incidence(L, sites); C = curlmat(L, sq)
    Z = nullspace(B.T); print('slice dim', Z.shape[1])
    n = np.array([sum(1 for j in AX if j != a and x[j] != 0) for x, a in L])
    H = Z.T@C.T@C@Z
    w = np.linalg.eigvalsh(H); print('(a) min eig of curl^2 on slice', w[0], ' -> constant', 1/w[0], ' claimed 100/199 =', 100/199)
    print('(a) multiplicity of lowest', (abs(w-w[0]) < 1e-8).sum())
    import scipy.linalg as sl
    g = sl.eigh(Z.T@np.diag(n)@Z, H, eigvals_only=True); print('(b) best constant', g[-1], ' claimed', 1.25)
    # two blocks
    c1 = (3, 0, 0, 0); F = face_links(O, 0); L2 = L+block_links(c1)+F; sq2 = squares(L2)
    Fs = set(F); between = [q for q in sq2 if any(l in Fs for l, _ in q)]; inside = [q for q in sq2 if not any(l in Fs for l, _ in q)]
    print('two blocks: links, between, inside', len(L2), len(between), len(inside))
    s1 = [s for s in block_sites(c1) if s != c1]
    con = np.hstack([incidence(L2, sites+s1)*0])
    ins = [l for l in L2 if l not in Fs]
    BB = np.zeros((len(L2), 160))
    Bi = incidence(L, sites); Bj = incidence(block_links(c1), s1)
    BB[:216, :80] = Bi; BB[216:432, 80:] = Bj
    sx = np.zeros((len(L2), 1)); sx[432:, 0] = 1
    Z2 = nullspace(np.hstack([BB, sx]).T); print('dim', Z2.shape[1], '= 136*2+26 =', 136*2+26)
    Cb = curlmat(L2, between); Ci = curlmat(L2, inside)
    R = 2.7*Cb.T@Cb+.51*Ci.T@Ci; X = np.diag([0.]*432+[1.]*27)
    v = np.linalg.eigvalsh(Z2.T@(R-X)@Z2); print('(c) min eig of difference', v[0])
    g, V = sl.eigh(Z2.T@X@Z2, Z2.T@R@Z2); print('(c) ratio lhs/rhs max', g[-1])
    xo = Z2@V[:, -1]; print('   extremal: between, inside, x^2', xo@Cb.T@Cb@xo, xo@Ci.T@Ci@xo, xo@X@xo)
    # paths
    P = face_paths(0); EP = sum(w*len(p) for w, p in P); EP2 = sum(w*len(p)**2 for w, p in P)
    print('paths', len(P), 'E|P|', EP, 635/81, 'E|P|^2', EP2, 5321/81, 'max', max(len(p) for _, p in P), 'sumw', sum(w for w, _ in P))
    assert all(len({l for l, _ in p}) == len(p) for _, p in P)
    assert all(sum(1 for l, _ in p if l in Fs) == 1 for _, p in P)
    m = defaultdict(float)
    for w, p in P:
        for l, s in p: m[l] += w*s
    print('crossing weights', {round(m[l]*27, 9) for l in F})
    for nm, ls, c in (('B', L, O), ("B'", block_links(c1), c1)):
        G = incidence(ls, block_sites(c)); mm = np.array([m[l] for l in ls])
        f, res, *_ = np.linalg.lstsq(G, mm, rcond=None); print('identity', nm, 'residual', abs(G@f-mm).max())
    # Lemma 1 by LP (only the extreme kinds)
    from scipy.optimize import linprog
    def lp(links, D, eq, i):
        c = np.zeros(len(links)); c[i] = -1
        r = linprog(c, A_ub=np.vstack([D, -D]), b_ub=np.ones(2*len(D)), A_eq=eq, b_eq=np.zeros(len(eq)), bounds=(None, None), method='highs'); return -r.fun
    print('Lemma 1a', {round(lp(L, C, B.T, i), 6) for i in range(0, 216, 17)})
    mean = np.zeros(len(L2))
    for i, l in enumerate(L2): mean[i] = m[l]
    D2 = curlmat(L2, sq2)
    for y in ((1, 0, 0, 0), (1, 1, 0, 0), (1, 1, 1, 0), (1, 1, 1, 1)):
        print('Lemma 1b', y, lp(L2, D2, np.vstack([BB.T, mean]), L2.index((y, 0))))
