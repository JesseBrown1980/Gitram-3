"""Background-dependent constrained Hessian for the b=3 VOL14-C/D construction.
(Copy of the project's reviews/15-bgH.py, unchanged except for this docstring line.)

Fluctuations: U_l -> U_l exp(x_l), x_l a pure-imaginary quaternion (3-vector).
Action: sum_p (1 - Re U_p).  At U = 1 its Hessian is d^T d (one copy per colour),
matching the D1/D2 normalisation (1/2)||dA||^2.
Constraint: Y = L_U x, the derivative of the VOL14-C map B(U)_e = V_e/|V_e| in the
coordinates B(U)_e exp(Y_e).  Gauge section: x = 0 on the coordinate-ordered tree
of every block.  Coordinates z in the fixed block-local space Z (tree-zero,
crossing mean zero per face, per colour) with T_U = I - R_U L_U, R_U = R (L_U R)^-1.
Constrained Hessian on Z:  H_U = (T_U P)^T W_U (T_U P).

Periodic fine lattice of side 3*Mc.  Exploratory floating point, not a certificate.
"""
import itertools
import os
import numpy as np
import scipy.sparse as sp

Mc = int(os.environ.get("YM_MC", "4"))  # coarse torus side (default 4)
Lf = 3 * Mc
NS = Lf ** 4
NLK = NS * 4
N = NLK * 3
NB = Mc ** 4
SITES = np.array(list(itertools.product(range(Lf), repeat=4)))
E3 = np.array([[0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]], float)
LOC = list(itertools.product((-1, 0, 1), repeat=4))
LTYPES = [(x, m) for x in LOC for m in range(4)]
LTIDX = {l: i for i, l in enumerate(LTYPES)}


# ---------------------------------------------------------------- quaternions
def qmul(a, b):
    aw, ax, ay, az = np.moveaxis(a, -1, 0)
    bw, bx, by, bz = np.moveaxis(b, -1, 0)
    return np.stack([aw * bw - ax * bx - ay * by - az * bz,
                     aw * bx + ax * bw + ay * bz - az * by,
                     aw * by - ax * bz + ay * bw + az * bx,
                     aw * bz + ax * by - ay * bx + az * bw], -1)


def qconj(a):
    return a * np.array([1.0, -1.0, -1.0, -1.0])


def qexp(v):
    th = np.linalg.norm(v, axis=-1, keepdims=True)
    s = np.where(th > 1e-300, np.sin(th) / np.where(th > 1e-300, th, 1.0), 1.0)
    return np.concatenate([np.cos(th), s * v], -1)


def qangle(q):
    return np.arctan2(np.linalg.norm(q[..., 1:], axis=-1), q[..., 0])


def qlog(q):
    n = np.linalg.norm(q[..., 1:], axis=-1)
    th = np.arctan2(n, q[..., 0])
    f = np.where(n > 1e-300, th / np.where(n > 1e-300, n, 1.0), 1.0)
    return q[..., 1:] * f[..., None]


def adj(q, v):  # Ad(q) v for unit q, v 3-vector
    vq = np.concatenate([np.zeros(v.shape[:-1] + (1,)), v], -1)
    return qmul(qmul(q, vq), qconj(q))[..., 1:]


# ---------------------------------------------------------------- geometry
def sidx(s):
    s = np.mod(s, Lf)
    return ((s[..., 0] * Lf + s[..., 1]) * Lf + s[..., 2]) * Lf + s[..., 3]


def unit(m, k=1):
    v = np.zeros(4, int)
    v[m] = k
    return v


def bidx(X):
    X = np.mod(X, Mc)
    return ((X[..., 0] * Mc + X[..., 1]) * Mc + X[..., 2]) * Mc + X[..., 3]


BLOCK_OF_SITE = bidx((SITES + 1) // 3)
LOC_OF_SITE = SITES - 3 * ((SITES + 1) // 3)
COARSE = np.array(list(itertools.product(range(Mc), repeat=4)))


def path(z):
    out = []
    for i, v in enumerate(z):
        out += [(i, 1 if v > 0 else -1)] * abs(v)
    return out


def tree_local():
    t = set()
    for z in LOC:
        x = np.zeros(4, int)
        for m, s in path(z):
            if s > 0:
                t.add((tuple(x), m))
                x = x + unit(m)
            else:
                x = x - unit(m)
                t.add((tuple(x), m))
    assert len(t) == 80
    return t


TREE = tree_local()


def link_kind():
    """per global link: 0 internal non-tree, 1 tree, 2 crossing (face of its block)."""
    kind = np.zeros(NLK, int)
    for li in range(NLK):
        s, m = divmod(li, 4)
        loc = tuple(LOC_OF_SITE[s])
        if (loc, m) in TREE:
            kind[li] = 1
        elif loc[m] == 1:
            kind[li] = 2
    return kind


KIND = link_kind()
LINK_BLOCK = BLOCK_OF_SITE[np.arange(NLK) // 4]
LINK_TYPE = np.array([LTIDX[(tuple(LOC_OF_SITE[li // 4]), li % 4)] for li in range(NLK)])


def face_links():
    """coarse link e = b*4+m  ->  array of its 27 crossing fine links."""
    F = [[] for _ in range(NB * 4)]
    for li in np.nonzero(KIND == 2)[0]:
        F[LINK_BLOCK[li] * 4 + li % 4].append(li)
    F = np.array(F)
    assert F.shape == (NB * 4, 27)
    return F


FACES = face_links()


def build_P():
    rows, cols, vals = [], [], []
    inner = np.nonzero(KIND == 0)[0]
    for a in range(3):
        rows.append(inner * 3 + a); cols.append(inner * 3 + a); vals.append(np.ones(len(inner)))
    for f in FACES:
        I, J = np.meshgrid(f, f, indexing="ij")
        blk = np.eye(27) - 1.0 / 27
        for a in range(3):
            rows.append((I * 3 + a).ravel()); cols.append((J * 3 + a).ravel()); vals.append(blk.ravel())
    return sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(N, N))


P = build_P()


# ---------------------------------------------------------------- backgrounds
def identity_bg():
    U = np.zeros((NS, 4, 4))
    U[..., 0] = 1
    return U


def plaquette_angles(U):
    out = []
    for m in range(4):
        for n in range(m + 1, 4):
            xm, xn = sidx(SITES + unit(m)), sidx(SITES + unit(n))
            Up = qmul(qmul(qmul(U[:, m], U[xm, n]), qconj(U[xn, m])), qconj(U[:, n]))
            out.append(qangle(Up))
    return np.concatenate(out)


# ---------------------------------------------------------------- Wilson Hessian
def wilson_hessian(U):
    idx, H = [], []
    s = np.array([1, 1, -1, -1], float)
    for m in range(4):
        for n in range(m + 1, 4):
            x = np.arange(NS)
            xm, xn = sidx(SITES + unit(m)), sidx(SITES + unit(n))
            l = np.stack([x * 4 + m, xm * 4 + n, xn * 4 + m, x * 4 + n], 1)
            A0, A1, A2, A3 = U[x, m], U[xm, n], qconj(U[xn, m]), qconj(U[x, n])
            A01 = qmul(A0, A1); A012 = qmul(A01, A2); A23 = qmul(A2, A3)
            Up = qmul(A012, A3)
            g = [A0, A01, A01, A012]
            h = [qmul(A1, A23), A23, A23, A3]
            one = np.zeros_like(A0); one[:, 0] = 1
            mm = {(0, 1): A1, (0, 2): A1, (0, 3): qmul(A1, A2), (1, 2): one, (1, 3): A2, (2, 3): A2}
            Hp = np.zeros((NS, 12, 12))
            for i in range(4):
                Hp[:, 3 * i:3 * i + 3, 3 * i:3 * i + 3] = np.eye(3) * Up[:, 0, None, None]
            for (i, j), mij in mm.items():
                G = qmul(h[j], g[i])
                blk = np.stack([qmul(qmul(G, E3[a]), mij)[:, 1:] for a in range(3)], 1)  # [p,a,b]
                blk *= s[i] * s[j]
                Hp[:, 3 * i:3 * i + 3, 3 * j:3 * j + 3] = blk
                Hp[:, 3 * j:3 * j + 3, 3 * i:3 * i + 3] = np.transpose(blk, (0, 2, 1))
            idx.append(l); H.append(Hp)
    return np.concatenate(idx), np.concatenate(H)


def action(U):
    return float(np.sum(1 - np.cos(plaquette_angles(U))))


# ---------------------------------------------------------------- VOL14-C map and L_U
def _steps_product(U, start_rel, steps, Xs):
    k = len(Xs)
    facs, links = [], []
    r = np.array(start_rel)
    for m, sg in steps:
        if sg > 0:
            li = sidx(Xs + r) * 4 + m
            facs.append(U[li // 4, m]); links.append(((tuple(r), m), +1, li))
            r = r + unit(m)
        else:
            r = r - unit(m)
            li = sidx(Xs + r) * 4 + m
            facs.append(qconj(U[li // 4, m])); links.append(((tuple(r), m), -1, li))
    one = np.zeros((k, 4)); one[:, 0] = 1
    n = len(facs)
    pre = [one]
    for f in facs:
        pre.append(qmul(pre[-1], f))
    suf = [one] * (n + 1)
    for i in range(n - 1, -1, -1):
        suf[i] = qmul(facs[i], suf[i + 1])
    ins = []
    for i, (rel, sg, li) in enumerate(links):
        if sg > 0:
            ins.append((rel, +1, li, pre[i + 1], suf[i + 1]))
        else:
            ins.append((rel, -1, li, pre[i], suf[i]))
    return pre[-1], ins


def vol14c_map(U, with_derivative=False):
    """B(U) for every coarse link (array NB*4 x 4); optionally L_U (sparse 3*NB*4 x N)."""
    Xs = 3 * COARSE
    k = len(Xs)
    Bout = np.zeros((NB * 4, 4))
    rows, cols, vals = [], [], []
    for mu in range(4):
        y0 = unit(mu, 3)
        terms = []
        V = np.zeros((k, 4))
        for z in LOC:
            conns = sorted(set(itertools.permutations(path(z))))
            nc = len(conns)
            Abar = np.zeros((k, 4)); Ains = []
            Cbar = np.zeros((k, 4)); Cins = []
            for c in conns:
                prod, ins = _steps_product(U, (0, 0, 0, 0), list(c), Xs)
                Abar += prod / nc; Ains += [(i, 1.0 / nc) for i in ins]
                rev = [(m, -sg) for m, sg in reversed(c)]
                prod, ins = _steps_product(U, tuple(y0 + np.array(z)), rev, Xs)
                Cbar += prod / nc; Cins += [(i, 1.0 / nc) for i in ins]
            M, Mins = _steps_product(U, z, [(mu, 1)] * 3, Xs)
            V += qmul(qmul(Abar, M), Cbar) / 81
            terms.append((Abar, Ains, M, Mins, Cbar, Cins))
        nV = np.linalg.norm(V, axis=1)
        B = V / nV[:, None]
        Bout[bidx(COARSE) * 4 + mu] = B
        if not with_derivative:
            continue
        Bbar = qconj(B)
        acc = {}
        for Abar, Ains, M, Mins, Cbar, Cins in terms:
            MC = qmul(M, Cbar); AM = qmul(Abar, M)
            groups = [(Ains, None, MC), ([(i, 1.0) for i in Mins], Abar, Cbar), (Cins, AM, None)]
            for ins, left, right in groups:
                for (rel, sg, li, pre, suf), w in ins:
                    pf = pre if left is None else qmul(left, pre)
                    sf = suf if right is None else qmul(suf, right)
                    Lq = qmul(Bbar, pf)
                    blk = np.stack([qmul(qmul(Lq, E3[a]), sf)[:, 1:] for a in range(3)], 2)
                    blk *= (sg * w / 81) / nV[:, None, None]
                    key = rel
                    if key in acc:
                        acc[key][0] += blk
                    else:
                        acc[key] = [blk, li]
        e = bidx(COARSE) * 4 + mu
        for rel, (blk, li) in acc.items():
            for c in range(3):
                for a in range(3):
                    rows.append(e * 3 + c); cols.append(li * 3 + a); vals.append(blk[:, c, a])
    if not with_derivative:
        return Bout
    L = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(NB * 12, N))
    L.sum_duplicates()
    return Bout, L


class Hessian:
    def __init__(self, U):
        self.U = U
        self.idx, self.Hp = wilson_hessian(U)
        self.B, self.L = vol14c_map(U, True)
        self.LP = (self.L @ P).tocsr()
        LR = np.zeros((NB * 4, 3, 3))
        Lc = self.L.tocsc()
        for e, f in enumerate(FACES):
            for a in range(3):
                cols = f * 3 + a
                LR[e, :, a] = np.asarray(Lc[e * 3:e * 3 + 3][:, cols].sum(axis=1)).ravel()
        self.LR = LR
        inv = np.linalg.inv(LR)
        rows, cols, vals = [], [], []
        for e, f in enumerate(FACES):
            for c in range(3):
                for a in range(3):
                    rows.append(f * 3 + c); cols.append(np.full(27, e * 3 + a)); vals.append(np.full(27, inv[e, c, a]))
        self.RU = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(N, NB * 12))
        self.RUt = self.RU.T.tocsr()
        self.LPt = self.LP.T.tocsr()

    def W(self, x):
        x3 = x.reshape(NLK, 3)
        xs = x3[self.idx].reshape(len(self.idx), 12)
        y = np.einsum("pij,pj->pi", self.Hp, xs).reshape(-1, 3)
        fl = self.idx.ravel()
        return np.stack([np.bincount(fl, weights=y[:, c], minlength=NLK) for c in range(3)], 1).ravel()

    def TP(self, x):
        return P @ x - self.RU @ (self.LP @ x)

    def TPt(self, y):
        return P @ y - self.LPt @ (self.RUt @ y)

    def A(self, x):
        return self.TPt(self.W(self.TP(x)))
