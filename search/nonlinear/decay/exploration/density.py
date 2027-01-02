"""Floating point, not evidence.  Second derivatives of the logarithms of the two densities of Review 144, section 4 of Draft 9, along unit directions, at C = 1, at 0 and at the walls of K.
Block: determinant of (gauge, slice) -> links of one block, 648 rows.  Face: radial factors of the 27 crossing links and det(ds/dv), s from the mean over all paths.  Bounds of the text: 440000 and 80000."""
import itertools
import sys
import numpy as np

rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
sites = list(itertools.product((-1, 0, 1), repeat=4))
at = {p: i for i, p in enumerate(sites)}
links = [(p, a) for p in sites for a in range(4) if p[a] < 1]
step = lambda p, a, n=1: p[:a] + (p[a] + n,) + p[a + 1:]
grad = np.zeros((216, 81))
for k, (p, a) in enumerate(links):
    grad[k, at[p]], grad[k, at[step(p, a)]] = 1, -1
free = [i for i in range(81) if i != at[(0, 0, 0, 0)]]
u, sv, _ = np.linalg.svd(grad[:, free], full_matrices=True)
slice_ = u[:, 80:]
print("smallest singular value of the anchored gradient: 1/%.3f" % (1 / sv.min()))


def cross(v):
    return np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])


def rot(b):
    """Ad(e^b), e^b a unit quaternion, and the integral of Ad(e^{tb})"""
    n, c = np.linalg.norm(b), cross(b)
    if n < 1e-12:
        return np.eye(3) + 2 * c, np.eye(3) + c
    c = c / n
    return np.eye(3) + np.sin(2 * n) * c + (1 - np.cos(2 * n)) * c @ c, np.eye(3) + (1 - np.cos(2 * n)) / (2 * n) * c + (1 - np.sin(2 * n) / (2 * n)) * c @ c


def block(b):
    M = np.zeros((648, 648))
    for k, (p, a) in enumerate(links):
        r, d = rot(b[k])
        row = slice(3 * k, 3 * k + 3)
        for site, m in ((at[p], np.eye(3)), (at[step(p, a)], -r)):
            if site in free:
                j = free.index(site)
                M[row, 3 * j:3 * j + 3] += m
        for i in range(136):
            M[row, 240 + 3 * i:243 + 3 * i] = slice_[k, i] * d
    return np.linalg.slogdet(M)[1]


def qmul(a, b):
    return np.stack([a[..., 0] * b[..., 0] - (a[..., 1:] * b[..., 1:]).sum(-1)] + [a[..., 0] * b[..., i] + b[..., 0] * a[..., i] + a[..., j] * b[..., k] - a[..., k] * b[..., j] for i, j, k in ((1, 2, 3), (2, 3, 1), (3, 1, 2))], -1)


def qexp(b):
    n = np.linalg.norm(b, axis=-1, keepdims=True)
    return np.concatenate([np.cos(n), np.sinc(n / np.pi) * b], -1)


cubes = [(p, a) for shift in (0, 3) for p, a in links for p in [step(p, 0, shift)]] + [(step(p, 0, 1), 0) for p in sites if p[0] == 0]
name = {e: i for i, e in enumerate(cubes)}
words, weight = [], []
for z in sites:
    orders = list(itertools.permutations([a for a in range(4) if z[a]]))
    for left in orders:
        for right in orders:
            p, w = (0, 0, 0, 0), []
            for a, n in [(a, z[a]) for a in left] + [(0, 1)] * 3 + [(a, -z[a]) for a in reversed(right)]:
                y = step(p, a, n)
                w.append((name[min(p, y), a], n))
                p = y
            words.append(w + [(len(cubes), 1)] * (11 - len(w)))
            weight.append(1 / (81 * len(orders) ** 2))
index, sign, weight = np.array([[e for e, _ in w] for w in words]), np.array([[n for _, n in w] for w in words]), np.array(weight)


def mean(b, v):
    """imaginary part of (mean over the paths) e^{-v}; b on 432 internal and 27 crossing links"""
    f = np.concatenate([b, np.zeros((1, 3))])[index] * sign[..., None]
    g = qexp(f[:, 0])
    for i in range(1, f.shape[1]):
        g = qmul(g, qexp(f[:, i]))
    return qmul((weight[:, None] * g).sum(0), qexp(-v))[1:]


def face(b, x, v):
    full = lambda s: np.concatenate([b, x + s])
    s, e = v.copy(), 1e-4
    diff = lambda f, z: np.stack([(f(z + e * d) - f(z - e * d)) / (2 * e) for d in np.eye(3)], 1)
    for _ in range(4):
        s = s - np.linalg.solve(diff(lambda t: mean(full(t), v), s), mean(full(s), v))
    Hs, Hv = diff(lambda t: mean(full(t), v), s), diff(lambda t: mean(full(s), t), v)
    n = np.linalg.norm(x + s, axis=1)
    return 2 * np.log(np.sinc(n / np.pi)).sum() + np.log(abs(np.linalg.det(Hv))) - np.log(abs(np.linalg.det(Hs)))


def second(f, z, d, h):
    """second derivative of f at z along d"""
    return (f([a + h * b for a, b in zip(z, d)]) - 2 * f(z) + f([a - h * b for a, b in zip(z, d)])) / h ** 2


def unit(*shapes):
    d = [rng.normal(size=s) for s in shapes]
    n = np.sqrt(sum((t ** 2).sum() for t in d))
    return [t / n for t in d]


worst = 0
for _ in range(3):
    t = slice_ @ rng.normal(size=(136, 3))
    t *= 1.6e-5 / np.linalg.norm(t, axis=1).max()
    d = slice_ @ rng.normal(size=(136, 3))
    d /= np.linalg.norm(d)
    worst = max(worst, abs(second(lambda z: block(z[0]), [t], [d], .05)))
print("block, random directions: %.3f" % worst)
worst = [0, 0]
for case in range(8):
    b = rng.normal(size=(432, 3)); b *= 1.6e-5 / np.linalg.norm(b, axis=1).max()
    x = rng.normal(size=(27, 3)); x -= x.mean(0); x *= 6.3e-5 / np.linalg.norm(x, axis=1).max()
    d = unit((432, 3), (27, 3), (3,))
    if case % 2:                                                      # everything in the links near the axis, or only v
        d[0][3:] = 0
        d = [t / np.sqrt(sum((u ** 2).sum() for u in d)) for t in d] if case % 4 == 1 else [0 * d[0], 0 * d[1], d[2] / np.linalg.norm(d[2])]
    d[1] = d[1] - d[1].mean(0)
    worst[case % 2] = max(worst[case % 2], abs(second(lambda z: face(*z), [b, x, np.zeros(3)], d, .03)))
print("face, random directions: %.3f; concentrated: %.3f" % tuple(worst))
