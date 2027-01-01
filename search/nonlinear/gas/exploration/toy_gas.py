"""Floating point, not evidence.  The covariance inequality of Draft 10, section 4, on small random gases that can be summed exactly.
A gas has m kinds of clusters with two marks each, a random rule which kinds exclude each other, and a random weight with interactions of two and three clusters.
Checked: |Cov(F,G)| <= sum_g rho_g sup|D_g G| U_g,  U = solution of U = sup|D F| + A U,  with rho, A and the suprema computed by enumeration.  Prints the largest quotient of the two sides."""
import itertools
import sys
import numpy as np

rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
worst, tried, skipped = 0, 0, 0
for trial in range(int(sys.argv[2]) if len(sys.argv) > 2 else 300):
    m = rng.integers(3, 7)
    chain = trial % 2
    excl = np.array([[i == j or (abs(i - j) == 1 if chain else rng.random() < .3) for j in range(m)] for i in range(m)])
    excl |= excl.T
    size = 10 ** rng.uniform(-2.5, -.3)
    act = size * rng.uniform(.2, 1, (m, 2))
    pair = rng.uniform(-1, 1, (m, 2, m, 2)) * np.exp(-np.abs(np.subtract.outer(np.arange(m), np.arange(m))))[:, None, :, None] * rng.choice([.1, 1, 3])
    pair = pair + pair.transpose(2, 3, 0, 1)
    three = rng.uniform(-.3, .3, (m, m, m))
    states = []
    for marks in itertools.product(range(3), repeat=int(m)):
        on = [(i, k - 1) for i, k in enumerate(marks) if k]
        if all(not excl[i, j] for (i, _), (j, _) in itertools.combinations(on, 2)):
            states.append(marks)
    at = {s: n for n, s in enumerate(states)}

    def weight(s):
        on = [(i, k - 1) for i, k in enumerate(s) if k]
        return np.prod([act[g] for g in on]) * np.exp(sum(pair[a][b] for a, b in itertools.combinations(on, 2)) + sum(three[a[0], b[0], c[0]] for a, b, c in itertools.combinations(on, 3)))
    w = np.array([weight(s) for s in states])
    p = w / w.sum()
    add = lambda s, i, k: s[:i] + (k + 1,) + s[i + 1:]
    lam = {(n, i): np.array([w[at[add(s, i, k)]] / w[n] if s[i] == 0 and add(s, i, k) in at else 0 for k in range(2)]) for n, s in enumerate(states) for i in range(m)}
    rho = np.array([max(lam[n, i].sum() for n in range(len(states))) for i in range(m)])
    A = np.zeros((m, m))
    for n, s in enumerate(states):
        for i in range(m):
            for k in range(2):
                t = add(s, i, k)
                if s[i] == 0 and t in at:
                    for j in range(m):
                        A[i, j] = max(A[i, j], np.abs(lam[at[t], j] - lam[n, j]).sum() if j != i else lam[n, j].sum())
    # the observables see mainly one end each, and random values of whole configurations
    def observable(center):
        c = np.exp(-np.abs(np.arange(m) - center) * rng.choice([1., 3., 30.]))[:, None] * rng.normal(size=(m, 2))
        return np.array([np.tanh(sum(c[i, k - 1] for i, k in enumerate(s) if k)) for s in states])
    F, G = observable(0), observable(m - 1)
    sup = lambda f: np.array([max([abs(f[at[add(s, i, k)]] - f[n]) for n, s in enumerate(states) for k in range(2) if s[i] == 0 and add(s, i, k) in at]) for i in range(m)])
    if max(abs(np.linalg.eigvals(A))) >= 1:
        skipped += 1
        continue
    U = np.linalg.solve(np.eye(m) - A, sup(F))
    cov, bound = abs(p @ (F * G) - (p @ F) * (p @ G)), (rho * sup(G) * U).sum()
    worst, tried = max(worst, cov / bound), tried + 1
print("gases %d, influence too strong %d, largest |Cov|/bound %.3f" % (tried, skipped, worst))
