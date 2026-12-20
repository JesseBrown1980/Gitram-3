"""Review 52: independent reconstruction of the signed path census behind commit 55b01ab.

Path family (VOL14-C / CIPC155): for coarse direction mu, offsets z in {-1,0,1}^4, every
ordering p of z's unit steps, three +mu steps, then the reverse of an ordering q of z's steps
with signs flipped; weight 1/(81 (|z|_1!)^2), common denominator 46656.

Flat signed commutator: D^2 F_f[a,a] = sum_P w_P * 2 sum_{i<j} s_i s_j a_{e_i} x a_{e_j}.
Per face, the coefficient of a_e x a_e' (e < e') is gamma(e,e') = sum over ordered occurrences
(e before e') minus (e' before e). Then ||D^2F_f|| <= sum_{e<e'} |gamma| (|a_e|^2+|a_e'|^2),
so Q0 = max over folded link types of sum_mu sum_{e of that type} sum_{e'} |gamma_mu(e,e')|.

Remainder: per path, delta[42 n + (4 A_P + 42)(n-1)] sum_occ |a|^2 with A_P = sum_occ A_e,
A_e the constructive filling cost of the link's tree loop in the face-local gauge
(source block tree + target block tree + central crossing edge)."""
from itertools import permutations, product
from functools import lru_cache
from fractions import Fraction as F
from collections import defaultdict

DEN = 46656


def paths(mu):
    out = []
    for z in product((-1, 0, 1), repeat=4):
        steps = [(ax, v) for ax, v in enumerate(z) if v]
        pp = list(permutations(steps))
        w = DEN // (81 * len(pp) ** 2)
        assert w * 81 * len(pp) ** 2 == DEN
        for p in pp:
            for q in pp:
                seq = list(p) + [(mu, 1)] * 3 + [(ax, -v) for ax, v in reversed(q)]
                out.append((w, seq))
    return out


def occurrences(seq):
    """List of (link, sign) with link = (base point, axis); base point is the lower end."""
    x = [0, 0, 0, 0]
    occ = []
    for ax, v in seq:
        if v > 0:
            occ.append(((tuple(x), ax), 1))
            x[ax] += 1
        else:
            x[ax] -= 1
            occ.append(((tuple(x), ax), -1))
    return occ, tuple(x)


def link_type(link):
    x, ax = link
    return (tuple((c + 1) % 3 for c in x), ax)


# ---------- tree-loop filling costs in the face-local gauge ----------
def root_path(rel):
    """Coordinate-ordered tree path from a block centre to rel (axes ascending)."""
    w = []
    for ax in range(4):
        v = rel[ax]
        w += [(ax, 1 if v > 0 else -1)] * abs(v)
    return w


def inv(word):
    return [(ax, -s) for ax, s in reversed(word)]


@lru_cache(maxsize=None)
def fill(word):
    """Constructive filling cost (D3M rule): pick a letter and the next same-axis letter
    of opposite sign, commute through the intervening perpendicular letters, cancel."""
    if not word:
        return 0
    best = None
    n = len(word)
    for i in range(n):
        for j in range(i + 1, n):
            if word[j][0] == word[i][0]:
                if word[j][1] == -word[i][1]:
                    c = (j - i - 1) + fill(word[:i] + word[i + 1:j] + word[j + 1:])
                    best = c if best is None else min(best, c)
                break
    assert best is not None, word
    return best


def tree_cost(link, mu):
    """Filling cost of the tree loop of link in the gauge: source tree (centre 0),
    target tree (centre 3e_mu), plus the central crossing edge e_mu -> 2e_mu."""
    x, ax = link
    y = list(x)
    y[ax] += 1
    y = tuple(y)
    tgt = tuple(3 * (k == mu) for k in range(4))

    def block(p):
        return 'S' if -1 <= p[mu] <= 1 else 'T'

    def path_from_root(p):
        # tree path from source centre 0 to p in the union tree
        if block(p) == 'S':
            return root_path(p)
        rel = tuple(p[k] - tgt[k] for k in range(4))
        # 0 -> e_mu -> (central crossing) 2e_mu -> 3e_mu (target centre) -> p
        return [(mu, 1), (mu, 1), (mu, 1)] + root_path(rel)

    word = path_from_root(x) + [(ax, 1)] + inv(path_from_root(y))
    # sanity: closed word
    tot = [0] * 4
    for a, s in word:
        tot[a] += s
    assert tot == [0, 0, 0, 0]
    return fill(tuple(word))


def main():
    Q0num = defaultdict(int)       # folded sum |gamma| * DEN
    Q1num = defaultdict(int)       # folded remainder coefficient * DEN
    Qunsigned = defaultdict(int)   # CIPC155 length-weighted incidence * DEN
    report = {}
    for mu in range(4):
        P = paths(mu)
        gam = defaultdict(int)     # ordered (e,e') -> sum w s s'
        Amax = 0
        APmax = 0
        cost_cache = {}
        npaths = 0
        totw = 0
        for w, seq in P:
            occ, end = occurrences(seq)
            assert end == tuple(3 * (k == mu) for k in range(4))
            npaths += 1
            totw += w
            n = len(occ)
            for (l, s) in occ:
                Qunsigned[link_type(l)] += w * n
            for i in range(n):
                for j in range(i + 1, n):
                    ei, si = occ[i]
                    ej, sj = occ[j]
                    if ei != ej:
                        gam[(ei, ej)] += w * si * sj
            Ap = 0
            for (l, s) in occ:
                if l not in cost_cache:
                    cost_cache[l] = tree_cost(l, mu)
                Ap += cost_cache[l]
            APmax = max(APmax, Ap)
            coef = 42 * n + (4 * Ap + 42) * (n - 1)
            for (l, s) in occ:
                Q1num[link_type(l)] += w * coef
        assert npaths == 10473 and totw == DEN
        Amax = max(cost_cache.values())
        # unordered signed coefficients per face
        un = {}
        for (e, f), v in gam.items():
            key = (e, f) if e < f else (f, e)
            sgn = 1 if e < f else -1
            un[key] = un.get(key, 0) + sgn * v
        nonzero = {k: v for k, v in un.items() if v != 0}
        for (e, f), v in nonzero.items():
            Q0num[link_type(e)] += abs(v)
            Q0num[link_type(f)] += abs(v)
        report[mu] = dict(paths=npaths, nonzero_pairs=len(nonzero), Amax=Amax, APmax=APmax)
        print(f'mu={mu}: paths={npaths} nonzero signed pairs={len(nonzero)} max A_e={Amax} max A_P={APmax}', flush=True)
    q0 = max(Q0num.values())
    q1 = max(Q1num.values())
    qu = max(Qunsigned.values())
    print('link types:', len(Q0num), len(Q1num), len(Qunsigned))
    print('unsigned CIPC155 Q =', F(qu, DEN), f'(numerator {qu}; claim 394560 -> 685/81)')
    print('signed Q0 =', F(q0, DEN), f'(numerator {q0}; claim 541/81 = {F(541,81)})')
    print('remainder Q1 =', F(q1, DEN), f'(claim 79366/81 = {F(79366,81)})')
    return report, F(q0, DEN), F(q1, DEN), F(qu, DEN)


if __name__ == '__main__':
    main()
