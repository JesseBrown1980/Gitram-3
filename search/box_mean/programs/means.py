"""Lemma M: upper bounds of the mean of sum|s|^2 with the weight W^2, for the label sets of energy 4 and 6 of the slice 2^3.  Integers only.
For a set A of links, no two in a common plaquette, every link of A with label 1 or on a closed chain:
   mean <= prod over closed chains of label n (1 + sum_(J=1..n) (2J+1) r_J^k)
           * min( colours, prod (n+1)/2^n prod C_m/(2m-1)!! sum over pairings, average over permutations, prod over loops (1 + 3 r_1^k) ),
k = number of links of A on the chain or loop, r_J = I_(2J+1)(8b)/I_1(8b).  Any A is allowed; the choice below is made once with fixed trial numbers."""
from itertools import combinations_with_replacement, permutations, product
from rat import Q, R, hull, iv, smaller
from weights import ratios

LINKS = range(24)                                            # link 8 d + x joins the sites x and x + 2^d (mod 2)
ENDS = [(x, x ^ (1 << d)) for d in range(3) for x in range(8)]
AT = [[k for k in LINKS if x in ENDS[k]] for x in range(8)]
FACES = [(8*d+x, 8*e+(x ^ (1 << d)), 8*d+(x ^ (1 << e)), 8*e+x) for d in range(3) for e in range(d+1, 3) for x in range(8)]
NEAR = [{b for p in FACES if a in p for b in p if b != a} for a in LINKS]
CAT, ODD = (1, 1, 2, 5, 14, 42), (1, 1, 3, 15, 105, 945)
TRIAL = (Q(1), Q(57, 100), Q(20, 100), Q(5, 100), Q(1, 100), Q(1, 100), Q(1, 100))
SETS = {4: 174, 6: 2636}
STATES = {4: 198, 6: 3364}


def need(ok, label):
    if not ok:
        raise ValueError(label)


def dim(labels):
    """number of invariants of the given doubled spins"""
    row = {0: 1}
    for k in labels:
        new = {}
        for a, c in row.items():
            for b in range(abs(a-k), a+k+1, 2):
                new[b] = new.get(b, 0)+c
        row = new
    return row.get(0, 0)


def symmetries():
    out = set()
    for p in permutations(range(3)):
        for t in range(8):
            for f in range(8):
                m = []
                for d in range(3):
                    for x in range(8):
                        y = x ^ (1 << d) if f >> d & 1 else x
                        m.append(8*p[d]+(sum(1 << p[i] for i in range(3) if y >> i & 1) ^ t))
                out.add(tuple(m))
    return sorted(out)


def label_sets(energy):
    """one label set per orbit of the 384 symmetries, with the size of the orbit"""
    path, tree = {0: 0}, set()
    while len(path) < 8:
        for k, (a, b) in enumerate(ENDS):
            if (a in path) != (b in path):
                a, b = (a, b) if a in path else (b, a)
                path[b] = path[a] | 1 << k
                tree.add(k)
    cycles = [0]
    for k in LINKS:
        if k not in tree:
            c = 1 << k ^ path[ENDS[k][0]] ^ path[ENDS[k][1]]
            cycles += [c ^ x for x in cycles]
    found = set()
    for c in cycles:
        odd = [c >> k & 1 for k in LINKS]
        rest = energy-sum(odd)
        if rest < 0 or rest % 2:
            continue
        for more in combinations_with_replacement(LINKS, rest//2):
            n = odd[:]
            for k in more:
                n[k] += 2
            if all(dim([n[k] for k in AT[x]]) for x in range(8)):
                found.add(tuple(n))
    sym, out, states = symmetries(), [], 0
    need(len(found) == SETS[energy], 'number of label sets')
    while found:
        n = min(found)
        orbit = {tuple(n[m[k]] for k in LINKS) for m in sym}
        need(orbit <= found, 'orbit')
        found -= orbit
        d = 1
        for x in range(8):
            d *= dim([n[k] for k in AT[x]])
        states += d*len(orbit)
        out.append((n, len(orbit)))
    need(states == STATES[energy], 'number of states')
    return out


def pairings(v):
    if not v:
        yield []
        return
    for i in range(1, len(v)):
        for r in pairings(v[1:i]+v[i+1:]):
            yield [(v[0], v[i])]+r


def reduce(n):
    """sites with more than two links in use, chains between them (label, site, site, links), closed chains (label, links)"""
    use = [[k for k in AT[x] if n[k]] for x in range(8)]
    big, used, chains, closed = [x for x in range(8) if len(use[x]) > 2], set(), [], []

    def walk(k, x):
        links = []
        while True:
            used.add(k)
            links.append(k)
            x = ENDS[k][0]+ENDS[k][1]-x
            if x in big:
                return links, x
            go = [t for t in use[x] if t not in used]
            if not go:
                return links, None
            k = go[0]
    for x in big:
        for k in use[x]:
            if k not in used:
                links, y = walk(k, x)
                need(y is not None and all(n[t] == n[k] for t in links), 'chain')
                chains.append((n[k], x, y, links))
    for k in LINKS:
        if n[k] and k not in used:
            links, y = walk(k, ENDS[k][0])
            need(y is None and all(n[t] == n[k] for t in links), 'closed chain')
            closed.append((n[k], links))
    return big, chains, closed


def loops(n):
    """closed chains; {loops as tuples of chains of label 1: coefficient}; chains; colour bound"""
    big, chains, closed = reduce(n)
    colour, sides, c = Q(1), [1, 1], Q(1)
    for x in big:
        sides[(x ^ x >> 1 ^ x >> 2) & 1] *= dim([n[k] for k in AT[x]])
    for m, _, _, links in chains:
        colour = colour*(m+1)*(1 if len(links) % 2 else m+1)
        c = c*Q(m+1, 1 << m)
    colour = colour*min(sides)
    if not big:
        return closed, {}, chains, colour
    stubs = {x: [] for x in big}
    for i, (m, x, y, _) in enumerate(chains):
        for k in range(m):
            stubs[x].append((i, 0, k))
            stubs[y].append((i, 1, k))
    for x in big:
        h = len(stubs[x])//2
        c = c*Q(CAT[h], ODD[h])
    turns = [list(permutations(range(m))) for m, _, _, _ in chains]
    for t in turns:
        c = c*Q(1, len(t))
    # a pairing of two ends of one bundle at one site vanishes after symmetrising
    joins = [[p for p in pairings(stubs[x]) if not any(a[:2] == b[:2] for a, b in p)] for x in big]
    out = {}
    for turn in product(*turns):
        for join in product(*joins):
            mate = {}
            for p in join:
                for a, b in p:
                    mate[a], mate[b] = b, a
            seen, found = set(), []
            for s in sorted(mate):
                if s in seen:
                    continue
                e, one = s, []
                while e not in seen:
                    i, side, k = e
                    o = (i, 1-side, turn[i][k] if side == 0 else turn[i].index(k))
                    seen.update((e, o))
                    if chains[i][0] == 1:
                        one.append(i)
                    e = mate[o]
                found.append(tuple(sorted(one)))
            key = tuple(sorted(found))
            out[key] = out.get(key, Q(0))+c
    return closed, out, chains, colour


def value(shape, r):
    """the bound for the given ratios r_J; shape = ([(label, k)], [(coefficient, [k of each loop])], colour bound)"""
    closed, terms, colour = shape
    v = r[0]
    for n, k in closed:
        v = v*sum([(2*j+1)*r[j].power(k) for j in range(1, n+1)], r[0])
    if terms:
        s = 0*r[0]
        for c, ks in terms:
            t = c*r[0]
            for k in ks:
                t = t*(1+3*r[1].power(k))
            s = s+t
        v = v*(s if s < colour else colour) if isinstance(s, Q) else v*smaller(s.up(), iv(colour))
    return v


def shape(n):
    """the least bound over the sets A, for the trial ratios"""
    closed, terms, chains, colour = loops(n)
    free = sorted([k for m, _, _, links in chains if m == 1 for k in links]+[k for _, links in closed for k in links])
    best = []

    def look(i, a):
        if i == len(free):
            s = ([(m, len(a & set(links))) for m, links in closed],
                 [(c, [sum(len(a & set(chains[j][3])) for j in one) for one in key]) for key, c in sorted(terms.items())], colour)
            v = value(s, TRIAL)
            if not best or v < best[0]:
                best[:] = [v, s]
            return
        if not a & NEAR[free[i]]:
            look(i+1, a | {free[i]})
        look(i+1, a)
    look(0, frozenset())
    return best[1]


ALL = {}


def sets(energy):
    """[(number of odd fluxes, labels in use, size of the orbit, shape)]"""
    if energy not in ALL:
        ALL[energy] = []
        for n, size in label_sets(energy):
            f = sum(sum(n[8*d+x] for x in range(8) if x >> d & 1) & 1 for d in range(3))
            ALL[energy].append((f, sorted(k for k in n if k), size, shape(n)))
    return ALL[energy]


def total(energy, flux, b, weight):
    """upper bound of sum over the label sets of prod weight(label) * mean, for one flux sector with this number of odd fluxes"""
    r = [hull(*x) for x in ratios(8*b.n, b.d, 2*energy+2)][::2]
    s = iv(0)
    for f, labels, size, form in sets(energy):
        if f == flux:
            t = size*value(form, [x.up() for x in r])
            for k in labels:
                t = t*weight(k)
            s = s+t
    return (s.over(3) if flux in (1, 2) else s).up()
