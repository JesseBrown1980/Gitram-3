"""Number of even subgraphs by size (and by flux) of the graphs used, by listing the cycle space."""
import itertools


def torus(sides, open_dirs=()):
    """links of the box; a direction in open_dirs has free ends"""
    sites = list(itertools.product(*(range(s) for s in sides)))
    idx = {x: i for i, x in enumerate(sites)}
    out = []
    for d in range(len(sides)):
        for x in sites:
            if d in open_dirs and x[d] == sides[d]-1:
                continue
            y = x[:d]+((x[d]+1) % sides[d],)+x[d+1:]
            out.append((idx[x], idx[y], tuple(int(e == d and x[d] == sides[d]-1) for e in range(len(sides)))))
    return len(sites), out


def even(sides, open_dirs=()):
    """{(flux vector): {number of links: number of even subgraphs}}"""
    n, links = torus(sides, open_dirs)
    parent, path, chords = {0: 0}, {0: 0}, []
    todo = True
    tree = set()
    while todo:
        todo = False
        for i, (a, b, _) in enumerate(links):
            if (a in parent) != (b in parent):
                x, y = (a, b) if a in parent else (b, a)
                parent[y] = x
                path[y] = path[x] ^ (1 << i)
                tree.add(i)
                todo = True
    if len(parent) != n:
        raise ValueError('graph')
    basis = []
    for i, (a, b, _) in enumerate(links):
        if i not in tree:
            basis.append((1 << i) ^ path[a] ^ path[b])
    cut = [sum(1 << i for i, l in enumerate(links) if l[2][d]) for d in range(len(sides))]
    out, cur = {}, 0
    for k in range(1 << len(basis)):
        if k:
            cur ^= basis[(k & -k).bit_length()-1]
        f = tuple(bin(cur & c).count('1') & 1 for c in cut)
        t = out.setdefault(f, {})
        h = bin(cur).count('1')
        t[h] = t.get(h, 0)+1
    return len(links), out


if __name__ == '__main__':
    for s, o in (((2, 4), (0,)), ((4, 4), ()), ((2, 2, 2), ())):
        n, t = even(s, o)
        print(s, o, n, {f: sorted(v.items())[:4] for f, v in list(t.items())[:3]}, sum(sum(v.values()) for v in t.values()))
