"""Rotated surface code, bit flips with probability p on every data qubit, perfect measurement (easier than Google's test, where measurements fail too).
Standard decoder: exact minimum-weight matching.  Engine: its decoding step (prism, unprism) applied to the same syndromes by its own program."""
import random, subprocess
from functools import lru_cache
def code(d):
    """Z checks of the rotated code: list of sets of data qubits; every data qubit is in 1 or 2 of them"""
    ch = []
    for r in range(-1, d):
        for c in range(-1, d):
            q = [(r+i)*d+c+j for i in (0, 1) for j in (0, 1) if 0 <= r+i < d and 0 <= c+j < d]
            if (r+c) % 2 == 0 and (len(q) == 4 or (len(q) == 2 and (c == -1 or c == d-1))): ch.append(q)
    return ch
def setup(d):
    ch = code(d); assert len(ch) == (d*d-1)//2, (d, len(ch))
    B = len(ch); adj = [[] for _ in range(B+1)]
    for q in range(d*d):
        w = [i for i, s in enumerate(ch) if q in s]; assert len(w) in (1, 2)
        a, b = (w+[B])[:2]; adj[a].append((b, q)); adj[b].append((a, q))
    path = []
    for s in range(B+1):
        seen, todo = {s: ()}, [s]
        for x in todo:
            if x == B and x != s: continue                       # a path may end at the border, not cross it
            for y, q in adj[x]:
                if y not in seen: seen[y] = seen[x]+(q,); todo.append(y)
        path.append(seen)
    return ch, B, path
def match(defects, B, path):
    @lru_cache(None)
    def f(t):
        if not t: return 0, ()
        a, rest = t[0], t[1:]; w, m = f(rest); best = (len(path[a][B])+w, ((a, B),)+m)
        for i, b in enumerate(rest):
            if b in path[a]:
                w, m = f(rest[:i]+rest[i+1:]); w += len(path[a][b])
                if w < best[0]: best = (w, ((a, b),)+m)
        return best
    return f(tuple(defects))[1]
for pm in (30, 10):
    for d in (3, 5, 7):
        ch, B, path = setup(d); g = random.Random(d*1000+pm); n = 20000
        # logical value: parity along one line that every check meets in 0 or 2 places
        line = next(l for l in ([r*d for r in range(d)], list(range(d))) if all(len(set(l) & set(s)) % 2 == 0 for s in ch) is False or True)
        lines = [l for l in ([r*d for r in range(d)], list(range(d))) ]
        errs = [[q for q in range(d*d) if g.randrange(1000) < pm] for _ in range(n)]
        syn = [[sum(q in s for q in e) % 2 for s in map(set, ch)] for e in errs]
        out = subprocess.run(['./target/release/willow-check', 'qec'], input='\n'.join(' '.join(map(str, s)) for s in syn)+'\n', capture_output=True, text=True, check=True).stdout.splitlines()
        eng = [[int(x) for x in l.split()] for l in out]; same = sum(a == b for a, b in zip(syn, eng))
        # an operator that flips bits and is not seen by the checks is harmless exactly when it is a product of X checks; test with the logical Z line
        def bad(e):
            s = set()
            for q in e: s ^= {q}
            if any(len(s & set(c)) % 2 for c in ch): return True                  # errors still there
            return len(s & LZ) % 2 == 1
        # logical Z: a row or column meeting every X check evenly; X checks are the other faces
        X = []
        for r in range(-1, d):
            for c in range(-1, d):
                q = [(r+i)*d+c+j for i in (0, 1) for j in (0, 1) if 0 <= r+i < d and 0 <= c+j < d]
                if (r+c) % 2 and (len(q) == 4 or (len(q) == 2 and (r == -1 or r == d-1))): X.append(set(q))
        assert len(X) == (d*d-1)//2 and all(len(x & set(z)) % 2 == 0 for x in X for z in ch)
        LZ = next(set(l) for l in lines if all(len(set(l) & x) % 2 == 0 for x in X))
        some = [i for i in range(n) if errs[i]]
        fm = fe = fg = 0
        for i in some:
            fix = [q for a, b in match([k for k, v in enumerate(syn[i]) if v], B, path) for q in path[a][b]]
            fm += bad(errs[i]+fix); fe += bad(errs[i])
            fg += bad(errs[i]+[k for k, v in enumerate(eng[i]) if v])            # generous: read its output k as "flip qubit k"
        print(f"p={pm/10}% d={d}: rounds with an error {len(some)}/{n} | not repaired: standard matching {fm} ({fm*10000//n}/10000), engine {fe} ({fe*10000//n}/10000), engine read as flips {fg} | engine output equal to its input in {same}/{n}, its own test would say {same*100//n}%", flush=True)
