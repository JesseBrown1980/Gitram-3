"""Reading of the sums of overlap.c and the symmetrisation over the axes (exact integers, scale 2^54)."""
import itertools
TW = list(itertools.product((0, 1), repeat=3))                        # twists in the planes xy, xz, yz
PL = {frozenset((0, 1)): 0, frozenset((0, 2)): 1, frozenset((1, 2)): 2}
COUNT = {4: 54, 6: 368, 8: 6423, 10: 74712}
PAIRS = {(0, 4, 4): 54*54, (0, 4, 6): 54*368, (1, 2, 2): 16, (1, 2, 4): 4*16, (1, 2, 6): 4*492, (1, 2, 8): 4*5616, (1, 4, 4): 16*16, (1, 4, 6): 16*492,
         (2, 4, 4): 32*32, (2, 4, 6): 32*336}


def seen(m, o):
    """twists (plane of the layer, plane 0-vertical, plane 1-vertical) after the axes are renamed, o = old names of the new axes"""
    return m[PL[frozenset((o[0], o[1]))]], m[PL[frozenset((o[0], o[2]))]], m[PL[frozenset((o[1], o[2]))]]


def need(ok, label):
    if not ok:
        raise ValueError(label)


class Sums:
    def __init__(self, text):
        self.Z, self.C, self.B, self.L, self.W, self.WB, self.eV, self.Y, self.YB = {}, {}, {}, {}, {}, {}, {}, {}, {}
        lines = text.split('\n')
        need(lines[-2] == 'END', 'file not complete')
        for l in lines[:-2]:
            t = l.split()
            if t[0] == 'TABLE':
                self.eV[t[1]] = tuple(map(int, t[5:8]))
            elif t[0] == 'Z':
                self.Z[int(t[1]), int(t[2])] = tuple(map(int, t[3:7]))
            elif t[0] == 'PATTERN':
                self.W[t[1]] = tuple(map(int, t[-2:]))
                self.Y[t[1]] = tuple(int(x) for x in t[t.index('largest')+1:t.index('largest')+3])
            elif t[0] == 'BLOCKS':
                self.WB[t[1]] = int(t[-1])
            elif t[0] == 'LARGEST':
                self.YB[t[1]] = int(t[2])
            elif t[0] == 'VMAX':
                self.M = tuple(map(int, t[1:4]))
            elif t[0] == 'T':
                self.zt = tuple(map(int, t[1:5]))
            elif t[0] == 'C':
                q, ex, ey, ep, n = t[1], int(t[2]), int(t[3]), int(t[4]), int(t[5])
                v = list(map(int, t[6:]))
                self.C.setdefault((ex, ey, ep), []).append((q, n, v[:3], [[v[3+12*a+3*z:6+12*a+3*z] for z in range(4)] for a in range(2)]))
            elif t[0] == 'B':
                q = t[1]
                k = tuple(map(int, t[2:8]))
                v = list(map(int, t[9:]))
                self.B.setdefault(k, []).append((q, int(t[8]), v[:2], [v[2:6], v[6:10]]))
            elif t[0] == 'L':
                v = list(map(int, t[3:]))
                self.L[int(t[1]), int(t[2])] = v[:16], v[16], v[17]

    def column(self, m, E):
        """list of (pattern, number, errors, [S00, S01, S11]) for all neutral states with energy E"""
        out = []
        for e in itertools.product(range(0, E+1, 2), repeat=3):
            if sum(e) == E:
                o = min((o for o in itertools.permutations(range(3)) if e[o[2]] == min(e)), key=lambda o: o)
                need(e[o[2]] <= 2, 'class')
                a, b, c = seen(m, o)
                for q, n, er, v in self.C.get((e[o[0]], e[o[1]], e[o[2]]), []):
                    out.append((q, n, er, v[a][b+2*c]))
        need(sum(x[1] for x in out) == COUNT[E], 'number of states in the column')
        return out

    def block(self, m, flux, Es, Et):
        """pairs (s, t) with energies Es, Et in the sector flux; one of them has no link in some direction, the other at most 2 units there"""
        out, seen_pairs = [], 0
        F = lambda o: flux[o[0]]+2*flux[o[1]]
        for es in itertools.product(range(0, Es+1, 2), repeat=3):
            if sum(es) != Es:
                continue
            for et in itertools.product(range(0, Et+1, 2), repeat=3):
                if sum(et) != Et:
                    continue
                hit = None
                for o in itertools.permutations(range(3)):
                    if flux[o[2]]:
                        continue
                    if es[o[2]] == 0 and et[o[2]] <= 2 and Es <= 4:
                        hit = (o, es, et)
                        break
                    if et[o[2]] == 0 and es[o[2]] <= 2 and (Et <= 4 or es[o[2]] == 2):
                        hit = (o, et, es)
                        break
                if hit is None:
                    if self.possible(es, flux) and self.possible(et, flux):
                        raise ValueError('class of pairs not covered')
                    continue
                o, a, b = hit
                x, y, z = seen(m, o)
                for q, n, er, v in self.B.get((a[o[0]], a[o[1]], b[o[0]], b[o[1]], b[o[2]], F(o)), []):
                    out.append((q, n, er, v[x][y+2*z]))
        need(sum(x[1] for x in out) == PAIRS[sum(flux), Es, Et], 'number of pairs in a block')
        return out

    @staticmethod
    def possible(e, flux):
        """a sector with flux in direction i needs at least 2 links there"""
        return all(e[i] >= 2 for i in range(3) if flux[i])
