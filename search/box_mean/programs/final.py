#!/usr/bin/env python3
"""Upper bound of the box number e(2; b) = 2 log Z(2;4,4,4) - log Z(4;4,4,4), SU(2), weight exp(b * half trace), from the integer sums of overlap.c.
Integers only.  Formulas and proofs: the note, sections 4 to 6."""
from array import array
import graphs
import means
import params as par
import sup2d
from rat import Q, R, hull, iv, log, root_up, smaller, units
from sums import Sums, TW, need, seen
from weights import ratios

MAXN = 24
TINY = hull(0, Q(1, 1 << 100))                    # covers the labels from MAXN on: they enter with a_n^2 or a higher power; tested in C
ENUM = {}
ZERO, UNIT = iv(0), iv(1)


def add(v, s=ZERO):
    for x in v:
        s = s+x
    return s


def even(sides, open_dirs=()):
    if (sides, open_dirs) not in ENUM:
        ENUM[sides, open_dirs] = graphs.even(sides, open_dirs)
    return ENUM[sides, open_dirs]


class C:
    """coupling b: a_n = I_{n+1}/I_1; g_n, h_n: one and two characters inserted in a face, per dimension; c0 = 2 I_1(b)/b"""
    def __init__(self, b):
        self.b, n = b, range(MAXN+2)
        self.a = a = [hull(*x) for x in ratios(b.n, b.d, MAXN+3)]
        self.g = g = [((k*a[k-1] if k else ZERO)+(k+2)*a[k+1]).over(k+1) for k in n]
        self.h = [((k*g[k-1] if k else ZERO)+(k+2)*g[k+1]).over(k+1) for k in n[:-1]]
        self.c0 = par.c0(b.n, b.d)
        self.lc = log(self.c0)
        self.u = a[1]
        # a_(n+1)/a_n decreases, so sum_(n >= MAXN) (n+1)^4 a_n^2 <= 2 (MAXN+1)^4 a_MAXN^2 when that ratio is below 1/4
        need((4*a[MAXN]).below(a[MAXN-1]) and (2*(MAXN+1)**4*a[MAXN]*a[MAXN]).below(TINY.up()), 'cut of the labels')


COUPLING = {}


def at(b):
    if b not in COUPLING:
        COUPLING[b] = C(b)
    return COUPLING[b]


def tail(sides, open_dirs, weight, start, flux=None):
    """sum over the label sets with odd labels on an even subgraph (in the flux sector) and energy >= start of prod weight(label)"""
    n, t = even(sides, open_dirs)
    od, ev = add([weight(k) for k in range(1, MAXN, 2)], TINY), add([weight(k) for k in range(2, MAXN, 2)], UNIT+TINY)
    lo = [weight(k) if k else UNIT for k in range(start)]
    pod, pev = [lo[k] if k % 2 else ZERO for k in range(start)], [ZERO if k % 2 else lo[k] for k in range(start)]

    def times(x, y):
        z = [ZERO]*start
        for i, v in enumerate(x):
            if v.hi:
                for j in range(start-i):
                    if y[j].hi:
                        z[i+j] = z[i+j]+v*y[j]
        return z

    def powers(x, top):
        r = [[UNIT]+[ZERO]*(start-1)]
        for _ in range(top):
            r.append(times(r[-1], x))
        return r
    po, pe, s = powers(pod, min(start, n)), powers(pev, n), ZERO
    for f, d in t.items():
        if flux is None or f == flux:
            for h, c in d.items():
                s = s+c*od.power(h)*ev.power(n-h)
                if h < start:
                    s = s-c*add(times(po[h], pe[n-h]))
    need(s.hi > 0, 'tail')
    return s.up()


def ring(step, loop):
    """Z of a periodic row of 4 steps over a square with free ends: step[n] = weight of the 4 plaquettes of one step, loop = coupling of the closed plaquettes"""
    n = range(12)
    w = [[add([(c+1)*loop.a[c] for c in range(abs(i-j), min(i+j+1, MAXN), 2)]) for j in n] for i in n]
    m = [[step[i]*w[i][j] for j in n] for i in n]
    sq = [[add([m[i][k]*m[k][j] for k in n]) for j in n] for i in n]
    return add([sq[i][j]*sq[j][i] for i in n for j in n], TINY)


def ladder(w, s):
    """upper bound of Z(I,4,4), I = one step with free ends: planes with the short side at w, the long plane at s >= w"""
    d = at(2*w.b)
    f4 = d.c0.over(w.c0*w.c0).power(4)
    kp, kl = w.u*w.u*s.u*s.u, s.u.power(4)
    c2 = ring([(w.a[n]*s.a[n]).power(2) for n in range(12)], w)-1
    j2 = f4*(4*kp*kp*(1+3*d.a[2])+2*kl*kl+48*(w.u*w.u*kl).power(2)+tail((2, 4), (0,), lambda k: (k+1)*s.a[k]*s.a[k], 8))
    j = j2.up().sqrt()
    main = (kp*2*w.u).power(2)*(4*(1+3*w.a[2])+48*w.u*w.u)
    rest = (c2-4*kp*(2*w.u).power(2)).positive()
    cjc = (main.up().sqrt()+(j*rest).up().sqrt()).power(2)
    lam = (1+c2+cjc+(c2*j2).over(1-j)).up()
    return (lam.power(4)+(j2+c2*c2).power(2)).up()


def torus(w, lad):
    """upper bound of Z(4,4,4) at the coupling w; lad = upper bound of Z(I,4,4) there"""
    d, n = at(2*w.b), range(MAXN)
    f16 = d.c0.over(w.c0*w.c0).power(16)
    a = add([w.a[k].power(16) for k in n], TINY)
    v1 = add([w.a[k].power(15)*w.g[k] for k in n], TINY)
    wpp = add([w.a[k].power(15)*w.h[k] for k in n], TINY)
    wpq = add([w.a[k].power(14)*w.g[k]*w.g[k] for k in n], TINY)
    p16 = add([d.a[k].power(16) for k in n], TINY)
    six = sum(t.get(6, 0) for t in even((4, 4))[1].values())
    u4 = w.u.power(4)
    j2 = f16*(16*u4*u4*add([d.a[k].power(15)*d.h[k] for k in n], TINY)+8*u4*u4*(p16+add([d.a[k].power(16) for k in n[1:]], TINY))
              + (4*six*w.u.power(12)+tail((4, 4), (), lambda k: (k+1)*w.a[k]*w.a[k]*root_up(k+1, 4), 8))*p16)
    j = j2.up().sqrt()
    c2 = lad-a*a
    main = (u4*v1).power(2)*(16*wpp+240*wpq)
    rest = (c2-16*u4*v1*v1).positive()
    cjc = (main.up().sqrt()+(j*rest).up().sqrt()).power(2)
    lam = (a+c2.over(a)+cjc.over(a*a)+(c2*j2).over(a*a*(a-j))).up()
    return (lam.power(4)+(j2+(c2*c2).over(a*a)).power(2)).up()


LOW = {}


def low(b):
    """lower bound of log Z(4;4,4,4) (normalised): open boxes with trial couplings shifted by d, about 4 u^5"""
    if b not in LOW:
        d = Q((4*at(b).u.power(5)).lo >> 136, 1 << 24)
        x, y = at(b+2*d), at(b+3*d)
        a, n = x.a, range(12)

        def ball(p, c):
            """the surface of the cube with a loop chi_c that cuts it into p and 6-p faces"""
            return add([(i+1)*(j+1)*a[i].power(p)*a[j].power(6-p) for i in n for j in n if abs(i-j) <= c <= i+j and (i+j+c) % 2 == 0])
        cube = add([(i+1)*(i+1)*y.a[i].power(6) for i in range(MAXN)], TINY)
        u, v = a[1], a[2]
        cap = add([a[i].power(4)*add([(m+1)*a[m] for m in (i-1, i+1) if m >= 0]).power(2) for i in n])
        i4 = add([(i+1)*(i+1)*a[i].power(6) for i in n]).power(2)+6*u.power(4)*ball(5, 1).power(2)+12*u.power(6)*ball(4, 1).power(2) \
            + (4*u.power(6)+6*u.power(8))*ball(3, 1).power(2)+6*v.power(4)*ball(5, 2).power(2)+3*u.power(8)*cap.power(2)
        rg = ring([y.a[i].power(4) for i in n], x)
        la, to = ladder(x, y), torus(x, ladder(x, x))
        r = 256*(log(i4)+24*x.lc)-256*(log(cube)+6*y.lc)-64*(log(rg)+4*x.lc+16*y.lc)-16*(log(la)+32*x.lc+32*y.lc)-4*(log(to)+192*x.lc)-1536*at(b).lc
        LOW[b] = r.low()
        for k in [k for k in COUPLING if k not in (b,)]:
            del COUPLING[k]
    return LOW[b]


STATES = {4: 198, 6: 3364, 8: 47127, 10: 605772, 12: 6946688, 14: 71592708}


def read_states(text):
    """exact suprema of the states of the slice 2^3 from states.c: {(number of fluxes, energy): [(labels, sum of suprema)]}, largest energy"""
    t, n = {}, {}
    for l in text.split('\n'):
        if l[:1] == 'R':
            _, e, f, lab, _, st, _, b, d = l.split()
            key = tuple(tuple(int(y) for y in x.split('^')) for x in lab.strip(',').split(','))
            t.setdefault((int(f), int(e)), []).append((key, Q(int(b), int(d))))
            n[int(e)] = n.get(int(e), 0)+int(st)
    top = max(n)
    need(sorted(n) == list(range(4, top+1, 2)) and all(n[e] == STATES[e] for e in n), 'REJECTED: number of states of the slice')
    return t, top


def kernel(b):
    """sup over the fields of sum_I K_I |phi_I|^2 over the closed states of the layer <= E z(2b|g1+g2|)^2 / z(b)^8 (Review 82, section 4)"""
    t, s = [Q(1)], ZERO
    for i in range(1, 30):
        t.append(t[-1]*b*b*Q(1, i*(i+1)))
    cat = [1]
    for i in range(61):
        cat.append(cat[-1]*2*(2*i+1)//(i+2))
    for i in range(30):
        for j in range(30):
            s = s+iv(t[i])*iv(t[j])*cat[i+j+1]
    return (s+Q(1, 1 << 60)).over(at(b).c0.power(8)).up()


def square(text, b):
    """upper bound of the integral of W'^2, W' = product of the 24 faces of the slice, all cut above label 9; numbers of square.c"""
    s, y, d0, sk, et, ed, rows, _, big = [int(x) for x in text.split()[1:]]
    need(rows == 2093, 'closed table')
    c, d, f = at(b), at(2*b), at(4*b)
    x1, x2, x4 = [par.cut(m*b.n, b.d, nm) for m, nm in ((1, 9), (2, 9), (4, 10))]
    k, e, z = units(sk, 0), units(et, 0), units(s, 0)
    z = z+units(0, rows*rows*(8*big+4))              # floors of the products: K is low by at most 4 units
    z = z+4*(e*k)*z.up().sqrt()+(2*e*k).power(2)
    fd = f.c0.over(d.c0*d.c0).power(4)*(1+x2).power(8)*(1+x4).power(4)
    y, d0 = units(y, 0, 48)+k*units(2*ed, 0, 48)+units(4, 0, 48), units(d0+2*ed, 0, 48)
    ut = d.u.power(12)
    z = z.up()+2*ut*fd*y+ut*fd*d0*kernel(2*b)
    return (d.c0.over(c.c0*c.c0).power(24)*z*(1+x2).power(8)*(1+x1).power(48)).up()


FL = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (1, 1, 1)]
FOUR = 30                                                                # overlap.c (xerr) takes this for the largest value of four faces


def upper(sums_text, square_text, b, states, emax, detail=None):
    """upper bound of log Z(2;4,4,4) (normalised)"""
    S, c, pr = Sums(sums_text), at(b), par.params(b.n, b.d)
    G, u, a = square(square_text, b), c.u, c.a
    x1, c1, c2 = pr['x1'], pr['c1'], pr['c2']
    face = iv(1)                                                         # largest value of the cut weight of one face
    for n in range(1, 10):
        face = face+(n+1)*(n+1)*iv(par.ratios(b.n, b.d, 9)[n][1])
    need(face.power(4).below(FOUR), 'REJECTED: four faces above %d' % FOUR)
    # the tables with insertions are cut after the multiplication by s: per face |s^j w' - C(s^j w)| <= e_j w'; 8 horizontal faces, |S| <= 16 on the others
    e1, e2 = [iv(x) for x in par.insertion(b.n, b.d)]
    more = (iv(0), 8*e1, 368*e1+56*e1*e1+8*e2)                           # 368 = 2*16*8 + 2*56
    c1, c2 = (c1*(1+e1)).up(), (c2*((1+e1).power(2)+e2)).up()            # |C(s w)| <= (1 + e1) w', |C(s^2 w)| <= (1 + e2) w'
    _, _, zt, n0 = S.zt
    u12, eps = u.power(12), Q(1, 10)
    # pairs with a layer state above energy 10 in Z_3: one state up to 10 / both above 10; insertions of the second kind by comparison with the coupling b + 1/10
    far = (u12*kernel(b)*units(n0, 0)).up()
    e = at(b+eps)
    shift = (e.u.power(12)*kernel(b+eps)*units(n0, 0)*e.c0.over(c.c0).power(16)).up()
    near = (2*u12*units(zt, 0)).up()
    big = ((1+e1).power(2)+e2).up()
    t0 = (near+far, near*c1+(far+shift*18)*big, near*c2+(far+shift*424)*big)      # 18 = 1/eps + 8, 424 = 2/eps^2 + 16/eps + 64
    v0, v1, v2 = [units(2*x, 0) for x in S.eV['c']]
    kk = units(max(v[3] for v in S.Z.values()), 0)                       # sum of |K K'| with its two insertions
    m0, m1, m2 = [iv(Q(x, 1024)) for x in S.M]                           # largest entries of the closed table, plain or twisted
    d0, d1, d2 = 2*m0*v0+v0*v0, 2*(m0*v1+m1*v0+v0*v1), 2*(m0*v2+m2*v0+v0*v2+2*m1*v1+v1*v1)
    fl = [units(0, 2093*2093)*x for x in (8*m0*m0+2, 16*m0*m1+300*m0*m0+20, 16*(m0*m2+m1*m1)+1100*m0*m1+9000*m0*m0+400)]
    rnd = (kk*d0+fl[0], kk*(d1+d0)+fl[1], kk*(d2+2*d1+d0)+fl[2])

    def zee(v, o):
        """Z_3 and its insertions with all errors"""
        x = (t0[o]+rnd[o]).up()
        return units(v, 0)+R(-x.hi, x.hi)

    swap = (1+x1).power(96)                                              # W'^2 <= (1+x)^48 W^2 <= (1+x)^96 W'^2 on 24 faces

    def shell(k, en):
        s = ZERO
        for lab, v in states[k, en]:
            t = iv(v)
            for n, m in lab:
                t = t*a[n].power(2*m)
            s = s+t
        return (s.over(3) if k in (1, 2) else s).up()

    def shells(k):
        """energy 6 with means (Lemma M), the others with suprema"""
        return add([shell(k, en) for en in range(8, emax+1, 2)], smaller(shell(k, 6), (swap*means.total(6, k, b, lambda n: a[n].power(2))).up()))
    six = [root_up(sup2d.dim((k,)*6), 6) for k in range(MAXN)]
    # sums over the states with energy >= 6 of K^2 sup|s|^2, sector by sector
    H = [(G*(shells(k)+tail((2, 2, 2), (), lambda n: (n+1)*a[n]*a[n]*six[n], emax+2, FL[k]))).up() for k in range(4)]

    def four(k):
        s = add([iv(v)*a[2].power(dict(lab).get(2, 0))*u.power(dict(lab).get(1, 0)) for lab, v in states[k, 4]])
        return smaller((s.over(3) if k in (1, 2) else s).up(), (swap*means.total(4, k, b, lambda n: a[n])).up())
    # partners of energy >= 8 of the states with energy 4, of energy >= 10 of the straight lines
    far4 = [(u.power(8)*four(k)*G).up() for k in range(3)]
    far2 = (u12*16*G).up()

    def merge(rows, wr, al=None):
        """sum of squares with truncation and rounding errors, pattern by pattern"""
        tot = ZERO
        for name in sorted({r[0] for r in rows}):
            v = [r for r in rows if r[0] == name]
            if al is None:
                s = units(sum(r[3] for r in v), 0)
                x = units(sum(r[2][0] for r in v), 0).sqrt()+wr[name]*units(sum(r[2][1] for r in v), 0).sqrt()
            else:
                s = units(sum(r[3][0] for r in v), 0)+4*al*units(sum(r[3][1] for r in v), 0)+4*al*al*units(sum(r[3][2] for r in v), 0)
                x = units(sum(r[2][0] for r in v), 0).sqrt()+2*al*c1*units(sum(r[2][1] for r in v), 0).sqrt()+(wr[name][0]+2*al*wr[name][1])*units(sum(r[2][2] for r in v), 0).sqrt()
            count = units(0, 4*sum(r[1] for r in v))                     # floors of the products, d_p <= 4
            if al is None:
                s = s+count*(16*iv(Q(S.YB[name], 1024)).power(2)+2)
            else:
                y0, y1 = [iv(Q(t, 1024)) for t in S.Y[name]]
                s = s+count*(8*(y0+2*al*y1).power(2)+2*(1+2*al).power(2))
            s = s.positive()
            tot = tot+(s.sqrt()+x).power(2).up()
        return tot.up()
    wc = {k: (units(4*w[0], 0), units(4*w[1], 0)) for k, w in S.W.items()}
    wb = {k: units(4*w, 0) for k, w in S.WB.items()}
    small = Q(u.lo >> 130, 1 << 30).power(5)
    out = {}
    for m in TW:
        s0, s1, s2 = [zee(S.Z[m[0], m[1]+2*m[2]][o], o) for o in range(3)]
        s1, s2 = [s+R(-y.hi, y.hi) for s, y in ((s1, (more[1]*s0.up()).up()), (s2, (more[2]*s0.up()).up()))]
        col = [S.column(m, x) for x in (4, 6, 8, 10)]
        cc = (add([merge(v, wc, ZERO) for v in col])+u12*G).up()

        def blk(f, x, y):
            return merge(S.block(m, f, x, y), wb)
        j2 = (blk(FL[0], 4, 4)+2*blk(FL[0], 4, 6)+2*far4[0]+H[0]).up()
        mu, best = j2.sqrt().up(), None
        for t in range(14, 34):                                          # trial vector 1 + al * (sum of the plaquette characters), Temple's inequality
            al = iv(Q(t, 10)*small)
            n = 1+(24*al*al).over(u.power(4))
            r = (s0+4*al*s1+4*al*al*s2).over(n).low()
            rest = (add([merge(v, wc, al) for v in col]).up().sqrt()+2*al*more[1]*u*u*G.sqrt()).power(2)       # K <= u^4 on the states of the column
            n2 = (s0+2*al*s1).power(2)+rest+u12*(1+48*al).power(2)*G
            n2 = n2.over(n).up()
            if mu.hi < r.lo and (mu*mu).hi < n2.lo:
                l = (n2-mu*r).over(r-mu).up()
                best = l if best is None else smaller(best, l)
        need(best is not None, 'REJECTED: top eigenvalue')
        tot = best.power(4)+(j2+(cc*cc).over(s0.low()*s0.low())).power(2)
        for f in range(3):
            ax = [f]+[i for i in range(3) if i != f]
            tw = seen(m, ax)
            v, tl, _ = S.L[tw[0], tw[1]+2*tw[2]]
            er, k4 = tl+S.WB['c']+16, range(4)
            W = [[u*u*units(v[4*i+j], er) for j in k4] for i in k4]
            sq = [add([W[i][k]*W[k][j] for k in k4]) for i in k4 for j in k4]
            hA = add([x.size().power(2) for x in sq]).up().sqrt()
            nA = max([add([x.size() for x in row]).up() for row in W], key=lambda x: x.hi)
            e1_, e2_ = tuple(int(i == f) for i in range(3)), tuple(int(i != f) for i in range(3))
            be = blk(e1_, 2, 4)+blk(e1_, 2, 6)+blk(e1_, 2, 8)+far2
            de = blk(e1_, 4, 4)+2*blk(e1_, 4, 6)+2*far4[1]+H[1]
            tot = tot+(hA+be).power(2)+(de+be).power(2)+2*be*(nA+de.up().sqrt()).power(2)
            tot = tot+(blk(e2_, 4, 4)+2*blk(e2_, 4, 6)+2*far4[2]+H[2]).power(2)
        out[m] = ((tot+H[3].power(2))*(1+x1).power(96)).up()
    y = [add([out[p, r, k].power(2) for p in (0, 1) for r in (0, 1)])*Q(1, 4) for k in (0, 1)]
    if detail is not None:
        detail.update(G=G, H=H, z=[max((out[m] for m in TW if sum(m) == k), key=lambda x: x.hi) for k in range(4)])
    return log(((y[0].power(2)+y[1].power(2))*Q(1, 2)).up()).up()


def closed_size(path):
    with open(path, 'rb') as h:
        x = array('q')
        x.fromfile(h, 16)
    return x[0]
