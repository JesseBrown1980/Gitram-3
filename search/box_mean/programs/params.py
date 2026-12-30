#!/usr/bin/env python3
"""Parameters of overlap.c at the coupling p/q, all rounded up (scale 2^54, sums of suprema 2^20).  The note, sections 3 and 5.
usage: params.py p q table_c.bin out.txt"""
import sys
from array import array
import sup2d
from rat import Q, R, hull, iv, root_up
from weights import NM, bessel, ratios

SMALL = Q(1, 1 << 100)
TAB = {}


def layer_table():
    if not TAB:
        TAB.update(sup2d.table(12))
    return TAB


def exp_minus(x):
    """lower bound of exp(-x), 0 < x < 30"""
    t, s = iv(1), iv(0)
    for k in range(80):
        s = s+t
        t = t*x.over(k+1)
    return iv(1).over(s+2*t).low()


def c0(p, q):
    """c0(b) = 2 I_1(b)/b, the integral of exp(b s)"""
    return R(bessel(1, p, q, False) >> 100, (bessel(1, p, q, True) >> 100)+1)*Q(2*q, p)


def cut(p, q, nm=NM):
    """x with w <= w'(1 + x) and w' <= w(1 + x), w' = weight cut above the label nm: x = eta/(min w - eta)"""
    a = ratios(p, q, 40)
    eta = iv(Q(1, 1 << 110))                          # labels above 40
    for n in range(nm+1, 41):
        eta = eta+(n+1)*(n+1)*iv(a[n][1])
    low = exp_minus(iv(Q(p, q))).over(c0(p, q))
    if not (4*eta).below(low):
        raise ValueError('cut of the weight')
    return eta.up().over((low-eta).low()).up()


def insertion(p, q, nm=NM):
    """The tables hold C(s w) and C(s^2 w), C = labels up to nm, not s C(w) and s^2 C(w).
    returns e1, e2 with |s^j w' - C(s^j w)| <= e_j w' at every field, w' = C(w), from |chi_n| <= n+1 and the smallest value of w'"""
    a = ratios(p, q, nm+3)
    ex = [(n+1)*x[1] for n, x in enumerate(a)]

    def s(v, n):
        return (v[n-1] if n else Q(0))+(v[n+1] if n+1 < len(v) else Q(0))
    e = ex[:nm+1]+[Q(0)]*3
    # labels above nm: only the cut weight contributes; labels up to nm: only the part of w above the cut is missing
    d1 = Q(1, 2)*(e[nm]*(nm+2)+ex[nm+1]*(nm+1))
    rest = [Q(0)]*(nm+1)+ex[nm+1:]
    twice = [[s([s(v, k) for k in range(nm+5)], n) for n in range(nm+3)] for v in (e, rest)]
    d2 = Q(0)
    for n in range(nm+3):
        d2 = d2+Q(n+1, 4)*(twice[0][n] if n > nm else twice[1][n])
    eta = iv(Q(1, 1 << 110))
    for n, x in enumerate(ratios(p, q, 40)):
        if n > nm:
            eta = eta+(n+1)*(n+1)*iv(x[1])
    low = iv((exp_minus(iv(Q(p, q))).over(c0(p, q))-eta).low())
    return iv(d1).over(low).up(), iv(d2).over(low).up()


def params(p, q):
    a = [iv(x[1]) for x in ratios(p, q, 16)]
    u, b, bi = a[1], Q(p, q), Q(q, p)
    x1, x2 = cut(p, q), cut(2*p, q)
    f4 = c0(2*p, q).over(c0(p, q)*c0(p, q)).power(4)*(1+x1).power(8)*(1+x2).power(4)
    t = layer_table()
    total = {}
    for e, v in t.items():
        total[e] = Q(0)
        for x in v.values():
            total[e] = total[e]+x[1]
    sc6 = 1+total[2]+total[4]+total[6]

    def lin(e):
        return e*bi+8*u+1
    t8 = t8d = iv(0)
    for e in (8, 10, 12):
        for lab, v in t[e].items():
            k = iv(v[1])
            for n in lab:
                k = k*a[n]
            t8, t8d = t8+k, t8d+k*lin(e)
    # energy 14 and more: dim Inv <= prod (k+1)^(1/4), odd labels on an even subgraph, factor theta^(E-14), theta = 11/5
    th = Q(11, 5)
    ev, od = iv(1)+hull(0, Q(1, 1000000)), hull(0, Q(1, 1000000))
    for k in range(1, 16):
        g = (k+1)*a[k]*th.power(k)*root_up(k+1, 2)
        if k % 2:
            od = od+g
        else:
            ev = ev+g
    tail = iv(0)
    for m in range(256):
        deg = [0]*4
        for i, (x, y) in enumerate(sup2d.LINKS):
            if m >> i & 1:
                deg[x] ^= 1
                deg[y] ^= 1
        if not any(deg):
            h = bin(m).count('1')
            tail = tail+od.power(h)*ev.power(8-h)
    tail = tail*Q(1).over(th.power(14))
    t8, t8d = t8+tail, t8d+tail*lin(14)
    # factor of the first insertion against the plain tail: energies at least 11 or 12 together / both states large
    c = [12*bi+16*u, lin(8)*t8d.over(t8), lin(7)*t8d.over(t8)]
    c = max(c, key=lambda x: x.hi).up()
    return {'f4': f4.up(), 'u': u.up(), 't8': t8.up(), 'sc6': sc6, 'c1': (c+8).up(), 'c2': (c*c+16*c+80).up(), 'x1': x1}


def rho_states(table):
    """bound of |s|^2 for the closed states with energy up to 6, in the order of the table"""
    out, memo = [], {}
    with open(table, 'rb') as h:
        head = array('q')
        head.fromfile(h, 16)
        for _ in range(head[0]):
            l = tuple(h.read(16)[:8])
            if sum(l) > 6:
                break
            if l not in memo:
                memo[l] = sup2d.rho(l) if any(l) else Q(1)
            out.append(memo[l])
    return out


def up(x, s):
    return -(-iv(x).hi >> (160-s))


if __name__ == '__main__':
    r = params(int(sys.argv[1]), int(sys.argv[2]))
    rho = rho_states(sys.argv[3])
    with open(sys.argv[4], 'w') as h:
        for v in [up(r['f4'], 54), up(r['u'], 54), up(r['t8'], 54), up(r['sc6'], 20), len(rho)]+[up(x, 20) for x in rho]:
            h.write(str(v)+'\n')
