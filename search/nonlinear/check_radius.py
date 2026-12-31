"""Exact constants for DRAFT-2.md (fractions and integers only).  usage: python3 -I -B check_radius.py [R134 | T72 | T60 | T48 | L36 | L48 | L60 | L72 | W48 | W60]
R134, T72, T60, T48: lift |a| <= X + E|P|^2 Xa X/alpha.  L.. and W..: the same tables with |a| <= X + E|P|^2 X^2/(2 alpha), section 11 of the draft (the residual of the
constraints at z vanishes to first order); L: the caps and backgrounds of the first four; W: other caps, found by the second reader."""
from fractions import Fraction as F
from itertools import product, permutations
from math import isqrt
import sys
which = sys.argv[1] if len(sys.argv) > 1 else 'R134'
SET = {'R134': dict(inv=36, room=None, m=F(12769, 1080000), s=F(1, 400), Xa=F(1, 1000), X=F(1, 1100), bg=43, ci=F(1, 100), cc=F(1, 1000), KJ=239, b0=10**6, ki=F(9, 10)),
       'T72': dict(inv=72, room=F(112, 100), m=F(0), s=F(925, 10000), Xa=F(1, 340), X=F(1, 410), bg=480, ci=F(1, 8), cc=F(1, 15), KJ=270, b0=10**5, ki=F(9, 10)),
       'T60': dict(inv=60, room=F(110, 100), m=F(0), s=F(813, 10000), Xa=F(1, 360), X=F(1, 435), bg=180, ci=F(1, 10), cc=F(1, 20), KJ=270, b0=10**5, ki=F(9, 10)),
       'T48': dict(inv=48, room=F(110, 100), m=F(0), s=F(588, 10000), Xa=F(1, 400), X=F(1, 480), bg=93, ci=F(1, 20), cc=F(1, 40), KJ=270, b0=10**5, ki=F(9, 10)),
       'L36': dict(inv=36, room=None, m=F(12769, 1080000), s=F(1, 400), Xa=F(1, 1000), X=F(1, 1034), bg=43, ci=F(1, 100), cc=F(1, 1000), KJ=239, b0=10**6, ki=F(9, 10), half=True),
       'L48': dict(inv=48, room=F(110, 100), m=F(0), s=F(588, 10000), Xa=F(1, 400), X=F(1, 432), bg=93, ci=F(1, 20), cc=F(1, 40), KJ=270, b0=10**5, ki=F(9, 10), half=True),
       'L60': dict(inv=60, room=F(110, 100), m=F(0), s=F(813, 10000), Xa=F(1, 360), X=F(1, 392), bg=180, ci=F(1, 10), cc=F(1, 20), KJ=270, b0=10**5, ki=F(9, 10), half=True),
       'L72': dict(inv=72, room=F(112, 100), m=F(0), s=F(925, 10000), Xa=F(1, 340), X=F(1, 372), bg=480, ci=F(1, 8), cc=F(1, 15), KJ=270, b0=10**5, ki=F(9, 10), half=True),
       'W48': dict(inv=48, room=F(110, 100), m=F(0), s=F(588, 10000), Xa=F(1, 283), X=F(1, 315), bg=150, ci=F(1, 20), cc=F(1, 40), KJ=290, b0=10**5, ki=F(9, 10), half=True),
       'W60': dict(inv=60, room=F(110, 100), m=F(0), s=F(813, 10000), Xa=F(1, 276), X=F(1, 307), bg=480, ci=F(1, 10), cc=F(1, 20), KJ=290, b0=10**5, ki=F(9, 10), half=True)}[which]
AX = range(4)
def need(ok, text):
    """stops also under python3 -O"""
    if not ok: raise SystemExit('REJECTED: '+text)
need(SET['inv'] >= 34, 'the constants 3.998 and 249/250 are proved for angles up to 1/33.7 and 1/30')
def show(x, k=6):
    """a fraction as a decimal, rounded up in the last place, with integers only"""
    t = -((-abs(x).numerator*10**k)//abs(x).denominator); return ('-' if x < 0 else '')+'%d.%0*d' % (t//10**k, k, t % 10**k)
def up(x, k=12): return F(isqrt(int(x*10**(2*k)))+1, 10**k)          # upper bound of a square root
def down(x, k=12): return F(isqrt(int(x*10**(2*k))), 10**k)
def move(x, a, k=1): y = list(x); y[a] += k; return tuple(y)

# --- the path mean of one face: reduced words from the centre 0 to the centre 3 e_0
words = []
for z in product((-1, 0, 1), repeat=4):
    orders = list(permutations([a for a in AX if z[a]]))
    for l in orders:
        for r in orders:
            x, word = (0,)*4, []
            for a, s in [(a, z[a]) for a in l]+[(0, 1)]*3+[(a, -z[a]) for a in reversed(r)]:
                y = move(x, a, s); e = (min(x, y), a)
                if word and word[-1] == (e, -s): word.pop()
                else: word.append((e, s))
                x = y
            need(x == (3, 0, 0, 0), 'x == (3, 0, 0, 0)'); words.append((F(1, 81*len(orders)**2), word))
need(sum(w for w, _ in words) == 1, 'sum(w for w, _ in words) == 1')
crossing = lambda e: e[1] == 0 and e[0][0] == 1
need(all(sum(crossing(e) for e, _ in p) == 1 for _, p in words), 'all(sum(crossing(e) for e, _ in p) == 1 for _, p in words)')
nu = sum(w*len(p) for w, p in words); nu2 = sum(w*len(p)**2 for w, p in words)
m, n = {}, {}                                                        # E[l in P],  E[|P| ; l in P]
for w, p in words:
    for e, _ in p: m[e] = m.get(e, 0)+w; n[e] = n.get(e, 0)+w*len(p)
print('words', len(words), 'longest', max(len(p) for _, p in words), 'mean length', show(nu), 'mean square', show(nu2), 'links', len(m))

# --- one block: 80 sites, 216 internal links, eight faces
S = [v for v in product((-1, 0, 1), repeat=4)]; O = (0,)*4; sites = [v for v in S if v != O]; ix = {v: i for i, v in enumerate(sites)}
L = [(v, a) for v in S for a in AX if v[a] < 1]; need(len(L) == 216, 'len(L) == 216')
def image(e, a, side):
    """link of the face in direction a (side 0: this block is the source, side 1: the target) -> link of the standard window, seen from this block"""
    (x, b) = e; c = b
    perm = lambda k: a if k == 0 else (0 if k == a else k)             # exchange the axes 0 and a
    y = [x[perm(k)] for k in AX]; c = perm(b)
    if side: y[0] += 3
    return (tuple(y), c)
faces = [(a, s) for a in AX for s in (0, 1)]
mb = {e: sum(m.get(image(e, a, s), 0) for a, s in faces) for e in L}; nb = {e: sum(n.get(image(e, a, s), 0) for a, s in faces) for e in L}
shell = lambda v: sum(map(abs, v)); far = {e: max(shell(e[0]), shell(move(*e))) for e in L}
for j in range(1, 5): print('shell', j, 'links', sum(far[e] == j for e in L), 'max mean occurrence', show(max(mb[e] for e in L if far[e] == j)), 'n', show(max(nb[e] for e in L if far[e] == j)))
mc = max(m[e] for e in m if crossing(e)); nc = max(n[e] for e in n if crossing(e)); print('crossing: m <=', show(mc), 'n <=', show(nc))
need(sum(mb.values())+sum(m[e] for e in m if crossing(e))*4 == 4*nu, 'sum(mb.values())+sum(m[e] for e in m if crossing(e))*4 == 4*')  # every letter of the four outgoing faces is counted once per block


# --- counts used in the text (deviations of links in the window with midpoint 3/2)
mid = (F(3, 2), F(0), F(0), F(0)); dev = lambda x, a: F(sum(abs(x[j]-mid[j]) for j in AX if j != a), 2)
T3 = list(product((-1, 0, 1), repeat=3)); sq = [(t, j) for t in T3 for j in (1, 2, 3) if t[j-1] < 1]; near = lambda t: (1,)+t; need(len(sq) == 54, 'len(sq) == 54')
B2 = sum(dev(near(t), j)+dev((2,)+t, j) for t, j in sq); AC = sum(dev(near(t), 0)+dev(move(near(t), j), 0) for t, j in sq); prod_ = sum(dev(near(t), 0)*dev(move(near(t), j), 0) for t, j in sq)
single = sum(1 for t in T3 for j in (1, 2, 3) for k_ in (-1, 1) if abs(t[j-1]+k_) > 1); pairs = len(sq); need((B2, AC, prod_, single, pairs) == (99, 99, 48, 54, 54), '(B2, AC, prod_, single, pairs) == (99, 99, 48, 54, 54)')
half = 0
for w, p in words:
    t = 0
    for e, _ in p:
        if crossing(e): t += dev(*e)/2; break
        t += dev(*e)
    half += w*t*t
need(half == F(1057, 54), 'half == F(1057, 54)')

# --- constants at the angle d = 1/36
d = F(1, SET['inv']); D = F(101, 100)*d; e_ = half*D*D; x_ = 1-e_; q_ = 2*e_/(2*x_-e_); Lam = 2*e_+(1-x_+e_)*q_+q_*q_/2
lemma = single*d+B2*d*D+prod_/2*d*D*D; mu_sharp = lemma/(1-Lam)
mu_old = (54*d+72*d*d)/(1-F(7225, 72)*d*d) if SET['room'] is None else mu_sharp*SET['room']
D1 = 4*((AC+B2)*D+pairs*d)                                                   # change of the 54 squares with two crossing links, per X
print('Lambda', show(Lam), 'multiplier: at the background <=', show(mu_sharp), ' allowed by the certificate', show(mu_old))

# the grounded block: K = (B*B)^-1 B*, exactly
N = 80; A = [[F(0)]*N for _ in range(N)]
for v, a in L:
    w = move(v, a)
    for p in (v, w):
        if p != O: A[ix[p]][ix[p]] += 1
    if v != O and w != O: A[ix[v]][ix[w]] -= 1; A[ix[w]][ix[v]] -= 1
def invert(A):
    n_ = len(A); M = [r[:]+[F(int(i == j)) for j in range(n_)] for i, r in enumerate(A)]
    for i in range(n_):
        p = 1/M[i][i]; M[i] = [t*p for t in M[i]]
        for k in range(n_):
            if k != i and M[k][i]:
                f = M[k][i]; M[k] = [s-f*t for s, t in zip(M[k], M[i])]
    return [r[n_:] for r in M]
G = invert(A)
g = lambda i, p: G[i][ix[p]] if p != O else F(0)
U = 10**9; ceil = lambda t: -((-t.numerator)//t.denominator)
absK = [[ceil(abs(g(i, v)-g(i, move(v, a)))*U) for v, a in L] for i in range(N)]              # |K| over U, rounded up
Eb = [d*F(250, 249)*F(far[l]-1, 2) for l in L]                                                # |G_W-B| <= Eb (|w_x|+|w_y|)
C = [ceil((2*(F(250, 249)*(2*far[l]-1)+1)/down(F(3998, 1000))+1)*U) for l in L]                # change of the frame of a link, per X, over U
ends = [[ix[p] for p in (v, move(v, a)) if p != O] for v, a in L]
KE = [[0]*N for _ in range(N)]
for i in range(N):
    for l in range(216):
        t = ceil(F(absK[i][l])*Eb[l])
        for p in ends[l]: KE[i][p] += t
def perron(M, rounds=60):
    """upper bound of the largest eigenvalue of a nonnegative matrix over U: max (Mv)_i/v_i for a positive v"""
    n_ = len(M); v = [U]*n_
    for _ in range(rounds):
        w = [sum(a*b for a, b in zip(r, v)) for r in M]; top = max(w); v = [t*U//top+U//10**6 for t in w]
    return max(F(sum(a*b for a, b in zip(r, v)), v[i]*U) for i, r in enumerate(M))
rad = perron(KE); print('contraction of the frame equation', show(rad)); need(rad < 1, 'rad < 1')
KC = [[ceil(F(absK[i][l]*C[l], U)) for l in range(216)] for i in range(N)]
# Omega = (1-KE)^-1 KC : solve exactly through the inverse of (1-KE), then round up and test the inequality
R1 = invert([[F(int(i == j))-F(KE[i][j], U) for j in range(N)] for i in range(N)])
need(min(min(r) for r in R1) >= 0, 'min(min(r) for r in R1) >= 0')
R1i = [[ceil(t*U)+1 for t in r] for r in R1]
Om = [[ceil(F(sum(R1i[i][p]*KC[p][l] for p in range(N)), U))+1000 for l in range(216)] for i in range(N)]
for i in range(N):
    for l in range(0, 216, 1):
        need(U*(Om[i][l]-KC[i][l]) >= sum(KE[i][p]*Om[p][l] for p in range(N)), 'U*(Om[i][l]-KC[i][l]) >= sum(KE[i][p]*Om[p][l] for p in rang')
gram = lambda M: [[ceil(F(sum(a*b for a, b in zip(r, s)), U)) for s in M] for r in M]
print('|omega| <= X |w| times', show(up(perron(gram(Om)))))

# --- the final form for |a| <= Xa = 1/1000
Xa, X = SET['Xa'], SET['X']; s_i, s_c = SET['m']+8*SET['s'], SET['s']
al = 1-Lam-nu*Xa; need(al > 0, 'al > 0')
reach = X+nu2*X*X/(2*al) if SET.get('half') else X+nu2*Xa*X/al
need(reach <= Xa, 'X+nu2*Xa*X/al <= Xa')  # the lift keeps |a| <= Xa
need(F(1, SET['bg'])+4*Xa <= d, 'F(1, SET["bg"])+4*Xa <= d')  # angles stay below d
muW = (lemma+D1*Xa)/al; need(muW <= mu_old, 'muW <= mu_old'); print('multiplier at W <=', show(muW))
M1 = (4*single+D1+mu_sharp*nu)/al; one = 1+Xa*Xa
ga = [(24+mu_sharp*nb[l]+M1*mb[l])*Xa*one for l in L]; gc = (24+mu_sharp*nc+M1*mc)*Xa*one
print('change of the multiplier <=', show(M1), 'X; gradient on a link <=', show(max(ga)/Xa), 'X, crossing', show(gc/Xa), 'X')
PO = [[sum(Om[p][k] for p in ends[l]) for k in range(216)] for l in range(216)]            # |w_x|+|w_y| <= Xa PO |w|, over U
E = [[ceil((2*s_i+2*ga[l])*Xa*PO[l][k]) for k in range(216)] for l in range(216)]
g3 = [ceil(3*ga[l]*Xa*Xa*U) for l in range(216)]; W3 = [[g3[l]*t for t in PO[l]] for l in range(216)]
quad = [[0]*216 for _ in range(216)]
for l in range(216):
    if g3[l]:
        r, q = PO[l], W3[l]
        for i in range(216):
            f = r[i]; row = quad[i]
            for k in range(216): row[k] += f*q[k]
M = [[(E[i][k]+E[k][i]+1)//2+quad[i][k]//U**2+1+(ceil(F(7, 10)*Xa*ga[i]*U) if i == k else 0) for k in range(216)] for i in range(216)]
lam = perron(M, 40); print('sums of the matrices', sum(map(sum, absK)), sum(map(sum, KE)), sum(map(sum, Om)), sum(map(sum, E)), sum(map(sum, quad))//U**2, sum(C), ceil(sum(ga)*U)); print('losses on internal links <=', show(lam), 'of', show(s_i))
j_v = [shell(v) for v in sites]; Oj = up(perron([[ceil(F(sum(a*b for a, b in zip(Om[i], Om[k]))*ceil(up(F(j_v[i]*j_v[k]))*U), U*U)) for k in range(N)] for i in range(N)]))
NB = [[n.get(image(e, a, s), F(0)) for e in L] for a, s in faces]; Ni = up(2*perron([[ceil(sum(x*y for x, y in zip(r, t))*U) for t in NB] for r in NB])); Nc = up(sum(n[e]**2 for e in n if crossing(e)))
print('norms', show(Ni), show(Nc), show(Oj))
r27, r2 = up(F(27)), up(F(2)); p_i, p_c = r27*Xa/al*Ni, r27*Xa/al*Nc
q_i = s_i*(1-2*Xa*Xa)-lam-6*gc*Xa*Xa*Oj*Oj; q_c = s_c*(1-2*Xa*Xa)-F(7, 10)*Xa*gc; cross = (2*s_c+2*gc)*r2*Xa*Oj
c_i, c_c = SET['ci'], SET['cc']; k = c_c/(1-p_c)**2
aa, bb, off = q_i-c_i-k*p_i*p_i, q_c-k, cross/2+k*p_i
print('remaining floors, 10^-9:', *(t.numerator*U//t.denominator for t in (q_i, q_c)), 'cross', ceil(cross*U), 'lift', ceil(p_i*U), ceil(p_c*U), 'length', ceil(reach*U)); print('final test, 10^-9:', *(t.numerator*U//t.denominator for t in (aa, bb)), 'against', ceil(off*U)); need(aa > 0 and bb > 0 and aa*bb >= off*off, 'aa > 0 and bb > 0 and aa*bb >= off*off')
print('D2F >= (%s)|w internal|^2 + (%s)|w crossing|^2 for |z| <= %s, background angles <= 1/%d' % (c_i, c_c, X, SET['bg']))

# --- the measure: second derivative of the logarithm of the Jacobian
lo = down(F(8521, 100000)); nK = 1/lo                                  # |K| = 1/sqrt(lowest eigenvalue of B*B), Reading of 28 December
KP = [[sum(absK[i][l] for l in range(216) if p in ends[l]) for p in range(N)] for i in range(N)]; inj = perron([[KE[i][p]+ceil(18*Xa*KP[i][p]) for p in range(N)] for i in range(N)])
print('injectivity: contraction', show(inj)); need(inj < 1, 'inj < 1')
nKE, nKP = up(perron(gram(KE))), up(perron(gram(KP))); need(nKE+nKP*Xa*F(11, 10) < 1, 'nKE+nKP*Xa*F(11, 10) < 1')  # operator norms, the matrices are not symmetric
nD = nK/(1-nKE-nKP*Xa*F(11, 10)); nmax = max(nb.values())
ap2 = (1+up(p_i*p_i+p_c*p_c))**2                                    # |a'|^2 <= ap2 |w|^2
det_block = nD*nD*4*F(11, 10)+nD*2*r2*F(4, 6)*F(11, 10); det_face = 3*nmax*((1+1/al)/al+1/al**2)*ap2; det_link = 27*Xa*nmax/al*ap2
rV = 1-2*e_; det_mean = 3*(1+1/al)*nmax*ap2/rV                          # the averages are V/|V|, so each face carries |V|^3
KJ = det_block+det_face+det_link+det_mean; print('Jacobian: block', show(det_block, 2), 'faces', show(det_face, 2), 'links', show(det_link, 2), 'length of the mean', show(det_mean, 2), 'sum', show(KJ, 2)); need(KJ <= SET['KJ'], 'KJ <= SET["KJ"]')
b0 = SET['b0']; need(b0*c_c-KJ >= b0*F(3, 4)*c_c and b0*c_i-KJ >= b0*SET['ki']*c_i, 'b0*c_c-KJ >= b0*F(3, 4)*c_c and b0*c_i-KJ >= b0*SET["ki"]*c_')
print('for beta >= %d the density is log-concave with constant at least (3/4)(%s) beta on every link' % (b0, c_c))
print('PASS')
