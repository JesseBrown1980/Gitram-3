# Own constants for Draft 7 (floating point; derived from the text before opening the programs)
from math import *
import numpy as np
from collections import defaultdict
from geom import *
eta = 1e-11; d1 = 1/2800; epsC = 3e-9; r = 1/35
# --- links: internal bound B, crossing bounds by k, by iteration from crude start (my own start: 30 delta)
P = face_paths(0); O = (0,)*4
ncount = [(w, sum(1 for l, _ in p if not (l[1] == 0 and l[0][0] == 1)), sum(1 for j in (1, 2, 3) if [l for l, _ in p if l[1] == 0 and l[0][0] == 1][0][0][j])) for w, p in P]
b = .00054+2*5.1*d1; c = [30*d1+2*5.1*d1+2*eta]*4
def pairs(v): v = list(v); s = sum(v); return (s*s-sum(t*t for t in v))/2
for it in range(60):
    b = 1.5*(d1+1.1*6*b*b)
    Gi = d1+1.1*6*b*b
    Gb = d1+1.1*max(pairs([c[k], c[k2], b, b]) for k in range(4) for k2 in range(4) if abs(k-k2) == 1)
    m = sum(w*(1.1*pairs([b]*ni+[c[k]])+(ni*b+c[k])**3/6) for w, ni, k in ncount)+1.01*eta
    c = [(3+k)*max(Gi, Gb)+m for k in range(4)]
print('internal', b, 'crossing', c, 'mean', m)
K = max(ni*b+c[k] for w, ni, k in ncount)+eta; print('K', K)
b, ccr, K = .00054, .00225, .0078
shift = 1.01*eta+.56*K*K; print('shift bound', shift, ' e_f sup', K/(1-K)*(K+shift))
xm = ccr+shift; ef = K/(1-K)*K
print('sum of 4 links, face', 2*(ccr+b), 'corner', 4*ccr)
# --- theta bar
vel = xm+ef; M_c = (4*vel)**2+4*K*K/(1-K)*1.02
M_f = (2*vel+2*b)**2+2*.02*K*K
th = d1
for _ in range(50): th = sqrt(1.001*(max(d1, epsC)**2+th*M_c/4))
print('theta bar', th)
L = sin(.00041)
# --- n_l (mean of |P| on paths through l)
def image(l, mu, sgn):   # map face direction 0 (+) to face mu, sign
    return l
nf = defaultdict(float)
for w, p in P:
    for l, s in p: nf[l] += w*len(p)
# internal links of a block over its eight faces: use symmetry: for face (mu,sgn) apply permutation swapping 0<->mu and reflection
def sym(l, mu, sgn):
    x, a = l; y = list(add(x, a)); x = list(x)
    for v in (x, y):
        v[0], v[mu] = v[mu], v[0]
        if sgn < 0: v[mu] = -v[mu]
    a2 = mu if a == 0 else (0 if a == mu else a)
    return (min(tuple(x), tuple(y)), a2)
nint = defaultdict(float)
for l in block_links(O):
    for mu in AX:
        for sgn in (1, -1): nint[sym(l, mu, sgn)] += nf[l]
print('n_l internal max', max(nint.values()), 'sum', sum(nint.values()), 'check', 8*sum(nf[l] for l in block_links(O)))
kcr = {l: sum(1 for j in (1, 2, 3) if l[0][j]) for l in face_links(O, 0)}
ncr = {k: max(nf[l] for l in kcr if kcr[l] == k) for k in range(4)}; print('n_l crossing by k', ncr)
rf = exp(r/2)-1; rc = exp(r)-1
s2 = 27*1.02*L/(1-K)
A = {k: 12*L+6*k*rc**2+6*(6-k)*rf**2+s2*ncr[k] for k in range(4)}; SA = sum(A[kcr[l]] for l in kcr)
e2 = 21*SA*(K/(1-K))**2
Xcr = max(1.05*A[k]+e2*ncr[k] for k in range(4)); nmax = max(nint.values())
inb = (12*L+(s2+e2)*nmax)*100/199+6*rf**2*1.25+Xcr*.51*8; between = Xcr*2.7
KK = max(inb, between)*exp(2*r)
print('parts inside: N and s2', (12*L+(s2+e2)*nmax)*100/199, 'face rho', 6*rf**2*1.25, 'crossing', Xcr*.51*8, ' between', between, ' K=', KK)
# sharper: weighted generalized eigenvalue? skip. From curl to W
n4 = sqrt(4*6*(100/199+8*.51*1.05+ .1))*.55*.0058; f = 1/(1-n4)
cost = KK*2.002*f*f*1.01
print('curl->W factor', f, ' cost share', cost)
eps0 = epsC+4.05*eta; co = lambda x: 1/tanh(x)
SB = co(r/2)**4
tp = 54*.75*eps0**2*exp(r)*SB+864*5.5*eps0**2; t = 1-cos(d1); t = 2*sin(d1/2)**2
print('t', t, "t'", tp, 'sum u', SB)
Np = L*M_c
s_w = (1-.5*exp(-r))*t+exp(-r)*(.75*eps0**2+.5*Np+1.5*rc**2*(4*sqrt(1.05*xm**2+21*ef**2))**2)
s_w2 = (1-0)*t+(.75*eps0**2+.5*Np+1.5*rc**2*(4*sqrt(1.05*xm**2+21*ef**2))**2)
print('angle of squares of W prime (1-u/2 kept at u=e^-r, or worst)', sqrt(2*s_w), sqrt(2*s_w2), ' touching', eps0+r*4*(xm+2*ef), 1/1300)
S = sum((1/k)*(408*(co(k*r/2)**4-1)+78*(4*co(k*r/2)**4+4*co(k*r/2)**3-8)) for k in range(1, 20000) if k*r/2 < 300)
u1 = SB; uf = 4*SB+4*co(r/2)**3
dens = 13*u1+.1*uf
beta = 9.**19
inner = 408*(log(1e4*beta)+3)+137*3+8*(78*(log(1e4*beta)+2)+84+3*1e6+20)
print('Jacobian', S, 'densities', dens, 'inner', inner, 'rest', S+dens+inner)
print('beta(t-tp)', beta*(t-tp), 'exponent', beta*(t-tp)-S-dens-inner, 'needed', beta/3e7, '4e10')
