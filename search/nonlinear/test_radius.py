"""Replays check_radius.py against its expected output and refuses damaged copies.  usage: python3 -I -B test_radius.py [workers]"""
import subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
here = Path(__file__).resolve().parent; src = (here/'check_radius.py').read_text(); want = (here/'EXPECTED-check_radius.txt').read_text(); want72 = (here/'EXPECTED-check_radius-T72.txt').read_text(); more = {t: (here/('EXPECTED-check_radius-%s.txt' % t)).read_text() for t in ('T60', 'T48')}
D = [('ceil((2*(F(250, 249)*(2*far[l]-1)+1)', 'ceil((2*(F(250, 249)*(1*far[l]-1)+1)', 'one frame mean forgotten'),
('D1 = 4*((AC+B2)*D+pairs*d)', 'D1 = 4*(AC*D+pairs*d)', 'double squares: one sum forgotten'),
('+B2*d*D+prod_/2', '+prod_*d*D+prod_/2', 'multiplier lemma: 48 for 99'),
('M1 = (4*single+D1', 'M1 = (0+D1', 'single squares forgotten'),
('Eb = [d*F(250, 249)*F(far[l]-1, 2)', 'Eb = [d*F(250, 249)*F(far[l]-1, 4)', 'frame error halved'),
('for p in (v, move(v, a)) if p != O] for v, a in L]', 'for p in (v, move(v, a))[:1] if p != O] for v, a in L]', 'one end of each link'),
('abs(g(i, v)-g(i, move(v, a)))', 'abs(g(i, v)+g(i, move(v, a)))', 'sign in K'),
('ceil = lambda t: -((-t.numerator)//t.denominator)', 'ceil = lambda t: t.numerator//t.denominator', 'rounded down'),
('ceil((2*s_i+2*ga[l])*Xa*PO[l][k])', 'ceil((2*ga[l])*Xa*PO[l][k])', 'first-order loss forgotten'),
('g3 = [ceil(3*ga[l]*Xa*Xa*U)', 'g3 = [ceil(0*ga[l]*Xa*Xa*U)', 'quadratic loss forgotten'),
('gc = (24+mu_sharp*nc+M1*mc)*Xa*one', 'gc = 0*Xa*one', 'gradient on crossing links'),
('nb = {e: sum(n.get(image(e, a, s), 0) for a, s in faces)', 'nb = {e: sum(n.get(image(e, a, s), 0) for a, s in faces[:4])', 'n: half of the faces'),
('mb = {e: sum(m.get(image(e, a, s), 0) for a, s in faces)', 'mb = {e: sum(m.get(image(e, a, s), 0) for a, s in faces[:4])', 'm: half of the faces'),
('X=F(1, 1100)', 'X=F(1, 1050)', 'radius 1/1050 without a larger X'),
('Xa=F(1, 1000), X=F(1, 1100)', 'Xa=F(1, 850), X=F(1, 950)', 'X = 1/850'),
('bg=43', 'bg=41', 'background 1/41'),
("SET['m']+8*SET['s']", "SET['m']+SET['s']", 'one window for each internal link'),
('A[ix[w]][ix[v]] -= 1', 'A[ix[w]][ix[v]] -= 0', 'B*B not symmetric'),
('lo = down(F(8521, 100000))', 'lo = down(F(98521, 100000))', 'lowest eigenvalue of B*B'),
('det_block = nD*nD*4*F(11, 10)', 'det_block = nD*nD*2*F(11, 10)', 'block determinant, one end'),
('p_i, p_c = r27*Xa/al*Ni', 'p_i, p_c = F(0)*Xa/al*Ni', 'change of the lift forgotten'),
('assert X+nu2*Xa*X/al <= Xa', 'assert X+nu*Xa*X/al <= Xa; nu2 = nu', 'E|P| for E|P|^2'),
('det_link+det_mean;', 'det_link;', 'length of the mean forgotten'),
('ceil(18*Xa*KP[i][p])', 'ceil(Xa*KP[i][p]/10**6)', 'injectivity without the 18X')]
def run(text, *args):
    with tempfile.TemporaryDirectory() as d:
        f = Path(d)/'c.py'; f.write_text(text); r = subprocess.run([sys.executable, '-I', '-B', str(f), *args], capture_output=True, text=True); return r.returncode, r.stdout
code, out = run(src); assert code == 0 and out == want, 'the program does not give the expected output'; code, out = run(src, 'T72'); assert code == 0 and out == want72, 'setting T72'; 
for t in more: code, out = run(src, t); assert code == 0 and out == more[t], 'setting '+t
print('all four expected outputs reproduced')
def damaged(t):
    a, b, name = t; assert src.count(a) == 1, name; code, out = run(src.replace(a, b)); return name, 'refused' if code else ('other output' if out != want else 'NOT NOTICED')
with ThreadPoolExecutor(int(sys.argv[1]) if len(sys.argv) > 1 else 2) as pool: res = list(pool.map(damaged, D))
for name, r in res: print('%-14s %s' % (r, name))
assert all(r != 'NOT NOTICED' for _, r in res); print('%d damaged copies, none passes' % len(res))
