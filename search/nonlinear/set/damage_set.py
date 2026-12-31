"""damaged copies of check_set.py have to be refused or to print something else;  usage: python3 -I -B damage_set.py"""
import subprocess, sys, tempfile
from pathlib import Path
H = Path(__file__).resolve().parent; S = (H / 'check_set.py').read_text(); A = [str(H / 'kappa_s72_600_300.txt')] + '72 1120 480 170 177 950 75 4782969'.split()
run = lambda p, a: subprocess.run([sys.executable, '-I', '-B', str(p)] + a, capture_output=True, text=True)
good = run(H / 'check_set.py', A); assert good.returncode == 0 and good.stdout == (H / 'EXPECTED-check_set-s72.txt').read_text()
D = [("SEC = 2 * X * X", "SEC = 0 * X"), ("+ SEC + 4 * Y                                     #", "+ SEC + 0 * Y                                     #"), ("4 * dB * X + 4 * Y", "4 * dB * X"), ("SINGLE * ANG_CORNER", "0 * ANG_CORNER"), ("4 * len(PAIRS) * X))", "0 * X))"),
     ("Q(max(MOVE), UNIT) + norm(SHIFT)", "norm(SHIFT)"), ("+ norm(SHIFT)", ""), ("S_IN, S_CR = 8 * BI, BC", "S_IN, S_CR = 9 * BI, BC"), ("EXTRA = DENS.over(BETA)", "EXTRA = Q(0)"), ("(8 * X + 4 * dB) * (SC + YF) + Y4", "Y4"), ("+ Y4 + 2 * d", "+ 2 * d"),
     ("X * (4 * SC + 4 * SI + 4 * YF)", "0 * X"), ("root_up(kap) + frame_loss(x, a, b)", "root_up(kap)"), ("(deviation(*e) + 2 * deviation(*f)) if first", "deviation(*e) if first"), ("+ (X * X * ONE * ONE * size([Q(t, UNIT) for t in SUM2[l]])).over(F_IN)", ""), ("(X * X * s1).over(F_IN)", "Q(0)"),
     ("(X * X * N_CR * N_CR).over(alpha * alpha * F_CR))\nneed((len(C_IN)", "Q(0))\nneed((len(C_IN)"), ("64 * CL <= BETA", "49 * CL <= 0 * BETA"), ("MEAN_MOVE = X +", "MEAN_MOVE = 0 *"), ("- 2 * SLIDE * X)", ")"), ("for a, s in FACES), Q(0)))\n    C_IN", "for a, s in FACES[:4]), Q(0)))\n    C_IN")]
no = 0
for a, b in D:
    assert S.count(a) == 1, (S.count(a), a)
    with tempfile.TemporaryDirectory() as t:
        p = Path(t) / 'bad.py'; p.write_text(S.replace(a, b)); r = run(p, A)
    ok = r.returncode != 0 or r.stdout != good.stdout; no += r.returncode != 0
    print('refused ' if r.returncode else 'differs ' if ok else 'UNNOTICED', a[:70].replace('\n', ' ')); assert ok
for v, name in ((['72', '1120', '480', '169', '177', '950', '75', '4782969'], 'radius 1/169'), (['72', '1120', '480', '170', '172', '950', '75', '4782969'], 'squares 1/172'), (['72', '1120', '480', '170', '177', '950', '75', '4700000'], 'beta 4700000'), (['72', '1120', '300', '170', '177', '950', '75', '4782969'], 'background 1/300'), (['72', '900', '480', '170', '177', '950', '75', '4782969'], 'room 0.9')):
    r = run(H / 'check_set.py', A[:1] + v); print(name, 'refused' if r.returncode else 'ACCEPTED')
print('damages', len(D), 'refused', no)
