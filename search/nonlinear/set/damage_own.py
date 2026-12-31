"""damaged copies of own_set.py have to be refused or to print something else;  usage: python3 -I -B damage_own.py"""
import subprocess, sys, tempfile
from pathlib import Path
H = Path(__file__).resolve().parent; S = (H / 'own_set.py').read_text(); A = [str(H / 'own_kappa_s72_600_300.txt')] + '72 1120 480 170 177 950 75 4782969'.split()
run = lambda p, a: subprocess.run([sys.executable, '-I', '-B', str(p)] + a, capture_output=True, text=True)
good = run(H / 'own_set.py', A); assert good.returncode == 0 and good.stdout == (H / 'EXPECTED-own_set-s72.txt').read_text()
D = [("bend = 2 * times(X, X)", "bend = 0"), ("low_angle + r_square + bend + 4 * Y", "low_angle + r_square + bend"), ("turned4 = 4 *", "turned4 = 0 *"), ("own = times(low_angle, X)", "own = 0"), ("54 * corner_angle +", "0 * corner_angle +"), ("198 * step + 216 * X", "198 * step"), ("+ times(mu, mean1, X), alpha)", ", alpha)"),
     ("slide = max(turn) + root", "slide = 0 + root"), ("+ root(least(square(drag_matrix), FINE))", "+ 0"), ("speed = X + cdiv(81 * X, 20)", "speed = X"), ("cdiv(dens, BETA)", "0"), ("- 2 * times(s_c, X, X)", ""), ("+ times(k, p_in)\nu, v", "\nu, v"), ("+ share(times(xx, g2, total2(pair[l])), FI * FINE // 10 ** 4)", ""),
     ("+ share(faces8[0][l], alpha)", ""), ("+ total2(there)", ""), ("+ y_four", ""), ("+ 2 * times(delta, max(gen.values()))", ""), ("d_ += 2 * drift(*nxt)", "d_ += 0"), ("t = 2 * times(delta, gen[z])", "t = 0"), ("+ 4 * times(X, r_out + r_in + y_one)", ""), ("+ max(ring(t) for t in seen8)", ""),
     ("return min(out)", "return 0"), ("sum(FINE * FINE // t for t in ks)", "sum(2 * FINE * FINE // t for t in ks)"), ("steep_c = times(6 *", "steep_c = times(1 *"), ("weight = [times(3 *", "weight = [times(1 *"), ("i // 2 != j // 2", "i // 2 == j // 2")]
no = 0
for a, b in D:
    assert S.count(a) == 1, (S.count(a), a)
    with tempfile.TemporaryDirectory() as t:
        p = Path(t) / 'bad.py'; p.write_text(S.replace(a, b)); r = run(p, A)
    ok = r.returncode != 0 or r.stdout != good.stdout; no += r.returncode != 0
    assert r.returncode == 0 or 'Error: ' in r.stderr.rstrip().split('\n')[-1]
    print('refused ' if r.returncode else 'differs ' if ok else 'UNNOTICED', a[:70].replace('\n', ' '), flush=True); assert ok
for v, name in (('72 1120 480 170 177 950 75 4700000', 'beta 4700000'), ('72 1120 300 170 177 950 75 4782969', 'background 1/300'), ('72 900 480 170 177 950 75 4782969', 'room 0.9'), ('72 1120 480 172 177 950 75 4782969', 'radius 1/172'), ('72 1120 480 170 179 950 75 4782969', 'squares 1/179'), ('72 1120 480 170 177 1300 75 4782969', 'floor 0.13')):
    r = run(H / 'own_set.py', A[:1] + v.split()); print(name, 'refused' if r.returncode else 'ACCEPTED'); assert r.returncode
print('damages', len(D), 'refused', no)
