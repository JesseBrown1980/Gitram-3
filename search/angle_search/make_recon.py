# writes the second program (no code shared with window133.py) for another angle, target 1/10000, room for the multiplier and surplus: INV MUX SURPLUS(over 10^11) OUT
import sys
from pathlib import Path
inv, mux, sur = map(int, sys.argv[1:4]); s = Path('recon135.py').read_text()
def put(a, b):
    global s
    if s.count(a) != 1: raise SystemExit("site " + a)
    s = s.replace(a, b)
put('A0 = 33\n', 'A0 = %d\n' % inv); put('sure(100 * s.r1 > s.r2, "reference share")', 'sure(10000 * s.r1 > s.r2, "reference share")')
put('(100 * s.r1 - s.r2) * s.r2', '(10000 * s.r1 - s.r2) * s.r2')
put('s.mu = fx((540000 * A0 * A0 + 99 * 10100 * A0 + 24 * 10201) * kd, 10 ** 4 * A0 ** 3 * kn)', 's.mu = fx((540000 * A0 * A0 + 99 * 10100 * A0 + 24 * 10201) * kd * %d, 10 ** 7 * A0 ** 3 * kn)' % mux)
put('p.run(U // 1000)', 'p.run(ceil(%d * U, 10 ** 11))' % sur); put('window positive with 1/1000 to spare', 'window positive with %d/10^11 to spare' % sur)
Path(sys.argv[4]).write_text(s)
