# writes the integer program for another angle, floor and return constant from window133.py: INV P Q KAPPA100 OUT ; MU=sharp uses the sharper multiplier bound
# KAPPA100: numerator over 100, valid down to that angle by the test of the reading of 28 December, section 2, which is repeated here in exact fractions
import os, sys
from fractions import Fraction as F
from pathlib import Path
inv, p, q, k = map(int, sys.argv[1:5]); d = F(1, inv); R = 1 / (2 * F(k, 100)); good = False
if inv < 30: raise SystemExit("angle above 1/30: the frame estimates need at most 1/30")
for y in range(5, 40):
    y = F(y, 100); A = F(849, 10000) + (1 - 1 / y) * (F(306, 100) * d) ** 2; L = 1 - y - A - 16 * d * d; C = A - y * R * R
    good = good or (R > F(306, 100) * d and L > 0 and C > 0 and L * C > (4 * R * d) ** 2)
if not good: raise SystemExit("return constant")
s = Path('window133.py').read_text()
def put(a, b):
    global s
    if s.count(a) != 1: raise SystemExit("site " + a)
    s = s.replace(a, b)
put('INV = 34 ', 'INV = %d ' % inv); put('goal = rat(1, 100)', 'goal = rat(%d, %d)' % (p, q)); put('target 1/100" %', 'target %d/%d" %%' % (p, q))
put('kappa = rat(113, 100)', 'kappa = rat(%d, 100)' % k); put('need(INV >= 30, "return constant")', 'need(INV >= %d, "return constant")' % inv)
if os.environ.get('MU') == 'sharp':
    t = Path('window33s.py').read_text(); a = t.index('        # sharper bound of the multiplier'); b = t.index('        s.delta = rat(1, INV)')
    put('        s.mu = times(rat(54 * INV + 72, INV * INV), inverse(plus(rat(1), rat(-7225, 72 * INV * INV))))\n', t[a:b])
if os.environ.get('MUX', '1000') != '1000':                      # room for multipliers of fields near the background
    put('        s.delta = rat(1, INV)', '        s.mu = times(s.mu, rat(%d, 1000))\n        s.delta = rat(1, INV)' % int(os.environ['MUX']))
Path(sys.argv[5]).write_text(s)
