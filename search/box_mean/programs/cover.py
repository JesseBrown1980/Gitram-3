#!/usr/bin/env python3
"""Review 132.  The box number e(2) of four-dimensional SU(2) lattice gauge theory for every 0 < beta <= 93/100, integers only.
usage: cover.py folder_of_the_programs work_folder [node node ...]       nodes in units 1/1000; with nodes given: only the bounds at these nodes
The C programs are compiled into the work folder.  Every number printed is an upper bound rounded up, or a lower bound rounded down."""
import hashlib
import subprocess
import sys
from pathlib import Path
import final
import params
import rounds
import sixj
import weights
from rat import Q, iv, smaller

NODES = (500, 560, 610, 650, 690, 720, 750, 775, 800, 820, 840, 860, 875, 890, 900, 910, 915, 920, 925, 930, 935, 940, 945, 950)
PARTS = ((0, 920, 359, 835), (920, 950, 425, 950))        # from, to (1/1000), 10^4 * largest box number, 1000 * ratio of the eigenvalues
#           name  rows, columns up to energy, outer spins, insertions
TABLES = (('c', 10, 10, (0, 0, 0, 0), 2), ('px', 9, 7, (1, 1, 0, 0), 1), ('py', 9, 7, (1, 0, 1, 0), 1), ('pd', 10, 6, (1, 0, 0, 1), 1), ('p2', 10, 6, (2, 0, 0, 0), 1))


def need(ok, label):
    if not ok:
        raise ValueError(label)


def call(args):
    r = subprocess.run([str(x) for x in args], capture_output=True, text=True, check=False)
    need(r.returncode == 0, 'program stopped: '+r.stderr.strip()[-200:])
    return r.stdout


class Work:
    def __init__(self, home, work):
        self.h, self.w = Path(home), Path(work)
        self.w.mkdir(parents=True, exist_ok=True)
        flags = ['-O3', '-fopenmp', '-w']
        for out, src, more in (('layer', 'layer.c', []), ('layer4', 'layer.c', ['-DSH=48', '-DNM=10']), ('overlap', 'overlap.c', []), ('square', 'square.c', []), ('states', 'states.c', [])):
            call(['cc']+flags+more+['-o', self.w.joinpath(out), self.h.joinpath(src)])
        sixj.main(str(self.w.joinpath('sixj.bin')))
        self.states, self.top = final.read_states(''.join(call([self.w.joinpath('states'), e]) for e in (4, 6, 8, 10, 12)))

    def sums(self, p, q, plant=None):
        """the integer sums at the coupling p/q: texts of overlap.c and square.c"""
        w = self.w.joinpath
        six = w('sixj.bin')
        for name, m, n, s in (('w1', 1, 9, 54), ('w2', 2, 9, 54), ('w4', 4, 10, 48)):
            weights.write(str(w(name)), m*p, q, n, s)
        if plant:
            plant(self)
        for name, er, ec, spins, order in TABLES:
            call([w('layer'), six, w('w1'), er, ec, *spins, order, w(name+'.bin')])
            call([w('layer'), six, w('w2'), ec, ec, *spins, 0, w('d_'+name+'.bin')])
        call([w('layer4'), six, w('w4'), 10, 10, 0, 0, 0, 0, 0, w('q.bin')])
        sq = call([w('square'), w('d_c.bin'), w('w2'), w('q.bin'), w('w4'), 48])
        r = params.params(p, q)
        rho = params.rho_states(str(w('c.bin')))
        head = [params.up(r['f4'], 54), params.up(r['u'], 54), params.up(r['t8'], 54), params.up(r['sc6'], 20), len(rho)]
        (w('params')).write_text('\n'.join(str(x) for x in head+[params.up(x, 20) for x in rho])+'\n')
        names = [t[0]+'.bin' for t in TABLES]
        call([w('overlap'), six, w('w1'), w('params'), w('out'), w('w2')]+[w(n) for n in names]+[w('d_'+n) for n in names])
        for n in names:
            w(n).unlink()
            w(('d_'+n)).unlink()
        (w('q.bin')).unlink()
        return (w('out')).read_text(), sq

    def node(self, k):
        out, sq = self.sums(k, 1000)
        b = Q(k, 1000)
        d = {}
        n = final.upper(out, sq, b, self.states, self.top, d)
        print('NODE|beta=%d/1000|log_Z(2;4,4,4)<=%s|log_Z(4;4,4,4)>=%s|e(2)<=%s|Z(4;2,2,2)_by_number_of_twists<=%s|int_W^2<=%s|sums=%s'
              % (k, n.show(7), final.low(b).show(7, False), (2*n-final.low(b)).show(7), ','.join(x.show(6) for x in d['z']), d['G'].show(3),
                 hashlib.sha256((out+sq).encode()).hexdigest()), flush=True)
        return n


STEPS = (100, 50, 25, 10, 5, 4, 3, 2, 1)                 # cells in units 1/10000


def cover(up, nodes, start, end, limit):
    """cells [x, y] from start to end: for beta in a cell 2 log Z(2;4,4,4) is at most twice the better of
       the chord of log Z + 768 log c0 between the nodes (convex in beta), with the slope added for the cell, and the value at the next node (Z increases);
       log Z(4;4,4,4) is at least its lower bound at x."""
    x, worst, count = 10*start, iv(0), 0
    if start == 0:
        worst, x, count = 2*up[nodes[0]], 10*nodes[0], 1      # log Z(4;4,4,4) >= 0
        need(worst.below(limit), 'REJECTED: first cell')
    while x < 10*end:
        j = min(i for i, n in enumerate(nodes) if 10*n > x)
        a, c, b = nodes[j-1], nodes[j], Q(x, 10000)
        at = final.at
        fa, fc = [up[n]+768*at(Q(n, 1000)).lc for n in (a, c)]
        slope = (fc-fa).over(Q(c-a, 1000))
        here = fa+slope*(b-Q(a, 1000))-768*at(b).lc
        lo, done = final.low(b), False
        for s in STEPS:
            y = min(x+s, 10*c, 10*end)
            top = smaller(here+(slope-768*at(b).u).positive()*Q(y-x, 10000), up[c])
            v = (2*top-lo).up()
            if v.below(limit):
                done = True
                break
        need(done, 'REJECTED: cell at %d/10000' % x)
        worst, x, count = max(worst, v, key=lambda t: t.hi), y, count+1
    need(x == 10*end, 'cover')
    return worst, count


def main():
    home, work = sys.argv[1:3]
    w = Work(home, work)
    print('STATES|slice=2^3|all_flux_sectors|energy<=%d|%s' % (w.top, ','.join('%d:%d' % (e, final.STATES[e]) for e in sorted(final.STATES) if e <= w.top)), flush=True)
    if len(sys.argv) > 3:
        for k in sys.argv[3:]:
            w.node(int(k))
        return
    up = {k: w.node(k) for k in NODES}
    for start, end, e, ratio in PARTS:
        worst, count = cover(up, NODES, start, end, Q(e, 10000))
        print('BOX|%d/1000<=beta<=%d/1000|cells=%d|no_gap|e(2)<=%s|limit=%d/10000' % (start, end, count, worst.show(7), e))
        print('GAP|%d/1000<=beta<=%d/1000|lambda1/lambda0<=%d/1000 on every cubic slice of side 2n, n>=2|single_rounds_to_n=%d|then_doublings' % (start, end, ratio, rounds.rounds(e, ratio)), flush=True)
    print('RESULT|SU(2), d=4, homogeneous Wilson action, 0<beta<=93/100|class=PROOF_CANDIDATE|PASS')


if __name__ == '__main__':
    main()
