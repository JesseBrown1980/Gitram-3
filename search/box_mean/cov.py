"""Replay the draft 0.93 to 0.95 cover from the rounded upper bounds, in integers."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / 'programs'))
import cover
import rounds
from rat import Q, iv


def main():
    up = {}
    for line in (HERE / 'nodes_930_950.txt').read_text(encoding='utf-8').splitlines():
        if not line.startswith('NODE|'):
            continue
        k = int(line.split('beta=')[1].split('/')[0])
        value = line.split('log_Z(2;4,4,4)<=')[1].split('|')[0]
        whole, decimal = value.split('.')
        if k in up or whole != '0' or len(decimal) != 7 or not decimal.isdigit():
            raise ValueError('invalid or duplicate upper bound')
        up[k] = iv(Q(int(decimal), 10**7))
    nodes = tuple(sorted(up))
    if nodes != (930, 935, 940, 945, 950):
        raise ValueError('wrong coupling list')
    worst, count = cover.cover(up, nodes, 930, 950, Q(425, 10000))
    last = rounds.rounds(425, 950)
    print('DRAFT|beta=930..950/1000|cells=%d|e(2)<=%s|limit=0.0425|single_rounds_to_n=%d'
          % (count, worst.show(7), last))
    if '--finer' in sys.argv or '--explore' in sys.argv:
        for limit in (412, 418):
            try:
                w, cells = cover.cover(up, nodes, 930, 950, Q(limit, 10000))
                print('limit', limit, 'cells', cells, 'worst', w.show(6))
            except ValueError as error:
                print('limit', limit, error)
    if '--explore' in sys.argv:
        for e, r in ((440, 980), (445, 990), (446, 995), (450, 998)):
            try:
                print(e, r, rounds.rounds(e, r))
            except ValueError as error:
                print(e, r, error)


if __name__ == '__main__':
    main()
