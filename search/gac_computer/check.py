#!/usr/bin/env python3
"""The outside reader.  It shares no line with gac.py and runs none of the three methods.  Integers only.
It reads a finished or unfinished world and checks the chain, the PIDs, the verdicts, the shadow banks, your signature, and the numbers themselves by a law
that ties neighbouring labels together:  a(n-1) - a(n+1) = (2(n+1)/b) a(n),  a(0) = 1,  1/(20/b+1) < a(9)/a(8) < b/20.
usage: check.py WORLD"""
import hashlib
import sys
from pathlib import Path


def h(b):
    return hashlib.sha256(b).hexdigest()


def fields(line):
    p = line.split('|')
    d = {'': p[0]}
    for x in p[1:]:
        k, _, v = x.partition('=')
        d[k] = v
    return d


def main(world):
    world, faults = Path(world), []

    def need(ok, what):
        if not ok:
            faults.append(what)
        return ok
    start = (world/'GENESIS.hbp').read_bytes()
    gen = [fields(x) for x in start.decode().split('\n')[:-1]]
    version = {g['D2']: g['D29'] for g in gen if g[''] == 'METHOD'}
    need(len(version) == 3 == len(set(version.values())) == len([g for g in gen if g[''] == 'METHOD']), 'three different methods')
    prev, pid, n, agreed, held, healed, kept = h(start), 0, 0, 0, 0, 0, 0
    names = sorted(p.name for p in (world/'frames').glob('*.hbp'))
    for name in names:
        n += 1
        raw = (world/'frames'/name).read_bytes()
        cut = raw.rindex(b'SEAL|')
        rows = [fields(x) for x in raw[:cut].decode().split('\n')[:-1]]
        own = fields(raw[cut:].decode().strip())['hash']
        if not need(name == 'F%03d.hbp' % n and rows[0]['prev'] == prev and h(raw[:cut]) == own, 'chain at %s' % name):
            break
        prev, value, cell, seen = own, {}, None, set()
        pids = sorted(int(r['D16'].rsplit('N', 1)[1]) for r in rows if 'D16' in r)
        need(pids == list(range(pid+1, pid+1+len(pids))), 'PIDs at %s' % name)
        pid += len(pids)
        over = {r['D3']: r['deeper'] for r in rows if r[''] == 'OVER' and r['kept'] == 'LIGHT'}
        need(len(over) == 3 or any(r.get('state') == 'HELD' for r in rows), 'three watched supervisors in %s' % name)
        for r in rows:
            if r[''] == 'CELL':
                cell, light = r, {}
                red, label, digits = (int(r['D3'][i:i+2], 16) for i in (1, 3, 5))
                seen.add((red, label, digits))
                if r['state'] == 'AGREED':
                    agreed += 1
                    healed += r['healed'] == '1'
                    value[label, digits] = int(r['x'])
                else:
                    held += 1
            elif r[''] == 'AGENT':
                need(r['D3'] == cell['D3'] and r['D29'] == version[r['D2']], 'agent %s' % r['D16'])
                kept += r['kept'] == 'SHADOW'
                if r['kept'] == 'LIGHT':
                    light[r['D2']] = r['answer']
            elif r[''] in ('SUPERVISOR', 'OVER') and r['kept'] == 'SHADOW':
                kept += 1
            elif r[''] == 'SUPERVISOR':
                same = set(light) == set(version) and all(x in ('SAME', cell['x']) for x in light.values())
                more = r['deeper'].isdigit() and cell['x'].isdigit() and int(r['deeper'])//10**9 == int(cell['x'])
                more = more and over.get(r['D3'], r['deeper']) == r['deeper']
                need((same and more) == (cell['state'] == 'AGREED'), 'verdict at %s' % cell['D3'])
                if same and more:
                    value[label, digits+9] = int(r['deeper'])
        need(seen == {(n, a, b) for a in range(1, 10) for b in (30, 45, 60)}, 'questions of %s' % name)
        for d in (30, 45, 60, 39, 54, 69):
            a = {0: 10**d, **{k: value[k, d] for k in range(1, 10) if (k, d) in value}}
            for k in range(1, 9):
                if {k-1, k, k+1} <= set(a):
                    gap = n*(a[k-1]-a[k+1])-200*(k+1)*a[k]
                    need(-n < gap < n+200*(k+1), 'law of neighbours at coupling %d/100, label %d, %d digits' % (n, k, d))
            if {8, 9} <= set(a):
                need((a[9]+1)*(2000+n) > n*a[8] and 2000*a[9] < n*(a[8]+1), 'last label at coupling %d/100, %d digits' % (n, d))
        bank = [(world/'banks'/b/('F%03d.bin' % n)) for b in ('warm', 'cool', 'band')]
        if need(all(p.exists() for p in bank), 'banks of %s' % name):
            w, c, x = (p.read_bytes() for p in bank)
            both = w+c
            need(both[4:4+int.from_bytes(both[:4], 'big')] == raw and x == bytes(i ^ j for i, j in zip(w, c)), 'banks of %s' % name)
    # the human
    lock, signs, state = gen[0]['lock'], sorted((world/'human').glob('SIGN-*.hbp')), 'NOT SIGNED'
    for s in signs:
        f = fields(s.read_text().strip())
        want = bin(int(h((f['world']+'|'+f['next_lock']).encode()), 16))[2:].zfill(256)[::-1]
        a, b, whole = bytes.fromhex(f['show']), bytes.fromhex(f['other']), []
        for i, bit in enumerate(want):
            pair = [hashlib.sha256(a[i*32:i*32+32]).digest(), b[i*32:i*32+32]]
            whole += pair if bit == '0' else pair[::-1]
        if not need(h(b''.join(whole)) == lock, 'signature %s' % s.name):
            state = 'FORGED'
            break
        lock = f['next_lock']
        state = 'SIGNED' if f['world'] == prev else 'SIGNED FOR AN OTHER STATE'
    print('OUTSIDE|frames=%d|agreed=%d|held=%d|healed=%d|kept_mistakes=%d|pids=%d|hash=%s|human=%s|faults=%d|verdict=%s|json=0'
          % (n, agreed, held, healed, kept, pid, prev, state, len(faults), 'PASS' if not faults else 'FAIL'))
    for x in faults[:5]:
        print('FAULT|%s|json=0' % x)
    return not faults


if __name__ == '__main__':
    sys.exit(0 if main(sys.argv[1]) else 1)
