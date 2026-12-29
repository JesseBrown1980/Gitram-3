#!/usr/bin/env python3
"""Real attacks on real worlds: changed programs, changed files, a killed process, a forged signature.  Nothing here is a label; every line is an
experiment that is carried out now.  usage: attacks.py [frames]"""
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

HOME = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
sys.path.insert(0, str(HOME))
import gac  # noqa: E402

N = int(sys.argv[1]) if len(sys.argv) > 1 else 30
TMP = Path(tempfile.mkdtemp(prefix='gac-'))
BAD = []


def call(prog, *a, **k):
    r = subprocess.run([sys.executable, '-B', str(HOME/prog), *map(str, a)], capture_output=True, text=True, **k)
    return r.stdout.strip().splitlines()


def world(name, methods='here', frames=N, cpu=2):
    w = TMP/name
    out = call('gac.py', 'new', w, '--methods', methods)
    return w, call('gac.py', 'run', w, '--light', frames, '--cpu', cpu)[-1] if 'STOPPED' not in out[-1] else out[-1]


def get(line, key):
    return re.search(r'\|%s=([^|]*)' % key, line)[1]


def tell(what, ok, saw):
    print('%-5s %-68s %s' % ('OK' if ok else 'BAD', what, saw), flush=True)
    if not ok:
        BAD.append(what)


def files(w):
    return gac.sha(b''.join(p.relative_to(w).as_posix().encode()+p.read_bytes() for p in sorted(w.rglob('*')) if p.is_file()))


def program(name, **change):
    """a copy of the three methods with one or more changed: {verb: (old text, new text) or whole text}"""
    d = TMP/('methods-'+name)
    shutil.copytree(HOME/'methods', d, ignore=shutil.ignore_patterns('__pycache__'))
    for v, c in change.items():
        s = (d/(v+'.py')).read_text()
        if isinstance(c, tuple):
            assert c[0] in s
            s = s.replace(*c)
        else:
            s = c
        (d/(v+'.py')).write_bytes(s.encode())
    return str(d)


def reseal(w, first, edit):
    """a thief with full access: edit frame `first`, then make every later hash fit again, also in the banks"""
    prev, n = None, first
    while (w/'frames'/('F%03d.hbp' % n)).exists():
        p = w/'frames'/('F%03d.hbp' % n)
        s = p.read_bytes().decode()
        s = s[:s.rindex('SEAL|')]
        if prev:
            s = re.sub(r'\|prev=[0-9a-f]{64}', '|prev='+prev, s, count=1)
        s = edit(s) if n == first else s
        prev = gac.sha(s)
        b = (s+gac.row('SEAL', hash=prev)+'\n').encode()
        p.write_bytes(b)
        for bank, part in zip(('warm', 'cool', 'band'), gac.split(b)):
            (w/'banks'/bank/p.with_suffix('.bin').name).write_bytes(part)
        n += 1


def outside(w):
    return call('check.py', w)


def main():
    one, s1 = world('one', cpu=1)
    good = get(s1, 'hash')
    tell('honest world, one processor', outside(one)[0].endswith('verdict=PASS|json=0'), good[:16])
    three, s3 = world('three', cpu=3)
    tell('three processors give the same world', get(s3, 'hash') == good and files(one/'frames') == files(three/'frames'), get(s3, 'hash')[:16])
    before = files(one)
    call('gac.py', 'run', one, '--light', 0)
    tell('no light: nothing in the world moves', files(one) == before, 'every file the same')

    w = TMP/'killed'
    call('gac.py', 'new', w)
    kills = 0
    while gac.World(w).done < N:
        p = subprocess.Popen([sys.executable, '-B', str(HOME/'gac.py'), 'run', str(w), '--light', str(N-gac.World(w).done), '--cpu', '2'],
                             stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, start_new_session=True)
        if kills < 5:
            start = gac.World(w).done
            while p.poll() is None and gac.World(w).done < start+2:
                time.sleep(0.02)
            if os.name == 'posix':
                os.killpg(p.pid, 9)
            else:
                subprocess.run(['taskkill', '/F', '/T', '/PID', str(p.pid)], capture_output=True)
            kills += 1
        p.wait()
        time.sleep(0.3)
    tell('killed in the middle five times, then started again', gac.World(w).head == good and kills == 5, 'same hash')

    _, s = world('copy', program('copy', walk='"""my own idea"""\n'+(HOME/'methods/series.py').read_text().replace('bessel', 'stairs').replace('bits', 'steps')
                                 .replace('slo', 'left').replace('"""Strength', '"""Something')))
    tell('one method is a renamed copy of an other', 'STOPPED|gate=3' in s, s[:60])

    m = program('swap')
    w, _ = world('swap', m, frames=5)
    p = Path(m)/'walk.py'
    p.write_bytes(p.read_bytes()+b'\n# a small change\n')
    s = call('gac.py', 'run', w, '--light', 5)[-1]
    tell('a method is changed while the world runs', 'STOPPED|gate=3' in s and gac.World(w).done == 5, s[:60])

    w, s = world('liar', program('liar', fraction=('            return a\n', '            return a+(n == 7 and p % 5 == 0)\n')))
    f = (w/'frames').glob('F*.hbp')
    odd = [get(x, 'odd') for p in f for x in p.read_text().splitlines() if '|state=HELD|' in x]
    tell('one method lies about label 7 at every fifth coupling', len(odd) == 3*(N//5) and set(odd) == {'fraction'},
         '%d questions held, all blamed on "%s"' % (len(odd), ' '.join(sorted(set(odd)))))

    once = 'import os\nMARK = %r\n' % str(TMP/'mark')
    m = program('slip', series=('    while True:\n        (alo', '    if (p*n+digits) % 11 == 0:\n        try:\n            os.close(os.open(MARK+"-%d-%d-%d" % (p, n, digits), os.O_CREAT | os.O_EXCL))\n'
                                '            return 1\n        except FileExistsError:\n            pass\n    while True:\n        (alo'))
    p = Path(m)/'series.py'
    p.write_bytes((once+p.read_text()).encode())
    w, s = world('slip', m)
    o = outside(w)[0]
    tell('small slips that happen once', get(s, 'held') == '0' and int(get(o, 'healed')) > 0 and o.endswith('PASS|json=0'),
         '%s questions healed, the first tries are kept as shadows' % get(o, 'healed'))

    w, _ = world('dead', program('dead', walk=('    ways, zero', '    if n == 4:\n        raise ValueError\n    ways, zero')))
    n = sum('|verdict=INSUFFICIENT-QUORUM|state=HELD|' in x for p in (w/'frames').glob('F*') for x in p.read_text().splitlines())
    tell('one method breaks at label 4', n == 3*N, '%d questions held: two are not enough' % n)

    def lazy(v):
        return '    if n == 0:\n', '    if digits % 15:\n        return answer(p, q, n, digits-9)*10**9\n    if n == 0:\n'
    w, _ = world('lazy', program('lazy', series=lazy(0)))
    odd = [get(x, 'odd') for p in (w/'frames').glob('F*.hbp') for x in p.read_text().splitlines() if '|state=HELD|' in x]
    tell('a supervisor does no work and adds nine zeros', len(odd) > 0 and set(odd) == {'supervisor'}, '%d times seen by the seat above it' % len(odd))
    w, s = world('lazy3', program('lazy3', series=lazy(0), fraction=lazy(0), walk=lazy(0)))
    o = outside(w)
    tell('all supervisors and the seats above them are lazy together', get(s, 'held') == '0' and 'verdict=FAIL' in o[0], 'inside: NOT SEEN.  outside reader: '+o[1][6:60])

    same = ('    if n == 0:\n', '    p += 1\n    if n == 0:\n')
    w, s = world('shared', program('shared', series=same, fraction=same, walk=same))
    o = outside(w)
    tell('all three methods share one wrong idea (coupling off by 1/100)', get(s, 'held') == '0' and 'verdict=FAIL' in o[0],
         'inside: %s held, NOT SEEN.  outside reader: %s' % (get(s, 'held'), o[1][6:52] if len(o) > 1 else 'NOT SEEN'))

    w = TMP/'digit'
    shutil.copytree(one, w)
    p = w/'frames'/'F007.hbp'
    s = p.read_text()
    i = s.index('|x=')+5
    p.write_bytes((s[:i]+str((int(s[i])+1) % 10)+s[i+1:]).encode())
    o = outside(w)
    fixed = gac.heal(w)
    tell('one digit of an old frame is changed', 'chain at F007' in o[1] and fixed == 1 and files(w/'frames') == files(one/'frames'), 'seen, and rebuilt from the banks')

    for lost, name in ((('frames', 'banks/warm'), 'warm'), (('frames', 'banks/cool'), 'cool'), (('frames', 'banks/band'), 'band')):
        w = TMP/('lost-'+name)
        shutil.copytree(one, w)
        for d in lost:
            for p in (w/d).iterdir():
                p.unlink()
        gac.heal(w)
        tell('all frames and the %s bank are lost' % name, files(w) == files(one), 'rebuilt from the other two')
    w = TMP/'lost-two'
    shutil.copytree(one, w)
    for d in ('frames', 'banks/warm', 'banks/cool'):
        for p in (w/d).iterdir():
            p.unlink()
    try:
        gac.heal(w)
        saw = 'rebuilt?'
    except gac.Stop as e:
        saw = 'stopped at %s' % e.args[1]
    except TypeError:
        saw = 'CRASHED'
    tell('all frames and two banks are lost', 'stopped' in saw or not (w/'frames'/'F001.hbp').exists(), saw+' (one bank alone cannot do it)')

    def edit(s):
        return re.sub(r'N(\d{7})(\|D28)', lambda m: 'N%07d%s' % (int(m[1])-1, m[2]), s, count=2)
    w = TMP/'clone'
    shutil.copytree(one, w)
    reseal(w, 9, edit)
    o = outside(w)
    tell('two agents get the same PID, all hashes made to fit again', 'PIDs at F009' in o[1], o[1][6:40])

    def wrong(s):
        i = s.index('|x=')+3
        j = s.index('|', i)
        x = str(int(s[i:j])+10**12)
        k = s.index('|deeper=')+8
        old = s[k:s.index('|', k)]
        return (s[:i]+x+s[j:]).replace('|deeper=%s|' % old, '|deeper=%d|' % (int(old)+10**21))
    w = TMP/'number'
    shutil.copytree(one, w)
    reseal(w, 9, wrong)
    o = outside(w)
    tell('an agreed number is changed, all hashes made to fit again', 'law of neighbours' in o[1], o[1][6:62])

    phrase = 'TEST passphrase, not a person'
    w = TMP/'signed'
    salt = '00'*8
    gac.new(w, salt+'.'+gac.keys(phrase, salt, 0)[1])
    call('gac.py', 'run', w, '--light', 2)
    (w/'human'/'SIGN-001.hbp').write_bytes((gac.row('SIGN', level='L0', world=gac.World(w).head, next_lock='1'*64, show='00'*8192, other='00'*8192)+'\n').encode())
    o = outside(w)[0]
    tell('a program signs in your place', 'human=FORGED' in o and gac.signed(w, gac.World(w).head, gac.World(w).genesis['lock']) == 0, 'refused')
    (w/'human'/'SIGN-001.hbp').unlink()
    gac.sign(w, phrase)
    o = outside(w)[0]
    tell('the right passphrase signs', 'human=SIGNED|' in o, 'accepted for this exact hash')
    call('gac.py', 'run', w, '--light', 1)
    o = outside(w)[0]
    tell('the world moves on after the signature', 'human=SIGNED FOR AN OTHER STATE' in o, 'the old signature no longer counts')
    print('ATTACKS|frames=%d|base_hash=%s|bad=%d|verdict=%s|json=0' % (N, good, len(BAD), 'PASS' if not BAD else 'FAIL'))
    shutil.rmtree(TMP, ignore_errors=True)
    sys.exit(1 if BAD else 0)


if __name__ == '__main__':
    main()
