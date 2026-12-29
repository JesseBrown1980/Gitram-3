#!/usr/bin/env python3
"""A small world run by the GAC ladder on one real computer.  Integers only, nothing outside the Python library.

  python gac.py go            make the world if it is not there, and run it to the end
  python gac.py new  WORLD    first slice, all rooms made on the disk, no light
  python gac.py run  WORLD --light N [--cpu K]     N more frames; with no light nothing moves
  python gac.py heal WORLD    rebuild lost or damaged frames from the shadow banks
  python gac.py status WORLD
  python gac.py lock          (you) make your lock from a passphrase; give the printed text to  new WORLD --lock TEXT
  python gac.py sign WORLD    (you) approve the finished world; no other command can do this"""
import argparse
import ast
import getpass
import hashlib
import importlib.util
import multiprocessing
import os
import sys
from pathlib import Path

sys.dont_write_bytecode = True
HOME = Path(__file__).resolve().parent
VERBS, FRAMES, ROOMS, DEEPER, ALIKE = ('series', 'fraction', 'walk'), 243, 27, 9, 40
SLOTS = ('D1', 'D2', 'D3', 'D11', 'D16', 'D28', 'D29')     # who, function, target, kind of proof, PID, came from, version
WHY = {1: 'an empty slot in a tuple', 2: 'a PID that was used before', 3: 'two checkers share a function, or a function was changed',
       4: 'an answer that does not belong to the question', 5: 'a verdict that does not follow from the answers', 6: 'a broken chain'}


class Stop(Exception):
    """gate number, detail"""


# ---- small tools
def sha(x):
    return hashlib.sha256(x if isinstance(x, bytes) else x.encode()).hexdigest()


def row(kind, **kv):
    return '|'.join([kind]+['%s=%s' % x for x in kv.items()]+['json=0'])


def read(line):
    kind, *rest = line.split('|')
    return kind, dict(x.split('=', 1) for x in rest)


def put(path, data):
    """whole file or no file, also when the power goes off"""
    tmp = path.with_name(path.name+'.tmp')
    with open(tmp, 'wb') as h:
        h.write(data)
        h.flush()
        os.fsync(h.fileno())
    os.replace(tmp, path)


def source(verb, folder):
    return (Path(folder)/(verb+'.py')).read_bytes().replace(b'\r\n', b'\n')


def version(verb, folder):
    return sha(source(verb, folder))[:16]


def pieces(verb, folder):
    """every piece of the program (7 parts or more) without names, comments and spacing"""
    found = set()

    def walk(x):
        if isinstance(x, list):
            kids = [walk(y) for y in x]
        elif isinstance(x, ast.AST):
            kids = [walk(v) for f, v in ast.iter_fields(x) if v is not None and v != [] and f not in ('id', 'arg', 'name', 'ctx', 'kind', 'type_comment')]
        else:
            return repr(x), 1
        size = 1+sum(k[1] for k in kids)
        text = '(%s %s)' % (type(x).__name__, ' '.join(k[0] for k in kids))
        if size >= 7 and isinstance(x, ast.AST):
            found.add(sha(text)[:16])
        return text, size
    walk(ast.parse(source(verb, folder)))
    return found


def alike(folder):
    """the largest share of common pieces between two of the methods, in percent of the smaller one"""
    p = [pieces(v, folder) for v in VERBS]
    return max(100*len(p[i] & p[j])//max(1, min(len(p[i]), len(p[j]))) for i, j in ((0, 1), (0, 2), (1, 2)))


# ---- the questions.  A question is a colour: red = coupling in hundredths, green = label, blue = number of digits
def question(frame, room):
    return frame, 1+room % 9, 30+15*(room//9)


def colour(q):
    return '#%02X%02X%02X' % q


# ---- agents.  They only see the tuples in their room, and they measure the version of the function that they really load
LOADED = {}


def load(verb, folder):
    if (verb, folder) not in LOADED:
        ver = version(verb, folder)
        spec = importlib.util.spec_from_loader(verb, None)
        mod = importlib.util.module_from_spec(spec)
        exec(compile(source(verb, folder), verb, 'exec'), mod.__dict__)
        LOADED[verb, folder] = mod.answer, ver
    return LOADED[verb, folder]


def work(job):
    room, folder = Path(job[0]), job[1]
    out = []
    for line in (room/'in.hbp').read_bytes().decode().splitlines():
        t = read(line)[1]
        at = t['D3']
        fn, ver = load(t['D2'], folder)
        try:
            x = fn(int(at[1:3], 16), 100, int(at[3:5], 16), int(at[5:7], 16)+int(t['more']))
        except Exception as e:                               # an agent that breaks gives no answer
            x = 'NONE:'+type(e).__name__
        out.append(row('ANSWER', **{**{k: t[k] for k in SLOTS}, 'D29': ver, 'more': t['more'], 'x': x}))
    put(room/'out.hbp', ('\n'.join(out)+'\n').encode())
    return room.name


# ---- the ladder
def council(xs):
    """L3: three different methods, all three must give the same number"""
    good = [x for x in xs if not str(x).startswith('NONE')]
    return 'INSUFFICIENT-QUORUM' if len(good) < 3 else 'CONVERGED' if len(set(good)) == 1 else 'DIVERGENT'


def supervise(x, deep):
    """L5: the same question to more digits, by one method in turn; the first digits must be the council's number"""
    return not str(deep).startswith('NONE') and int(deep)//10**DEEPER == int(x)


class World:
    def __init__(self, folder):
        self.dir = Path(folder)
        rows = [read(x) for x in (self.dir/'GENESIS.hbp').read_bytes().decode().splitlines()]
        self.genesis = rows[0][1]
        self.ver = {t['D2']: t['D29'] for kind, t in rows if kind == 'METHOD'}
        self.code = self.genesis['methods'] if self.genesis['methods'] != 'here' else str(HOME/'methods')
        self.zero = sha((self.dir/'GENESIS.hbp').read_bytes())
        self.done, self.head, self.pid = 0, self.zero, 1
        while self.file(self.done+1).exists():
            self.done += 1
        if self.done:
            body = self.file(self.done).read_bytes().decode().splitlines()
            self.head, self.pid = read(body[-1])[1]['hash'], int(read(body[0])[1]['next_pid'])

    def file(self, n):
        return self.dir/'frames'/('F%03d.hbp' % n)

    def methods(self):                                       # gate 3, looked at again before every frame
        now = [version(v, self.code) for v in VERBS]
        if now != [self.ver[v] for v in VERBS] or len(set(now)) < 3 or alike(self.code) > ALIKE:
            raise Stop(3, ' '.join(v for v, w in zip(VERBS, now) if w != self.ver[v]) or 'copies')

    def ask(self, frame, wanted, pool, more=0):
        """L1 writes tuples into the rooms, the agents answer, gates 1, 2 and 4 look at what comes back"""
        sent, jobs = {}, []
        for room, verbs in wanted.items():
            at, lines = colour(question(frame, room)), []
            for v in verbs:
                t = {'D1': 'supervisor' if more else 'agent', 'D2': v, 'D3': at, 'D11': 'code', 'D28': 'F%03d' % (frame-1), 'D29': self.ver[v],
                     'D16': 'PID-%s-R%02d-N%07d' % (self.ver[v][:8], room, self.pid)}
                self.pid += 1
                if not all(t.get(s) for s in SLOTS):
                    raise Stop(1, at)
                if t['D16'] in sent:
                    raise Stop(2, t['D16'])
                sent[t['D16']] = room, t
                lines.append(row('ASK', **{**t, 'more': more}))
            folder = self.dir/'rooms'/('R%02d' % room)
            put(folder/'in.hbp', ('\n'.join(lines)+'\n').encode())
            jobs.append((str(folder), self.code))
        list(pool.imap_unordered(work, jobs))
        back = {r: {} for r in wanted}
        for room in wanted:
            for line in (self.dir/'rooms'/('R%02d' % room)/'out.hbp').read_bytes().decode().splitlines():
                t = read(line)[1]
                r, s = sent.pop(t['D16'], (None, None))
                if r != room or any(t[k] != s[k] for k in SLOTS) or int(t['more']) != more:
                    raise Stop(4, t['D16'])
                back[room][t['D2']] = t['D16'], t['x']
        if sent:
            raise Stop(4, 'no answer from '+sorted(sent)[0])
        return back

    def frame(self, pool):
        n, first = self.done+1, self.pid
        if n > 1:
            body = self.file(self.done).read_bytes()
            if seal(body)[1] != self.head:
                raise Stop(6, 'F%03d' % self.done)
        self.methods()
        tries = [self.ask(n, {r: VERBS for r in range(ROOMS)}, pool)]
        again = [r for r in range(ROOMS) if council([a[1] for a in tries[0][r].values()]) != 'CONVERGED']
        if again:                                            # small errors heal: new agents, new PIDs, one more time; the first try is kept
            tries.append(self.ask(n, {r: VERBS for r in again}, pool))
        last = {r: tries[-1].get(r) or tries[0][r] for r in range(ROOMS)}
        num = {r: [last[r][v][1] for v in VERBS] for r in range(ROOMS)}
        deep = [self.ask(n, {r: [VERBS[(n+r) % 3]] for r in range(ROOMS)}, pool, DEEPER)]
        slip = [r for r in range(ROOMS) if council(num[r]) == 'CONVERGED' and not supervise(num[r][0], *[x for _, x in deep[0][r].values()])]
        if slip:                                             # a supervisor can slip too: an other method looks once more
            deep.append(self.ask(n, {r: [VERBS[(n+r+1) % 3]] for r in slip}, pool, DEEPER))
        watch, start = {}, int(self.head[:8], 16)            # L4: which three supervisors are watched is not known before the last frame is sealed
        for i in range(3):
            r = 9*i+(start >> 8*i) % 9
            if council(num[r]) == 'CONVERGED':
                v = [v for d in deep for v in d.get(r, {})][-1]
                watch[r] = VERBS[(VERBS.index(v)+1) % 3]
        over = [self.ask(n, {r: [v] for r, v in watch.items()}, pool, DEEPER)] if watch else [{}]
        light = {r: [x for d in deep for _, x in d.get(r, {}).values()][-1] for r in watch}
        off = [r for r in watch if over[0][r][watch[r]][1] != light[r]]
        if off:                                              # the watcher may be the one who slipped: it is asked once more
            over.append(self.ask(n, {r: [watch[r]] for r in off}, pool, DEEPER))
        cells, held = [], 0
        for r in range(ROOMS):
            at, xs = colour(question(n, r)), num[r]
            verdict, odd = council(xs), 'NONE'
            looks, above = [[(v, *t) for d in ds for v, t in d.get(r, {}).items()] for ds in (deep, over)]
            if verdict != 'CONVERGED':                       # two against one names the odd one, but two are not enough to agree
                odd = next((VERBS[i] for i in range(3) if xs[i-1] == xs[i-2] != xs[i]), 'unknown')
            elif not supervise(xs[0], looks[-1][2]):
                verdict, odd = 'DIVERGENT', 'supervisor'
            elif r in watch and above[-1][2] != looks[-1][2]:
                verdict, odd = 'DIVERGENT', 'supervisor'
            ok = verdict == 'CONVERGED'
            held += not ok
            cells.append(row('CELL', D3=at, room='R%02d' % r, verdict=verdict, state='AGREED' if ok else 'HELD', x=xs[0] if ok else 'NONE',
                             council=','.join('C%d' % (3*i+r % 3+1) for i in range(3)), healed=int(ok and (r in again or r in slip or r in off)), odd=odd))
            for i, t in enumerate(tries):
                for v in VERBS if r in t else ():
                    cells.append(row('AGENT', D1='agent', D2=v, D3=at, D11='code', D16=t[r][v][0], D28='F%03d' % (n-1), D29=self.ver[v],
                                     kept='SHADOW' if i < len(tries)-1 and r in again else 'LIGHT', answer='SAME' if ok and t[r][v][1] == xs[0] else t[r][v][1]))
            seat = (27*(n-1)+r) % 63
            for i, (v, who, x) in enumerate(looks):
                cells.append(row('SUPERVISOR', D1='S%02d' % (seat+1), over='SS%02d' % (seat % 24+1), D2=v, D3=at, D16=who, D29=self.ver[v],
                                 kept='LIGHT' if i == len(looks)-1 else 'SHADOW', deeper=x))
            for i, (v, who, x) in enumerate(above):
                cells.append(row('OVER', D1='SS%02d' % (seat % 24+1), D2=v, D3=at, D16=who, D29=self.ver[v],
                                 kept='LIGHT' if i == len(above)-1 else 'SHADOW', deeper=x))
        head = row('FRAME', n='%03d' % n, coupling='%d/100' % n, prev=self.head, first_pid=first, next_pid=self.pid, light=1)
        gates = row('GAC', seats=6, tuple=1, pid=1, method=1, echo=1, quorum=1, chain=1)
        egg = row('CHIEF', agreed=ROOMS-held, held=held, egg='WHOLE' if not held else 'OPEN')
        body = '\n'.join([head]+cells+[gates, egg])+'\n'
        gate5(body)
        body = (body+row('SEAL', hash=sha(body))+'\n').encode()
        for name, part in zip(('warm', 'cool', 'band'), split(body)):
            put(self.dir/'banks'/name/('F%03d.bin' % n), part)
        put(self.file(n), body)                              # this is the moment at which the frame exists
        self.done, self.head = n, seal(body)[1]
        return held


def gate5(body):
    """read the finished frame like a stranger and judge every cell again"""
    rows, cell, xs = [read(x) for x in body.splitlines()], None, {}
    over = {t['D3']: t['deeper'] for kind, t in rows if kind == 'OVER' and t['kept'] == 'LIGHT'}
    for kind, t in rows:
        if kind == 'CELL':
            cell, xs = t, {}
        elif kind == 'AGENT' and t['kept'] == 'LIGHT':
            xs[t['D2']] = cell['x'] if t['answer'] == 'SAME' else t['answer']
        elif kind == 'SUPERVISOR' and t['kept'] == 'LIGHT':
            good = len(xs) == 3 and council(list(xs.values())) == 'CONVERGED' and supervise(list(xs.values())[0], t['deeper'])
            good = good and over.get(t['D3'], t['deeper']) == t['deeper']
            if good != (cell['state'] == 'AGREED'):
                raise Stop(5, cell['D3'])


def seal(body):
    """previous hash, own hash; stops if the text does not give its own hash"""
    text, last = body.decode().rsplit('\n', 2)[:2]
    own = read(last)[1]['hash']
    if sha(text+'\n') != own:
        raise Stop(6, text[:12])
    return read(text.split('\n', 1)[0])[1]['prev'], own


# ---- three banks: two halves and their sum.  Any two give the third, one alone gives nothing back
def split(b):
    b = len(b).to_bytes(4, 'big')+b
    b += bytes(len(b) % 2)
    m = len(b)//2
    return b[:m], b[m:], bytes(x ^ y for x, y in zip(b[:m], b[m:]))


def join(warm, cool, band):
    if warm is None:
        warm = bytes(x ^ y for x, y in zip(cool, band))
    if cool is None:
        cool = bytes(x ^ y for x, y in zip(warm, band))
    b = warm+cool
    return b[4:4+int.from_bytes(b[:4], 'big')]


def heal(folder):
    folder, fixed = Path(folder), 0
    last = max([int(p.stem[1:]) for p in folder.glob('banks/*/F*.bin')]+[0])
    prev = sha((folder/'GENESIS.hbp').read_bytes())
    for n in range(1, last+1):
        path, parts = folder/'frames'/('F%03d.hbp' % n), {b: folder/'banks'/b/('F%03d.bin' % n) for b in ('warm', 'cool', 'band')}

        def good(body):
            try:
                return body and seal(body)[0] == prev and body
            except (Stop, KeyError, ValueError, IndexError):
                return None
        bank = {b: p.read_bytes() if p.exists() else None for b, p in parts.items()}
        body = good(path.read_bytes()) if path.exists() else None
        for skip in ('band', 'warm', 'cool'):
            two = {b: None if b == skip else x for b, x in bank.items()}
            if not body and sum(x is not None for x in two.values()) == 2:
                body = good(join(**two))
        if not body:
            if n == last and not path.exists():
                break                                        # the power went off before this frame existed
            raise Stop(6, 'F%03d cannot be rebuilt' % n)
        for p, data in [(path, body)]+[(parts[b], x) for b, x in zip(('warm', 'cool', 'band'), split(body))]:
            if not p.exists() or p.read_bytes() != data:
                put(p, data)
                fixed += 1
        prev = seal(body)[1]
    return fixed


# ---- the human.  A signature made of hashes only, usable once per lock; it is tied to the exact world hash
def keys(phrase, salt, k):
    root = hashlib.pbkdf2_hmac('sha256', phrase.encode(), (salt+'|%d' % k).encode(), 300000)
    secret = [[hashlib.sha256(root+bytes([i, b])).digest() for b in (0, 1)] for i in range(256)]
    return secret, sha(b''.join(hashlib.sha256(s).digest() for pair in secret for s in pair))


def signed(folder, head, lock):
    """number of valid signatures under this exact head"""
    n, count = 0, 0
    while (Path(folder)/'human'/('SIGN-%03d.hbp' % (n+1))).exists():
        n += 1
        t = read((Path(folder)/'human'/('SIGN-%03d.hbp' % n)).read_bytes().decode().strip())[1]
        bits = int(sha(t['world']+'|'+t['next_lock']), 16)
        try:
            show, other = bytes.fromhex(t['show']), bytes.fromhex(t['other'])
        except ValueError:
            return 0
        full = b''
        for i in range(256):
            a, b = hashlib.sha256(show[32*i:32*i+32]).digest(), other[32*i:32*i+32]
            full += b+a if bits >> i & 1 else a+b
        if len(show) != 8192 or len(other) != 8192 or sha(full) != lock:
            return 0
        lock, count = t['next_lock'], count+(t['world'] == head)
    return count


def sign(folder, phrase):
    w = World(folder)
    lock, salt = w.genesis['lock'], w.genesis['salt']
    k = len(list((w.dir/'human').glob('SIGN-*.hbp')))
    secret, public = keys(phrase, salt, k)
    now = read((w.dir/'human'/('SIGN-%03d.hbp' % k)).read_bytes().decode().strip())[1]['next_lock'] if k else lock
    if public != now:
        raise SystemExit('That passphrase does not fit your lock.  Nothing was signed.')
    after = keys(phrase, salt, k+1)[1]
    bits = int(sha(w.head+'|'+after), 16)
    show = b''.join(secret[i][bits >> i & 1] for i in range(256))
    other = b''.join(hashlib.sha256(secret[i][1-(bits >> i & 1)]).digest() for i in range(256))
    put(w.dir/'human'/('SIGN-%03d.hbp' % (k+1)), (row('SIGN', level='L0', world=w.head, next_lock=after, show=show.hex(), other=other.hex())+'\n').encode())


# ---- commands
def new(folder, lock='NONE', methods='here'):
    folder = Path(folder)
    if folder.exists():
        raise SystemExit('%s is already there.  A world is never overwritten.' % folder)
    code = str(HOME/'methods') if methods == 'here' else methods
    if len({version(v, code) for v in VERBS}) < 3 or alike(code) > ALIKE:
        raise Stop(3, 'copies')
    for d in ['frames', 'human']+['banks/'+b for b in ('warm', 'cool', 'band')]+['rooms/R%02d' % r for r in range(ROOMS)]:
        (folder/d).mkdir(parents=True)
    salt, key = lock.split('.') if '.' in lock else ('NONE', 'NONE')
    rows = [row('GENESIS', frames=FRAMES, rooms=ROOMS, question='strength_of_label_n_at_coupling_b', methods=methods, alike=alike(code), salt=salt, lock=key)]
    rows += [row('METHOD', D2=v, D29=version(v, code)) for v in VERBS]
    put(folder/'GENESIS.hbp', ('\n'.join(rows)+'\n').encode())


def run(folder, light, cpu=None, say=print):
    w, held = World(folder), 0
    todo = min(light, FRAMES-w.done)
    if todo > 0:
        heal(folder)
        w = World(folder)
        with multiprocessing.get_context('spawn').Pool(cpu or os.cpu_count()) as pool:
            for i in range(min(light, FRAMES-w.done)):
                held += w.frame(pool)
                if say and (w.done % 27 == 0 or i == todo-1):
                    say('frame %d of %d   held %d   %s' % (w.done, FRAMES, held, w.head[:16]), flush=True)
    return w


def status(folder):
    w = World(folder)
    held = sum(b'|state=HELD|' in x for n in range(1, w.done+1) for x in w.file(n).read_bytes().splitlines())
    word = 'RUNNING' if w.done < FRAMES else 'HELD, %d questions open' % held if held else 'WAITING FOR THE HUMAN'
    if w.done == FRAMES and not held and signed(folder, w.head, w.genesis['lock']):
        word = 'APPROVED BY THE HUMAN'
    return row('WORLD', frames=w.done, agents=81*w.done, held=held, pids=w.pid-1, hash=w.head, state=word)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('do', choices=['go', 'new', 'run', 'heal', 'status', 'lock', 'sign'])
    p.add_argument('world', nargs='?', default='world')
    p.add_argument('--light', type=int, default=0)
    p.add_argument('--cpu', type=int)
    p.add_argument('--lock', default='NONE')
    p.add_argument('--methods', default='here')
    a = p.parse_args()
    if a.do == 'lock':
        phrase = getpass.getpass('Your passphrase (long, and only yours): ')
        if len(phrase) < 12 or phrase != getpass.getpass('Again: '):
            raise SystemExit('Too short, or not the same twice.')
        salt = os.urandom(8).hex()
        print(salt+'.'+keys(phrase, salt, 0)[1])
        return
    if a.do == 'new' or (a.do == 'go' and not Path(a.world).exists()):
        new(a.world, a.lock, a.methods)
    if a.do in ('go', 'run'):
        run(a.world, FRAMES if a.do == 'go' else a.light, a.cpu)
    if a.do == 'heal':
        print('files put back:', heal(a.world))
    if a.do == 'sign':
        sign(a.world, getpass.getpass('Your passphrase: '))
    print(status(a.world))


if __name__ == '__main__':
    try:
        main()
    except Stop as e:
        print(row('STOPPED', gate=e.args[0], why=WHY[e.args[0]], detail=e.args[1]))
        sys.exit(3)
