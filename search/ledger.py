#!/usr/bin/env python3
"""One chain over all results.  Line = number, first 64 hex digits of SHA-256(previous hash + text), source, text.
usage: ledger.py add FILE [FILE ...]   appends the lines of the files that are not in the ledger yet      ledger.py check   verifies the whole chain"""
import hashlib
import sys
from pathlib import Path
HOME = Path(__file__).resolve().parent
BOOK = HOME/'LEDGER.txt'


def read():
    return [x.split('|', 3) for x in BOOK.read_text().splitlines()] if BOOK.exists() else []


def link(prev, src, text):
    return hashlib.sha256((prev+'|'+src+'|'+text).encode()).hexdigest()


def check(rows):
    prev = '0'*64
    for i, (n, h, src, text) in enumerate(rows, 1):
        if int(n) != i or h != link(prev, src, text):
            raise SystemExit('BROKEN at line %d' % i)
        prev = h
    return prev


if __name__ == '__main__':
    rows = read()
    last = check(rows)
    if sys.argv[1] == 'add':
        have = {(r[2], r[3]) for r in rows}
        with BOOK.open('a') as out:
            for f in sys.argv[2:]:
                src = str(Path(f).resolve().relative_to(HOME))
                for text in Path(f).read_text().splitlines():
                    if text.strip() and (src, text) not in have:
                        last = link(last, src, text)
                        rows.append((len(rows)+1, last, src, text))
                        out.write('%d|%s|%s|%s\n' % rows[-1])
    print('LEDGER OK|lines=%d|global_hash=%s' % (len(rows), last))
