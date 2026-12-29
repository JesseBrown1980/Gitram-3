#!/usr/bin/env python3
"""Rebuild the hashes of the eight minute-stones of asolaria-stone-to-moss and test their own rules.  usage: check_stones.py STONES_FOLDER"""
import hashlib
import sys
from pathlib import Path


def fields(r):
    return dict(x.split('=', 1) for x in r.decode(errors='replace').split('|')[1:] if '=' in x)


prev, eggs, grown = '0'*16, set(), set()
for m in range(1, 9):
    rows = (Path(sys.argv[1])/('stone-min-%02d.hbp' % m)).read_bytes().split(b'\n')[:-1]
    foot, body = fields(rows[-1])['stone_hash'], b'\n'.join(rows[:-1])
    egg, grew = [{r for r in rows if r.startswith(k)} for k in (b'EGG|', b'GREW|')]
    ok = foot in (hashlib.sha256(body).hexdigest(), hashlib.sha256(body+b'\n').hexdigest()) and fields(rows[0])['prev_stone'] == prev
    print('STONE|minute=%d|hash_and_chain=%s|eggs=%d|grown=%d|keeps_all_older=%s' % (m, 'OK' if ok else 'BROKEN', len(egg), len(grew), eggs <= egg and grown <= grew))
    prev, eggs, grown = foot[:16], egg, grew
g = [fields(r) for r in grown]
print('SEEDS|grown=%d|own_seed=%d|same_minute=%d|grown_twice=%d|different_stars=%d' % (
    len(g), sum(x['planted_by'] == x['grown_by'] for x in g), sum(int(x['grown_minute']) <= int(x['planted_minute']) for x in g),
    len(g)-len({x['seed'] for x in g}), len({x['from_star'] for x in g})))
