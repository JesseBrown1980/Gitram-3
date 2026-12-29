#!/usr/bin/env python3
"""Make a world in which each method is wrong at some places, to see the colours.  usage: demo_faults.py WORLD [cpu]"""
import shutil
import sys
from pathlib import Path
sys.dont_write_bytecode = True
import gac  # noqa: E402


def main():
    w = Path(sys.argv[1])
    m = w.with_name(w.name+'-methods')
    shutil.copytree(gac.HOME/'methods', m, ignore=shutil.ignore_patterns('__pycache__'))
    for verb, old, new in (('series', '            return lo\n', '            return lo+(p % 9 == 0 and n == 2)\n'),
                           ('fraction', '            return a\n', '            return a+(p > 100 and p % 4 == 0 and n in (5, 6))\n'),
                           ('walk', '                return low\n', '                return low+(150 < p < 160)\n')):
        s = (m/(verb+'.py')).read_text()
        assert old in s
        (m/(verb+'.py')).write_bytes(s.replace(old, new).encode())
    gac.new(w, methods=str(m))
    gac.run(w, gac.FRAMES, int(sys.argv[2]) if len(sys.argv) > 2 else None)
    print(gac.status(w))


if __name__ == '__main__':
    main()
