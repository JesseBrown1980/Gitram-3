#!/usr/bin/env python3
"""Look at a world.  81 x 81 cells, one for every question; a frame is a 3 x 3 x 3 cube, drawn as its three layers one above the other.
Three methods are three lights, red = series, green = fraction, blue = walk.  Where all three agree the light is white.
Where one is wrong its colour is missing: cyan = red is wrong, magenta = green is wrong, yellow = blue is wrong.  Grey = no two agree or the supervisor
said no.  Black = no light has come here yet.  The picture is written byte by byte, without loss, the same on every computer.
usage: see.py WORLD picture.png"""
import sys
import zlib
from pathlib import Path


def fields(line):
    return dict(x.split('=', 1) for x in line.split('|')[1:])


def lights(world):
    """{(frame, cell): (red, green, blue)}"""
    out = {}
    for p in sorted(Path(world).glob('frames/F*.hbp')):
        for line in p.read_text().splitlines():
            if line.startswith('CELL|'):
                t = fields(line)
                key = int(t['D3'][1:3], 16)-1, int(t['room'][1:])
                miss = {'series': 0, 'fraction': 1, 'walk': 2}.get(t['odd'])
                c = [255]*3 if t['state'] == 'AGREED' else [255 if i != miss else 0 for i in range(3)] if miss is not None else [90]*3
                out[key] = tuple(c), t['healed'] == '1'
    return out


def png(w, h, rgb):
    raw = b''.join(b'\0'+rgb[3*w*y:3*w*(y+1)] for y in range(h))
    z = b'\x78\x01'
    for i in range(0, len(raw), 65535):
        b = raw[i:i+65535]
        z += bytes([i+65535 >= len(raw)])+len(b).to_bytes(2, 'little')+(65535-len(b)).to_bytes(2, 'little')+b
    z += zlib.adler32(raw).to_bytes(4, 'big')

    def part(tag, body):
        return len(body).to_bytes(4, 'big')+tag+body+zlib.crc32(tag+body).to_bytes(4, 'big')
    return b'\x89PNG\r\n\x1a\n'+part(b'IHDR', w.to_bytes(4, 'big')+h.to_bytes(4, 'big')+bytes([8, 2, 0, 0, 0]))+part(b'IDAT', z)+part(b'IEND', b'')


def picture(world, size=11, gap=4):
    side = 81*size+28*gap
    rgb = bytearray(b'\x0c\x0c\x10'*(side*side))
    seen = lights(world)
    for f in range(243):
        for c in range(27):
            colour, healed = seen.get((f, c), ((26, 26, 32), False))
            col, line = 3*(f % 27)+c % 3, 9*(f//27)+3*(c//9)+c//3 % 3
            x0, y0 = col*size+(col//3+1)*gap, line*size+(line//9*3+1)*gap+(line % 9//3)*2
            for y in range(1, size):
                for x in range(1, size):
                    i = 3*((y0+y)*side+x0+x)
                    rgb[i:i+3] = bytes((255, 170, 0) if healed and 4 <= x <= 7 and 4 <= y <= 7 else colour)
    return png(side, side, bytes(rgb))


if __name__ == '__main__':
    Path(sys.argv[2]).write_bytes(picture(sys.argv[1]))
