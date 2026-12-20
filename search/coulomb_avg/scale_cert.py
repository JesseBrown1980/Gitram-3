"""Multiply an integer certificate (Sr, Si, R) by 2^22 so the independent fixed-point checker has its absolute margin.
Positive common factors of certificate and symbol change no ratio; C = CN/CD is kept."""
import sys, numpy as np
c = np.load(sys.argv[1]); S = 2 ** 22
out = {k: c[k] for k in c.files}
for k in ('Sr', 'Si', 'R'): out[k] = c[k].astype(np.int64) * S
assert all(int(np.abs(out[k]).max()) < 2 ** 62 for k in ('Sr', 'Si', 'R'))
np.savez_compressed(sys.argv[2], **out); print('scaled', sys.argv[1], '->', sys.argv[2])
