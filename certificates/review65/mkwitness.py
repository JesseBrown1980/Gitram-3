"""Integer-only witness for psdcheck: writes the exact integer matrix A and calls intchol (fixed-point Cholesky in
__int128 with integer square roots).  No floating point.  dshift is chosen by the caller from an integer search."""
import os, struct, subprocess, numpy as np
def write_matrix(Ar, Ai, k, dshift, path):
    n = Ar.shape[0]; cplx = Ai is not None
    with open(path, 'wb') as f:
        f.write(struct.pack('<4q', n, int(cplx), k, dshift))
        f.write(np.ascontiguousarray(Ar, dtype='<i8').tobytes())
        if cplx: f.write(np.ascontiguousarray(Ai, dtype='<i8').tobytes())
def witness(Ar, Ai, k, dshift, path):
    write_matrix(Ar, Ai, k, dshift, path + '.in')
    out = subprocess.run([os.path.join(os.path.dirname(os.path.abspath(__file__)), 'intchol'), path + '.in', path], capture_output=True, text=True).stdout.strip()
    return out.startswith('OK'), out
def certify(Ar, Ai, k, path, ds_max, ds_min):
    """Integer search over the margin exponent: the largest dshift for which intchol succeeds and psdcheck passes."""
    for ds in range(ds_max, ds_min - 1, -1):
        ok, _ = witness(Ar, Ai, k, ds, path)
        if not ok: continue
        res = subprocess.run([os.path.join(os.path.dirname(os.path.abspath(__file__)), 'psdcheck'), path], capture_output=True, text=True).stdout.strip()
        if res.startswith('PASS'): return ds, res
    return None, 'FAIL|no margin exponent in range certified'
