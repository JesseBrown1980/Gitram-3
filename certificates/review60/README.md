# Review 60 integer certificate: the plane-local format needs C > 10.826 on 4096 momenta

`cert8_r2_a.i64.gz` (pieces `.partNN`; join with `cat`, check `.sha256`) is a weak-duality certificate on the 8^4 grid
of exact rational momenta (per-axis rational phases from `axes.py`): integer factors B_k and contraction matrices J_q.
`verify8.py` (pure Python integers; imports `vol14c.py`, the VOL14-C rebuild pinned in the main repository's PR #291)
rebuilds the plane symbols, folds the factors and proves V/Q > 10.826109784206 for every plane-local family
(corrections depending only on their plane's two momenta, any degree). `indep8.py` is an independent floating-point
recheck (untrusted). This is a lower bound for one certificate format, not a bound on C_h itself (Review 62).
AI-generated (Claude), 18 December 2026.
