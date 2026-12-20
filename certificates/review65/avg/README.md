# Review 65e: C_h <= 22/5 for the four-corner averaged magnetic form (block-local Coulomb slice)

**Claim (form- and slice-specific).** With the magnetic term of every plaquette averaged over its four starting
corners (the centred commutator [A_m-bar, A_n-bar]) and the block-local Coulomb slice, the leading-order harmonic
coefficient satisfies **3.64293 <= C_h <= 22/5 = 4.4** at every coarse momentum and every colour pattern (per-plane colour
lemma of review 53). Harmonic floor at delta = 1/30: at least 1 - 4.4/30 = 0.8533. The averaged split is exact for one
plaquette (project script `65-plaq65.py`) provided the reference form is the four-corner average of the covariant curl
Grams; whether the VOL14 chain can be run with that reference in this slice is OPEN.

**Symbol.** `symbol_exact.npz` = 2^22 x (H0X = 8 x reduced Coulomb H0, OMX = 2 x the exact sum of the four corner forms),
from `65-anchor65.py` (CRT over 7 primes). The ratio OMX/H0X is the average; positive factors change no ratio.

**Certificate.** `cert_C22_5_A.npz` (parts; SHA-256 816b7511...): plane-local format, six 960 x 960 Hermitian plane
blocks and a 2640 x 2640 residual, exported to integers in GitRAM 3 run 50640110055 (CERTIFICATE VALID, intchol +
psdcheck). Independent check (`scale_cert.py` then `indep63.py` + `pd63.c`): folds on 63 real and 54 imaginary offsets,
mismatches 0; all seven blocks PD, worst row residual < 2^53; INDEPENDENT CHECK PASS C = 22/5 (58 s). Tamper controls:
CN = 21 gives 33 mismatches; one changed residual entry gives 1; a diagonal shift of S0 gives 1.
The hosted run's own independent step failed only because `indep63.py` called pd63 at a hard-coded workspace path
(now fixed: pd63 is taken from this folder).

Replay: `cat cert_C22_5_A.npz.part* > cert_C22_5_A.npz && sha256sum -c *.sha256 && gcc -O2 -o pd63 pd63.c && python3 scale_cert.py cert_C22_5_A.npz c.npz && python3 indep63.py c.npz`
AI-generated (Claude), 20 December 2026. The search that produced the candidate was floating point and is untrusted.
