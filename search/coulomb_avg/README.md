# Review 65e: certificate search for the four-corner averaged magnetic form (block-local Coulomb slice)

`symbol_exact.npz`: H0X = 4 x the reduced Coulomb-slice H0 and OMX = the exact sum of the four starting-corner plane forms
(built by `65-anchor65.py`, CRT over 7 primes), so OMX/H0X is the four-corner average. Exact lower bound for this form:
C_h >= 3.64293 (integer witness at k = (0,0,pi,0)); integer-search estimate of the supremum about 3.643. The averaged
form is exactly reflection and permutation symmetric at a generic rational momentum (modular characteristic
polynomials, 340 primes past the Hadamard bound).

Pipeline per cell: whitened Douglas-Rachford search (`gram_pc.py`, floating point, UNTRUSTED; SCALE = 4 x 257000) ->
integer export in `export/` (symbol doubled so magnetic coefficients are even; SCALE = 2056000) -> certificate and symbol
scaled by 2^22 (`scale_cert.py`, `indep/symbol_exact.npz`) -> independent integer checker `indep/indep63.py` + `pd63.c`.
Only the integer checks count. Whether the chain may use the averaged reference form is OPEN (Review 65 1e).
AI-generated (Claude), 20 December 2026.
