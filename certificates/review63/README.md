# Review 63 integer Gram certificates for the harmonic coefficient (C_h <= 13 and C_h <= 12)

Each `cert_C{N}_1_A.npz` (split into `.partNN` pieces under 15 MB; join with `cat` and check the `.sha256`) holds int64 arrays:
- `Sr`, `Si` (6 x 960 x 960): real and imaginary parts of the six Hermitian plane blocks on monomials `PM[p]` ({0,1}^2 in the plane's axes);
- `R` (2640 x 2640): the real residual block on the 11 monomials `RM`;
- `CN`, `CD`: C = CN/CD.

Claim checked by `indep63.py` (needs review 53's `symbol_exact.npz` and the compiled `pd63.c`):
the exact folds give `sum_p F(Sr_p) + F(R) = CN * H0` on every offset (zero off H0's support) and `F(Si_p) = -CD * Om_p / 2`,
and every block is positive definite (fixed-point integer Cholesky with exact residual, `__int128`).
With review 53's per-plane colour lemma this gives C_h <= C at leading order. The search that produced the candidates is
floating point and untrusted; only these integer checks carry the claim. AI-generated (Claude), 19 December 2026.
