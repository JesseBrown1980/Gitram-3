# Review 63 integer Gram certificates for the harmonic coefficient (C_h <= 13, C_h <= 12, C_h <= 23/2 and C_h <= 11)

Each `cert_C{CN}_{CD}_A.npz` (split into `.partNN` pieces under 15 MB; join with `cat` and check the `.sha256`) holds int64 arrays:
- `Sr`, `Si` (6 x 960 x 960): real and imaginary parts of the six Hermitian plane blocks on monomials `PM[p]` ({0,1}^2 in the plane's axes);
- `R` (2640 x 2640): the real residual block on the 11 monomials `RM`;
- `CN`, `CD`: C = CN/CD.

Claim checked by `indep63.py` (needs review 53's `symbol_exact.npz` and the compiled `pd63.c`):
the exact folds give `sum_p F(Sr_p) + F(R) = CN * H0` on every offset (zero off H0's support) and `F(Si_p) = -CD * Om_p / 2`,
and every block is positive definite (fixed-point integer Cholesky with exact residual, `__int128`).
With review 53's per-plane colour lemma this gives C_h <= C at leading order. The search that produced the candidates is
floating point and untrusted; only these integer checks carry the claim. AI-generated (Claude), 19 December 2026.

`cert_C23_2_A.npz` (C = 23/2 = 11.5) came from route 1 (GitRAM-3 run 50512987008: whitened Douglas-Rachford search,
580 iterations from the local iteration-260 state, floating point, untrusted). It was exported to integers in the job,
exported again locally from the committed candidate (`search/gram_r1/results`, SHA-256 cbe0f39a...5fc3) with the same
result, and passed `indep63.py` (fold mismatches 0; all seven blocks PD with K=40, tau=2^60). Tamper controls: CN=22
gives 33 fold mismatches; one changed residual entry gives 1. AI-generated (Claude), 19 December 2026.

`cert_C11_1_B.npz` (C = 11) is in the one-extra-axis format (route 2): plane blocks 1920 x 1920 on monomials {0,1}^3
(plane axes plus one extra axis per plane, EXTRA digits 111011) and a 3600 x 3600 residual on 15 monomials. It came from
the grid budget-lowering stage (GitRAM-3 run 50513047125, cell grB_10.9_11_111011; floating point, untrusted; candidate
SHA-256 f4a72558...0b19e5 in `search/gram_grid/results`). Exported to integers in the job and again locally (both VALID);
`indep63.py`: folds on 79 real and 162 imaginary plane offsets, mismatches 0; all seven blocks PD (K=40, tau=2^60).
Tamper controls: CN=10 gives 33 fold mismatches; one changed residual entry gives 1. A second cell (grB_10.7) also
exported VALID at C = 11. AI-generated (Claude), 19 December 2026.
