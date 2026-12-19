# Review 65: harmonic coefficient in the block-local Coulomb slice

`symbol_exact.npz` here is NOT review 53's tree-slice symbol. It is the exact integer symbol of H0 and the six plane
magnetic forms in the block-local Coulomb slice (div over inner links = 0 at the 80 non-centre sites of each block,
Dirichlet at the centre), built by `coulomb_exact65.py` (integer arithmetic, CRT over 7 primes < 2^30):
- H0 in this slice equals 181440^2 x review 53's H0 exactly (gauge directions have zero curl);
- every plane form is supported on exactly 9 in-plane offsets (also true in the tree slice);
- common factor removed (gcd 127965545402204160); max entry 5.7e6.
`gram_pc.py` is review 63's whitened Douglas-Rachford search with a SCALE variable and a cold start (no natural lift).
The search is floating point and untrusted; `export63.py` / `indep63.py` + `pd63.c` are the integer checks.
AI-generated (Claude), 19 December 2026.
