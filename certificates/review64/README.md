# Review 64: exact integer spectrum of the curl Gram symbol at the 16 symmetric momenta

`algid2.py` computes the characteristic polynomial of the integer matrix H(k), k in {0,pi}^4 (review 53 units), with
python-flint and factors it over Z. `algid_symmetric.json` records, per momentum, the integer eigenvalues (units S^2,
S = 27 * 46656) with multiplicities, the degrees of the irreducible factors and the smallest eigenvalue.
Result: 79-112 integer eigenvalues per point, congruent to the number of pi components mod 3 apart from the eigenvalue 1
and a few listed exceptions; the floor at the all-pi corner is a root of an irreducible factor of degree 129.
AI-generated (Claude), 19 December 2026.
