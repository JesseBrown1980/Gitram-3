# Review 63 — joint Gram certificate search (untrusted floating-point search; integer export on success)

`gram_aa.py` searches for seven PSD blocks (six plane Hermitian Gram blocks and one real residual) whose exact folds give
C·H0 and the plane magnetic forms. Douglas–Rachford with Anderson acceleration; nothing in the search is trusted.
When a candidate is found, `export63.py` rounds it to review 53's integer units, applies an exact integer correction,
re-folds exactly and proves each block positive definite with `intchol` + `psdcheck` (integer only, `__int128`).
MODE A: plane monomials {0,1}^2, residual 11 monomials. MODE B: one extra axis per plane (EXTRA digits, Review 61), {0,1}^3, residual 15.
