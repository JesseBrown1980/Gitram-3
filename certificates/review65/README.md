# Review 65: integer Gram certificate C_h <= 5 in the block-local Coulomb slice

**Claim (slice-specific).** In the block-local Coulomb slice of the VOL14-C construction (fluctuations a in ker L with
inner-link divergence zero at the 80 non-centre sites of every block, Dirichlet at the centre), the leading-order
harmonic coefficient satisfies 4.46813 <= C_h <= 5 at every coarse momentum and every colour pattern (per-plane colour
lemma of review 53). In review 53's tree slice the same quantity is 10.310612 <= C_h <= 11 (`../review63`).
Whether the VOL14 chain (D1/D2 locality, D3L covariant locality) can be run in this slice is OPEN; the flat parts carry
over because H0 is identical in both slices (exact check below), the covariant parts must be redone.

**Symbol.** `symbol_exact.npz` = 2 * 2^24 * (the gcd-reduced exact Coulomb-slice symbol of `../../search/coulomb`,
built by `coulomb_exact65.py` with integers only: Lap^{-1} denominator 181440, CRT over 7 primes). Checks made when it was
built: H0 in this slice = 181440^2 x review 53's H0 exactly; each plane form is supported on exactly 9 in-plane offsets.
The factor 2 makes all magnetic coefficients even (the format folds -Om_p/2); the factor 2^24 gives the fixed-point
checker `pd63.c` its absolute margin (it tests A*2^40 - 2^60 I). Positive common factors change no ratio.

**Certificate.** `cert_C5_1_A_coulomb.npz` (split in parts; SHA-256 in the .sha256 file): six 960x960 Hermitian plane
blocks on monomials {0,1}^2 and a 2640x2640 residual on 11 monomials, plane-local format. Exact folds: 63 real offsets
= 5*H0 (zero off support), 54 plane-imaginary offsets = -Om_p/2. `indep63.py` + `pd63.c`: mismatches 0; all seven blocks
PD (K=40, tau=2^60, worst row residual < 2^52). Tamper controls: CN=4 gives 33 fold mismatches; one changed residual
entry gives 1; a diagonal shift of S0 gives 1.

**Provenance.** Floating-point search (untrusted): GitRAM-3 run 50564059857, cell C=5 (cold start, whitened
Douglas-Rachford, feasible at iteration 700), candidate `search/coulomb/results/g_coul_A_5_feasible_compact.npz`
(SHA-256 8cc30bfc...). Exported to integers locally with `export63_scale.py` (review 63's exporter with the search's
scale, SCALE=514000 against the doubled symbol), then scaled by 2^24. AI-generated (Claude), 20 December 2026.

Replay: `cat cert_C5_1_A_coulomb.npz.part* > cert_C5_1_A_coulomb.npz && sha256sum -c *.sha256 && gcc -O2 -o pd63 pd63.c && python3 indep63.py cert_C5_1_A_coulomb.npz`

**Lower bound (added 20 December).** `lower_witness_coulomb.txt` freezes the witness found by floating-point search
(project script `65-lower_coulomb65.py`): the rational momentum tan(k_j/2) = -435/71, 16/65, -44/395, -116/321, the
colour pattern sigma = (+1, +1, +1, +1, +1, +1) and a Gaussian-integer vector psi (scale 2^20, 240 entries).
`lower65.py` evaluates R = psi^* M_sigma(k) psi / psi^* H0(k) psi in Python integers with the exact phases
e^{ik_j} = (b^2 - a^2 + 2iab)/(a^2 + b^2): both imaginary parts are exactly 0, the denominator is positive, and
R = 4.4681301739... (47-digit over 46-digit fraction with this symbol's scaling), so C_h >= R > 446813/100000.
Controls: the threshold 446814/100000 is rejected (R lies between the two); flipping one colour sign gives R = 3.82 and is
rejected. The same value R is obtained from the unscaled symbol, as it must be. Run time under 1 s.

Replay (lower bound): `sha256sum -c symbol_exact.npz.sha256 lower_witness_coulomb.txt.sha256 && python3 lower65.py symbol_exact.npz lower_witness_coulomb.txt`
