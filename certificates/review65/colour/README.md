# Review 65f: independent-colour lower bounds on C_h in the block-local Coulomb slice

**Claims (exact, Python integers).** At the coarse momentum k = (0, 0, 0, π), each claim uses six rational unit colour vectors (one per plane) and an integer 240 × 3 witness:

| Form | Exact Rayleigh quotient R | So | Receipt |
|---|---|---|---|
| four-corner average (`OMXSUM`, DIV = 4) | 4.1442992296… (69-digit over 68-digit fraction) | C_h > 4.1442992 | `RECEIPT-AVG.hbp` |
| corner 0 (`OMX0`, DIV = 1) | 4.5897872470… (82-digit over 81-digit fraction) | C_h > 4.5897872 | `RECEIPT-CORNER0.hbp` |

Upper bounds are in the neighbouring folders: C_h ≤ 22/5 for the average (`../avg`) and C_h ≤ 5 for corner 0 (`..`). The brackets are therefore:

- **average:** 4.1442992 < C_h ≤ 22/5;
- **corner 0:** 4.5897872 < C_h ≤ 5.

**Why R bounds C_h.**
- At k = (0, 0, 0, π) every phase is ±1. So H = Σ_d (−1)^{d₃} H0X[d] is real symmetric, and O_p = Σ_d (−1)^{d₃} OM[p, d] is real skew. The checker verifies both exactly.
- R = Σ_p Σ_{(c,i,j) cyclic} f_p^c z_iᵀ O_p z_j / (DIV · Σ_i z_iᵀ H z_i) is a Rayleigh quotient of the charged operator Σ_p (f_p·J) ⊗ (−i O_p/(2·DIV)) against I₃ ⊗ H.
- C_h, as defined in review 53 and bounded by the Gram certificates through the per-plane colour lemma, is the supremum over momenta, independent unit colour vectors and vectors. Hence C_h ≥ R.
- The earlier lower bounds, 3.64293 for the average and 4.46813 for corner 0, used aligned colours f_p = σ_p n. They are valid but not tight.

**Controls (in every run).**
- The same check at a threshold just above R fails.
- Flipping one colour vector (f₁ → −f₁) lowers R.
- Run by hand: the threshold 41442993/10⁷ for the average exits with status 1.

**Agreement with outside work.** An outside audit run, forwarded by the user on 20 December, reported R₆ > 4.14429764 for the average with the same six colour vectors (d = 1010, g = 13860, h = 33461). This witness gives a slightly larger value because it is better converged. For corner 0, an earlier unpublished run reached 4.5930868; the witness published here is less converged, and only its value is claimed.

**Files.**

| File | Role |
|---|---|
| `colour_lower65.py` | Checker. numpy only loads the integer symbol; all arithmetic is on Python ints |
| `witness_avg.txt`, `witness_corner0.txt` | Witnesses: a header, six rows `x y z q` with x² + y² + z² = q², then three rows of 240 integers |
| `symbol_coulomb_anchors.npz` | Exact integer symbol: H0X and the four corner forms OMX0–OMX3 and their sum OMXSUM, on 33 offsets |
| `SHA256SUMS` | Pins of the symbol and the two witnesses |
| `colour_witness65.py` | The search that produced the witnesses: integer fixed-point power iteration alternated with colour updates. Untrusted, and not needed for replay |
| `anchor65_build.py` | Provenance only: how the symbol was built (CRT over 7 primes, exact Laplacian inverse). It depends on review 52/53 workspace modules and does not run standalone |

**Replay.**

```bash
sha256sum -c SHA256SUMS
python3 colour_lower65.py symbol_coulomb_anchors.npz witness_avg.txt 41442992 10000000 | cmp - RECEIPT-AVG.hbp
python3 colour_lower65.py symbol_coulomb_anchors.npz witness_corner0.txt 45897872 10000000 | cmp - RECEIPT-CORNER0.hbp
```

Each check takes about 1 s.

**Scope.** These are leading-order harmonic coefficients in one gauge slice. Whether the VOL14 single-step chain (D1, D2, D3L) can be run in this slice, with the four-corner averaged reference, is OPEN. AI-generated (Claude), 21 December 2026.
