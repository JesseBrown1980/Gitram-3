# Plane-locality wall (untrusted floating-point search)

Search side only. Nothing here is a proof. The question: can a certificate whose plane-p correction depends only on plane p's two momenta (every plane-only Gram support, of any degree) reach the harmonic coefficient C = 11 for the original anchor of YM4-27S?

On a 2⁴ momentum grid around review 53's rational momentum k_q, the cells:
1. **`stencils.py`** rebuilds the exact plane stencils from the VOL14-C path definition, with integer construction in `vol14c.py` (a copy of the main repository's verifier).
2. **`pointwise.py`** (16 cells) solves each momentum's per-plane relaxation and keeps its dual directions.
3. **`gridwall.py`** solves the coupled plane-local dual on those directions for several subspace sizes m.
4. **`collect.py`** commits a summary and compact duals to `results/`.

Any dual found here is turned into a Gaussian-integer certificate and checked in integers in the main repository (`yang-mills-4-dimensional-continum-proof`). Grid momenta k_q + π·t have Gaussian-rational phases, so exact checking is possible.

Provenance: Claude (AI), Review 59, 18 December 2026.
