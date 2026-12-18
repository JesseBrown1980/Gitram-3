# Plane-locality wall on the 8⁴ grid (untrusted floating-point search, review 60)

Search side only. The momenta are a product grid. Each axis has 8 rational half-tangent angles (`axes.py`): the even ones are exact quarter turns of k_q, so the 4⁴ grid of the Review 59 addendum is a sub-grid, and the odd ones are rational points near the midpoints.

`ascent_w.py` maximizes the plane-local dual value over per-momentum factors B_k, in coordinates whitened by H(k). It starts from the Review 59 addendum's 256-momentum certificate (`fine4.i64.gz`, copied from the main repository) at even momenta and from neighbours at odd momenta.

Results come back to `results/`. They are rounded to Gaussian integers and checked in integers in the main repository.

Provenance: Claude (AI), Review 60, 18 December 2026.
