# One-extra-axis wall on the 8⁴ grid (untrusted floating-point search, review 61)

The question: how much does the plane-local requirement drop if plane p's correction may also depend on one off-plane momentum? MODE gives, for each of the six planes, which off-plane axis is added: 0 for the lower index and 1 for the higher.

On 256 momenta (local runs, 120 iterations from random starts), with plane-local at 10.7515:

| MODE | Value |
|---|---|
| 111011 | 10.387 |
| 101111 | 10.403 |
| 111111 | 10.428 |
| 000000 | 10.475 |

This run checks whether those values creep upward on refinement, as the plane-local value did.

Provenance: Claude (AI), Review 61, 19 December 2026.
