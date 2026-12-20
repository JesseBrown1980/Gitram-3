# CJS-01: joint first-order slopes for single-wave backgrounds (floating point, exploratory, untrusted)

Nothing here is part of any certificate. These runs measure, in floating point, the largest generalised eigenvalue of the
joint first-order operator J(c) = M_avg(Sc) + L(Sc) (four-corner averaged magnetic term plus the Review 52 multiplier
term) against H0, in the block-local Coulomb slice, for leading-order backgrounds built from one coarse wave
c(X) = Re(c_hat e^{i q.X}), q = 2 pi m / N, normalised per unit maximum plaquette angle.

* `bloch_cjs.py`: Bloch folding of the Coulomb tangent rows (block range 1, checked against the 2^4 torus: averaged
  joint 1.9209, corner-0 joint 2.1289, multiplier 1.2165 for the first staggered fixture); the operator couples the
  fluctuation momentum k to k + q, so the problem is an N-block chain k, k+q, ..., k+(N-1)q.
* `cjs_q.py N m0 m1 m2 m3 [nseed] [ntop]`: screens seeds, then alternates L-BFGS in k (Hellmann-Feynman gradient) with a
  linear-programming step over the polytope of polarisations with maximum plaquette angle 1 (lambda_max is convex in
  c_hat, so its maximum over the polytope sits at a vertex). Local search: results are lower bounds on the sup.
* `bgH.py`, `census52.py`: geometry and the face-path census from Review 52.
