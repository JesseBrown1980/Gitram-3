# CIPC180 — Brown geometry reuse versus field-dependent numerical identity

Scope: original recentered CIPC170 field, 6^4 periodic SU(2) lattice. This extends CIPC179 without assuming that signed view transport implies physical equivalence.

## Source pins
- Yang–Mills integration source: 61f652ad97bd72b4169839c34fc957092866e7af.
- Original archive preservation commit: f66344613bd0b7d740273f09c050c79da4b75603.
- CIPC174-local-checkpoint.zip SHA256 8e253733d2547dbbca542298c5c2570112ad8a3cba102281b2c30e66dbca69ee.
- Nested INPUT-CIPC170.zip SHA256 bb9af6c67220f3758377e43d4d6d3a9f215ab69e096e06cb07959d5a83d99e7f.
- FIELD-BALLS.hbp SHA256 47505e47ae3391469f406e5cdc2f612478c92df28668d402dec14c7a598a90c1.

## Exact arithmetic pilot
Original field recovered from preserved base64 archive; both ZIP CRC checks and all three SHA256 pins passed. Every normalized Wilson scalar was enclosed using original 2^80 component centers and exact unscaled quaternion multiplication, with product error bounded by the original CIPC174 unit-quaternion telescoping bound. Group plaquettes by (site mod 3 in each of four directions, ordered plane). There are 486 translation classes, each with 16 members. All 58,320 within-class unordered pairs have disjoint intervals. Minimum separation floor at scale 2^80: 5322793359954. An independent outward-rounded fixed-point calculation at scale 2^56 using component intervals likewise separated all 58,320 pairs, least gap 317246/2^56, min lower Wilson scalar 72017621025954686/2^56.

GR3_CIPC180|links=5184|plaquettes=7776|classes=486|pairs=58320|separated=58320|least_gap_2p56=317246|min_trace_2p56=72017621025954686|scope=wilson_scalar_translation_nonidentity|PASS|json=0

The above is the local independent Python integer arithmetic result, not a hosted Rust result. The staged Rust 1.81 implementation reproduces the fixed-point calculation. Do not merge or claim native acceptance until tests, strict Clippy, and source-hash-verified replay pass.

## Mathematical consequence
A single numerical Wilson scalar cannot stand for every geometrically translated member of any one of the 486 classes. In the uncorrected independent link-coordinate chart, for four distinct links using the stereographic perturbation q(x)=((1-|x|²/4),x)/(1+|x|²/4), the plaquette deficit's Hessian has each of its twelve diagonal entries equal to the normalized Wilson scalar at the base field. Its trace is twelve times that scalar. Thus disjoint Wilson intervals also rule out orthogonal similarity of these individual ambient plaquette Hessians under the corresponding coordinate normalization. This does not establish non-equivalence of every constrained chart block or global operator, and does not rule out parameterized shared kernels.

The reusable objects are geometric templates, the original Brown signed coordinate transformations, ordered quaternion product kernels, and derivative/contraction recipes. Field-dependent coefficients, link identities, correction Jacobians, orientation, metric and multiplicity must be retained. The 486 translation classes are a geometry partition, not a numerical compression certificate. No new continuum positivity claim.

Next: generate exact parameterized signed operators from the shared templates, feed each source link enclosure rather than reusing its scalar, independently compare derivatives and signed interval bounds with original CIPC177 two-group and CIPC172 field receipts. This branch is staged separately from active PR #2 to avoid restarting its jobs before its acceptance completes.
