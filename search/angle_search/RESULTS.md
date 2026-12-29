# What the search between 1/40 and 1/30 found (29 December 2026)

Floating point, exploration only. "Margin" = smallest eigenvalue of the window matrix with every proved charge of Review 131, corrected face charge `δ + 2δ²`.

| Angle | Floor | Margin |
|---|---|---|
| 1/36 | 1/20 | 0.0162 |
| 1/35 | 1/100 | 0.0168 |
| 1/35 | 1/30 | 0.0133 |
| 1/34 | 1/50 | 0.0083 |
| 1/34 | 1/100 | 0.0099 |
| 1/33 | 1/100 | 0.0021 |
| 1/32 | 1/200 | run did not settle; earlier run at floor 1/100: below zero |

The margin falls by about 0.007 for each step of the denominator. **At 1/30 about 0.02 is missing.**

## Where the loss is, at 1/34

Form 0.213. First order: squares 0.068, multiplier 0.056, pair term 0.027, squares across two faces 0.029. Second order: 0.059 together (mean row 0.022, rest of the pair term 0.020, Wilson pair 0.008, curl 0.006, block rows 0.004, lending 0.002).

## Ideas tried or estimated

1. **Closing rule.** The first-order fields of the six faces of a cube add up to zero up to second order (exactly: the six differences of path words telescope, and each is a face difference times one third link). Using this for all 228
   cubes of the window lowers the square term from 0.0677 to 0.0635, at a cost of 0.0010. Saving 0.003. Small, because the worst field is nearly constant: six constant planes already cost 0.0545.
2. **Four blocks.** Squares across two faces joined with the multiplier: leading-order loss 0.69 → 0.60 (upper values) and 0.57 → 0.50 (lower values), in units where the flat form is 1. In the units above about 0.02. The rotations
   between the frames of the four faces are not included and will take a part of it back.
3. **Sharper multiplier bound (sketch, not proved).** Test the stationarity condition with a variation that is constant in the window frame, turned by the mean suffix. The lower bound of the constraint is then `1 − ½(√E D_p² + √E D_s²)²Δ²`
   with `E D_p² = E D_s² = 19.574`, that is about `1 − 40δ²` in place of `1 − 100.3δ²`; the 54 squares inside the face cost about `99δΔ` in place of `72δ²`. At 1/34 the bound of the multiplier falls by 4 per cent, at 1/30 by 5.5 per cent.
   Worth about 0.004 to 0.006. The terms of third order have to be bounded before this can be used.
4. **Second-order terms.** 0.059 at 1/34. They are bounded by absolute values, link by link.

None of these alone reaches 1/30. Together they might, with little to spare.
