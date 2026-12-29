# Memory of a blurred gauge field, small groups

29 December 2026. **Exploratory. Exact Python integers. Finite groups and strips of 2 to 4 plaquettes: a stand-in for the force, not SU(2) or SU(3), and not a proof node.**

Follows [`memory_worlds`](../memory_worlds/README.md), now with links, plaquettes and the Gauss law. One frame to the next is the one-step transfer matrix of the Wilson action, with the same weight for plaquettes in space and in time.

**Seen:** the products of 2 or 3 neighbouring plaquettes, that is the coarse plaquettes after a blocking step. **Hidden:** all the rest. With 3 merged about two thirds of the plaquettes are hidden.

| Group | Stands for | a/b | Kinds under the centre |
|---|---|---|---|
| Q8, 8 elements | SU(2) | e^β | 2 |
| 2T, 24 elements | SU(2), closer | e^(β/2) | 2 |
| D27, 27 elements | SU(3) | e^(β/2) | 3 |

A finite group freezes at strong coupling parameters β. Beyond that point it no longer resembles the Lie group. Q8 at a/b = 20 is there on purpose.

`direct_check.py` compares the frame-to-frame rule for two plaquettes with the direct sum over all 8⁷ link changes, without gauge fixing: equal.

## Known before this run (local, two plaquettes)

Q8, last ratio D(m+1)/D(m) against the world fade: 0.0070 / 0.0033 at β = 0.92; 0.0313 / 0.0228 at 1.39; 0.041 / 0.077 at 1.79; 0.200 / 0.160 at 2.30; 0.550 / 0.085 at 3.00. 2T: 0.0036 / 0.0023 at 0.94; 0.0297 / 0.0309 at 2.20. D27: 0.0020 / 0.0005 at 1.39; 0.0310 / 0.0194 at 2.20.

## Written down before the run

1. Near β = 0.92 the ratio is below 1/50 for every group and size.
2. For 2T it stays below 1/4 up to β = 2.2.
3. Three merged plaquettes keep the memory longer than two at the same coupling.
4. Q8 with four plaquettes, two merged, has a larger ratio than with two plaquettes, by less than a factor of 2 up to β = 1.8.
5. D27, with its three kinds, behaves like the two stand-ins for SU(2): no slow memory below β = 2.2. Reason: its action is the same for a kind and its mirror image.

A prediction that fails stays in this file.


## Results (run 52553106086, all 20 jobs; all lines in [`results/RESULTS-20261229.txt`](results/RESULTS-20261229.txt))

Last measured ratio D(m+1)/D(m): how much of the memory is left after one more frame. 1 would mean "never forgets".

| Group | β | 2 plaquettes, 2 merged | 3, 3 merged | 4, 2 merged | 4, 4 merged |
|---|---|---|---|---|---|
| Q8 | 0.92 | 0.0070 | 0.0056 | 0.0071 | 0.0042 |
| Q8 | 1.39 | 0.0313 | 0.0447 | 0.0347 | |
| Q8 | 1.79 | 0.0407 | 0.0862 | 0.0471 | 0.1307 |
| Q8 | 2.30 | 0.2002 | 0.3138, still rising | 0.4171, still rising | 0.1834, still rising |
| Q8 | 3.00 | 0.5494 | 0.5907 | 0.8454 | |
| 2T | 0.94 | 0.0036 | 0.0033 | | |
| 2T | 1.39 | 0.0111 | 0.0122 | | |
| 2T | 1.83 | 0.0212 | 0.0255 | | |
| 2T | 2.20 | 0.0297 | 0.0376 | | |
| 2T | 2.77 | 0.0396 | 0.0598 | | |
| D27 | 0.94 | 0.0001 | | | |
| D27 | 1.39 | 0.0020 | 0.0009 | | |
| D27 | 2.20 | 0.0309 | 0.0606 | | |
| D27 | 2.77 | 0.0983 | 0.1187 | | |
| D27 | 3.58 | 0.3322 | 0.3494 | | |

"Still rising": only 2 to 4 ratios exist and they still grow, so the number is not the final one.

| Prediction | Outcome |
|---|---|
| 1. Below 1/50 near β = 0.92 | **held** (largest 0.0071) |
| 2. 2T below 1/4 up to β = 2.2 | **held** (largest 0.0376) |
| 3. Three merged keep the memory longer than two | **failed as written.** True from β = 1.39 (Q8, 2T) and 2.20 (D27) upwards; at the smallest β of each group it is the other way round |
| 4. Q8, four plaquettes with two merged: larger, by less than a factor of 2 up to β = 1.8 | **held** (factors 1.01, 1.11, 1.16). At β = 2.30, outside the prediction, the factor is already above 2; at 3.00 it is 1.5 |
| 5. D27 has no slow memory below β = 2.2 | **held** (largest 0.0606 at 2.20) |

**Reading.** In the range of the box proofs (β up to 0.93) a blurred field forgets almost everything within one frame: more than 99 parts in 100. That fits a finite
memory after blocking, on tiny worlds with finite groups. It proves nothing for SU(2). The growth for Q8 from β = 2.3 on (up to 85 parts in 100 kept per frame at β = 3.00) is where this small group freezes, and the
bigger group 2T does not show it at the same β. So it looks like a property of the stand-in, but this was not shown.
