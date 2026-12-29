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
