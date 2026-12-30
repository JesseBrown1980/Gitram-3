# Second reading of Review 136 (box number of 2×4³ for 93/100 ≤ β ≤ 95/100)

The reader is an AI (Claude), the same kind of model as the author. This is not an external review and not a human review. Shared blind spots are possible.

## 1. Verdict

**Correct after listed repairs.** All repairs are in the text of the note. None touches Lemma M, a program, a bound at a coupling, the cover, the limit 425/10000 or the ratio 95/100.

I found no false step in Lemma M, in its use in `final.py`, or in `means.py`. One printed number and one sentence about the end of the range are not right as they stand (findings 1 and 2). One statement has no record behind it (finding 3).

This verdict takes Review 132 as given, except for the parts marked in the table. The continuum: open.

## 2. Coverage

| Item | Part | Mark |
|---|---|---|
| 1a | Lemma P point by point with Π\|χ₁(loop)\|²; the constant; average over permutations outside the square; pairings of two ends of one bundle left out | derived; tested numerically |
| 1b | Conditional independence, density, four different plaquettes per link, κ ≤ 8β, minus signs, double links on 2³ | derived; tested numerically |
| 1c | Means over A of the products; one pass per link of label 1; closed chains; loops through label ≥ 2 | derived; tested numerically |
| 1d | Orientation, monotone ratio, factor (2J+1)r^k | derived; tested numerically |
| 1e | Minimum with the colour bound | derived; tested numerically |
| 1f | W² to W′², factor (1+x)^96, x < 10⁻⁸ at 0.95 (x = 4.90·10⁻⁹) | derived; x computed |
| 2 | Bound of the H×H sum, energy 4 against ≥ 8, K against K², division by 3, far4, far2, H[k], single counting, G for twisted weights | derived; read line by line; sums recomputed |
| 3 | `means.py` | read line by line; results recomputed with own programs |
| 4 | Constant 30; comparison of the two folders; constants tuned to 0.93 | read; values recomputed at 0.95 |
| 4 | Error constants inside `layer.c`, `errors`, 6j signs | only read; they do not depend on β |
| 5 | Chord, slope, monotonicity, left end, rounds | derived; own floating-point versions |
| 6 | `cover.py` in full (five couplings and cells), 950 and 945 twice, 955 and 960 | run |
| – | Review 132 sections 3, 4, 6; Review 82; Review 85 | not checked again, except by the tests of section 4 below |

### Notes on the derivations

- **1a.** The projector on the invariants of 2k spins ½ is C_k/(2k−1)!!·Σ|p⟩⟨p| over all normalised pairings. The label set carries Sym on every bundle, and Sym commutes with the group. A pairing with a singlet inside one bundle has amplitude exactly 0 for every field, before any square is taken. So it may be left out with the same constant. It does not have to be counted.
- **1b.** Each of the 24 links lies in 4 different plaquettes, each plaquette has 4 different links, and a link has 10 neighbours (it shares two plaquettes with one parallel link). Two links that join the same two sites are never in one plaquette. `NEAR` equals my own list. A sign ε_p only changes S to a signed sum, so |S| ≤ 4 stays.
- **1c.** A strand of label 1 is a single strand, so one loop passes it once. A loop that also runs through bundles of label ≥ 2 has fixed matrices there. Passing such a bundle twice, in any direction, does no harm, because no link of it is in A. A closed chain has no site in common with the rest, so |s|² factorises.
- **1e.** ϱ = Π|χ_n(closed)|²·ϱ_rest. Both bounds of the mean of ϱ_rest are constants, so the smaller one may be taken after the closed chains are averaged.
- **1f.** ∫W′²ϱ ≤ (1+x)^48∫W²ϱ ≤ (1+x)^48·M·∫W² ≤ (1+x)^96·M·∫W′² ≤ (1+x)^96·M·G. `square()` already contains the factor for W′, so G is an upper bound of both integrals.
- **2.** For energy 6 the weight is K², for energy 4 it is K. The means replace the whole shell of energy 6 and the whole shell of energy 4. The supremum of the same shell is dropped, so nothing is counted twice. `far2` (four lines of energy 2 against energy ≥ 10) keeps the supremum 4.
- **5.** The chord lies above the convex function log Z + 768 log c₀ also when its ends are upper bounds. The slope added in a cell uses that log c₀ is convex with derivative u. The lower bound is taken at the left end and Z increases.

## 3. Findings, by weight

**Finding 1. Section 5 of the note: "The rounds fail near 0.0445. So this version ends near 0.955."**
With the claimed ratio 95/100 this is not so. `rounds.py` passes 430/10000 (n = 305) and refuses 440/10000. My own floating-point rounds pass 0.0430 and fail at 0.0435. Only with a ratio close to 1 do the rounds reach about 0.0445 (ratio 0.999: 0.0445 passes, 0.0446 fails; ratio 0.99: 0.0443 passes). The bound at 955/1000, 0.0437095, is above the limit for 95/100.
*Effect:* none on the theorem. The sentence gives a wrong idea of the room that is left.
*Repair:* "With the ratio 95/100 the single rounds end between 0.0430 and 0.0435, so this version ends below 0.955. With a ratio near 1 they end near 0.0445."

**Finding 2. Section 4 of the note: "e(2) ≤ 0.0424721 in every cell".**
`cover.py` prints 0.0424720. The value 0.0424721 comes out when the cells are computed from the seven-decimal node values of the table (I get it that way too).
*Effect:* none; 0.0424721 is still a true upper bound.
*Repair:* write 0.0424720, or say that the cells were computed from the printed values.

**Finding 3. Evidence. Section 4: "Another AI, run by the owner, repeated the five couplings and the cells and found the same numbers."**
There is no record of this in the repository. There is also no test file, no pinned program hashes, no frozen output and no control that must fail for Review 136. Review 132 has all of these.
*Effect:* none on the theorem; the certificate cannot be compared with a receipt.
*Repair:* add the output of `cover.py` as a receipt (with the `sums=` hashes), a test that pins the 15 programs, and controls: a set A with two links in one plaquette, `NEAR` emptied, r_J at 6β instead of 8β, limit 424/10000 against the cells. Mark the sentence "as reported" until a record exists.

**Finding 4. Section 5: "The sampled loss of the energy-6 states is about 1/8 of the worst case, Lemma M gives about 1/3".**
The two numbers belong to different sets of states. My samples, weighted with K²: neutral sector 0.12 (sampled) and 0.45 (Lemma M); all sectors together 0.10 and 0.33.
*Effect:* none.
*Repair:* "In the neutral sector about 1/8 against 0.45, in all sectors together about 1/10 against 1/3."

**Finding 5. Section 2, point 1, and section 3, "Where it is used".**
The text names only energy 4, 6 and ≥ 8. The charged sectors also have the four winding lines of energy 2. Their partners of energy ≥ 10 keep the supremum 4 (`far2`).
*Effect:* none; the program is right.
*Repair:* add "The four winding lines of energy 2 are kept apart as in Review 132; their partners of energy ≥ 10 keep the supremum."

**Finding 6. Reasons missing in the proof of Lemma M.** All are true.
(a) On 2³ every link lies in four different plaquettes and every plaquette has four different links. This is what |S| ≤ 4 and the independence need.
(b) A closed chain shares no site with the other links, so ϱ factorises. This is what the step with the colour bound needs.
(c) G is computed without twist; ∫W² with twist is smaller (Review 132, section 6).
*Repair:* one sentence for each.

## 4. Own tests

All in floating point: evidence, not proof. Programs in `work/own/`. Label sets, orbits, invariant tensors, field sampler and pairings are my own code.

| Test | Result | How it could have failed |
|---|---|---|
| `t2.py`, `states_each.c`: suprema of `means.py` with A empty against `states.c` | equal for all 8 + 37 orbits, one by one, and for all 13 classes as exact fractions | one wrong coefficient |
| `t1.py`: ϱ(U) from invariant tensors against the pairing expression, 4,000 fields per orbit | quotient ≤ 1 + 3·10⁻¹²; equal to 1 for labels 1 | a wrong constant, or the omitted pairings being needed |
| `t3.py`: exact mean over A with the other links fixed, for every value of the bound over the allowed sets A; aligned field, random fields, hill climbing, four twist classes; β = 0.05, 0.95, 3, 30 | never above the bound; at the aligned field **equal** to it for labels 1 (for example 7.948090, 3.948259, 1.566148) | the bound is sharp there, so any error in r_J, κ, k or a coefficient shows |
| `t6.py`: closed chains of label 1, 2, 3 by direct integration | 1.987023, 2.181944, 2.195145; equal to the formula to 10⁻¹³ | wrong index of the Bessel ratio |
| `t6.py`: sums of size·K²·bound (energy 6) and size·K·bound (energy 4), every member of every orbit, sector by sector | equal to `means.total`, including the division by 3 | wrong flux, wrong power of K |
| `t4.py`: mean of ϱ under W², all 45 orbits, all 8 twists | see below | a mean above the bound |
| `t5.py`: pair sums Σ K_sK_t\|W_st\|² from sampled fields and explicit states | see below | an exact block or a bound that is wrong |
| `t7.py`: ∫W² at 0.95 | 189.9(1.8), 154.9(1.4), 133.7(1.2), 121.0(1.1) for 0, 1, 2, 3 twists; G = 190.985 | G too small, or a twisted integral above G |
| `cells.py`: cells from the printed values | 21 cells, 0.0424721; own 40 fixed cells with own chord: 0.0424382 | a gap in the cover |
| `thr2.py`: own rounds | n = 97 for 0.0425 and 0.95 | wrong limit |

**Means under W² (`t4.py`).** Largest quotient mean/bound over all orbits and twists:

| β | 0.4 | 0.95 | 3 | 12 | 60 |
|---|---|---|---|---|---|
| quotient | 0.966(11) | 0.669(5) | 0.836(3) | 0.9665(8) | 0.9938(2) |

At β = 0.05 the bound is so close to 1 (1.0198 for one link in A, 1.0001 for two) that the sample cannot resolve it (largest upward deviation 2.4σ in 360 comparisons). There the exact test `t3.py` decides. A forbidden set A (all four links of one plaquette) would give 1.325 at β = 0.95; the sampled mean is 1.447(9). So the condition on A is needed, and the test can see it.

**Pair sums (`t5.py`), β = 0.95.** The blocks 4×4 and 4×6 test the exact sums of the program, the others test the bounds.

| Sector (number of fluxes) | 4×4 sampled / program | 4×6 sampled / program | 6×6 sampled |
|---|---|---|---|
| 0, no twist | 6.461(24)·10⁻⁴ / 6.495·10⁻⁴ | 1.901(16)·10⁻⁵ / 1.917·10⁻⁵ | 7.85·10⁻⁶ |
| 1, no twist | 1.346(3)·10⁻⁴ / 1.348·10⁻⁴ | 7.81(7)·10⁻⁶ / 7.87·10⁻⁶ | 1.33·10⁻⁵ |
| 2, no twist | 2.949(9)·10⁻⁴ / 2.956·10⁻⁴ | 1.019(7)·10⁻⁵ / 1.026·10⁻⁵ | 8.59·10⁻⁶ |
| 0, three twists | 5.518(37)·10⁻⁴ / 5.469·10⁻⁴ | 1.466(20)·10⁻⁵ / 1.445·10⁻⁵ | 6.90·10⁻⁶ |
| 1, three twists | 1.197(2)·10⁻⁴ / 1.200·10⁻⁴ | 5.81(6)·10⁻⁶ / 5.75·10⁻⁶ | 1.13·10⁻⁵ |
| 2, three twists | 2.572(7)·10⁻⁴ / 2.564·10⁻⁴ | 7.75(7)·10⁻⁶ / 7.68·10⁻⁶ | 7.71·10⁻⁶ |

The sum over H×H with energies 6 and 8 (no twist) is 0.94, 1.5, 1.0 and 1.6·10⁻⁵ for 0 to 3 fluxes. The bounds H[k] are 5.9, 8.3, 4.2 and 8.0·10⁻³. The sum of energy 4 against 8 in the neutral sector is 6.3·10⁻⁶; the bound far4 is 7.6·10⁻⁴. So these bounds hold with a factor of about 120 to 630 to spare. This last comparison is a weak test: it would only show a gross error.

**An error of my own.** My first sampler treated a zero staple wrongly (it set the link to 0 instead of a Haar element). This happens for a cold start with two or three twists. It gave a false disagreement of 30 % in the twisted blocks. I corrected it and ran the tests with twists again; the table shows only corrected runs.

**4D Monte Carlo (`mc4.c`, `integ.py`, `integ2.py`).** My own heat bath in C, 16 couplings from 0.059 to 0.95, integrated over β.

| | Sampled at 0.95 | Bound of the note |
|---|---|---|
| log Z(2;4,4,4) | 0.3049(15) | ≤ 0.3195 |
| log Z(4;4,4,4) | 0.6019(17), smooth fits 0.6036 to 0.6041(16) | ≥ 0.5985 |
| e(2) | 0.008(4) | ≤ 0.0405 |

A sampled value on the wrong side would have shown an error anywhere in the chain, Review 132 included. The first series for 4⁴ alone gave 0.5980(30) and could not decide; I added a second series with three times the length.

### Replay

`cover.py` in full, copied to my folder, one thread, 4 min 21 s: all five rows of the table of the note are reproduced digit by digit; 21 cells; largest value 0.0424720; single rounds to n = 97; PASS. A separate run of 950 and 945 gave the same hashes of the sums. 955/1000 gives 0.0437095 and 960/1000 gives 0.0472970, as the note says.

### Constants at β = 0.95 (item 4)

- w(1)⁴ = 28.7009 < 30; `final.py` tests it with intervals. 30 stands in `overlap.c` only in `xerr`. No other 27 is left.
- The two folders differ only in `cover.py` (couplings, range, text), `final.py` (import, 30, means), `overlap.c` (30) and the new `means.py`.
- x = 4.90·10⁻⁹; e₁ = 5.14·10⁻⁸, e₂ = 4.95·10⁻⁷, computed at each coupling.
- Factor for an insertion with one state above energy 10: needed 26.8, used 184. It falls with β.
- (E/β+16u)u^E still decreases. The test for the labels from 24 on runs at every coupling, also at 4β. The series of `kernel` with 30 terms is enough at 1.9 and 1.05.
- Largest entry in the tables at 4β: below 11,850; room up to 16,384, and `layer.c` stops above it. At 0.96 it is 12,540.
- The trial vector is tried on a fixed grid; a poor choice can only weaken the bound.

## 5. Not checked

- The formulas of Review 132 behind the layer tables (6j and 9j signs, d_p, multiplicities). My samples agree with its blocks 4×4 and 4×6, no more.
- The open boxes and the lower bound of log Z(4;4,4,4), except by the 4D Monte Carlo.
- The error constants in `layer.c`, `errors` and `square.c` (read only).
- The suprema for energy 8, 10, 12 and the tail from 14 on (unchanged).
- Lemmas 1 to 3 and the doublings of Review 82 (read; only the single rounds computed again).
- The C compiler and the integer arithmetic of the machine.
