# Second reading of Draft 9 (Theorems I and J), 1 January 2027

This is a reading by an AI of the same kind as the author. It is not a human review and not an external review.
Labels: **[P]** derived by me on paper; **[C]** checked by an exact program; **[M]** measured in floating point, not evidence; **[B]** believed, not derived.
I derived sections 3, 4 and 5 before I opened the programs.
Constants marked [P] are formulas derived on paper and evaluated in ordinary floating point; those marked [C] use fractions or whole numbers.

## Verdicts

| Item | Verdict |
|---|---|
| **Theorem I** | **Correct as stated**, given Review 144, sections 2 to 6. |
| **Theorem J** | **Correct as stated**, given Reviews 142 (section 7), 143 and 144. Its range is narrower than the text around it suggests (finding 2). |
| Section 3 (one cluster, cut, kernel, both sides, sum) | Correct. One sentence is inexact (finding 8a). |
| Section 4, Proposition and table | Correct. My own numbers are slightly better than the table. |
| Section 4, (2) with a frozen boundary | Correct. All hypotheses of Review 142, section 7, are there. |
| Section 4, (3) | Correct after repair of the wording: which part of `ξ` counts, and `d ≥ 3` (finding 3). |
| Section 5 | Correct. Three short steps should be written out (finding 4). |
| Section 6 | Outputs reproduced. "20 of 20 damages noticed" says little: 9 of my 11 were not (finding 5). One floating-point number depends on the size of the torus (finding 7). |
| **Section 7, first sentence** | **Not proved, and the argument fails as written** (finding 1). Theorems I and J do not use it. |

I found no false estimate that enters Theorem I or J, no hidden factor of the volume, and no choice of orientation that changes a number.

## Findings, most serious first

**1. Section 7: "Given the field on all bad blocks, the rest decays with (2) at every distance." This does not follow.**
* *The domain is not a product.* "All other blocks are good" is a condition on squares. Face and corner squares join several groups. (2) needs walls that belong to one group each. Review 142 says itself that decay is not shown for such sets. [P]
* *There is no convexity next to a bad block.* A square that touches a bad block and is not owned by a good one can have any angle. At the angle π its second derivative is `−|ξ|²`. The faces between bad and good blocks are also not in `K`.
  Even with these faces frozen, two good neighbours can have negative curvature: smallest value −0.98 (one good block alone: +0.62). [M] I bent all squares not owned by a good block by π. I did not check that fixed averages allow all of them at once.

*Repair, carried out* [P]. Define the environment by `K`, not by angles.
* Let `E` be the set of groups that are not in `K`. A face is in `E` if one of its blocks is. Let `E⁺` be all groups within the distance 2 of `E`.
* Fix `E` and the values on `E⁺`. The condition "exactly `E` is outside `K`" is one condition for every other group. So the rest lives on exactly a product set.
* Every square that touches a free group has all its groups in `K`. So the Proposition and (2) hold for the free groups, in every volume.
* A group outside `K` forces a bad block: itself, or one of the two blocks of its face. So Theorem I still bounds the environment.

Replace the sentence by this one. The cluster expansion stays undone, as the draft says.

**2. A limit is missing: the bound says nothing at short distance.** [P]
Always `|Cov| ≤ sup|f| sup|g|`. The bound of Theorem J is below this trivial one only from these distances on:

| `β` | `n = 1` | `n = 10⁴` | `n = 10⁸` |
|---|---|---|---|
| `9²²` | 1086 blocks | 1206 | 1326 |
| `10²⁵` | 1206 | 1326 | 1446 |
| `10³⁰` | 1356 | 1476 | 1595 |

* The start grows like `12.5 log β + 12.5 log n`. On a cubic torus with fewer than 544 blocks per direction Theorem J is empty at `β = 9²²`.
* So "with a length of 25 blocks, correlations decay exponentially until …" should read "**from about 1100 blocks on** (more for larger `β` or `n`) the bound falls by a factor `e` every 25 blocks, until …". Review 142 has such a sentence ("beyond about 400 blocks"); Draft 9 lost it.
* The level `e^{−10¹⁰}` needs `log n ≤ 1.28·10¹⁰`. Say so. The factor `(2d+5)²` is harmless there (`e^{55}` at `d = 4.1·10¹¹`).

**3. (3): `|ξ|_*` must not be the norm of the whole boundary value, and `d ≥ 3` is needed.** [P]
* As written, `ξ` is "a boundary value in `K`", so `|ξ|²_*` is a sum over all blocks outside `Λ`. That would be a factor of the volume. Section 5 counts only `n(2d+5)⁴` blocks, which is right but not said in (3).
  *Repair:* only outer groups that share a square with an inner group enter `m_ξ`. They lie at the distances `d` to `d+1` from `D_f`. Let `|ξ|_*` be the norm of these groups only. Nothing else changes.
* `dm_{sξ}(F)/ds = −Cov(F, ∂_sV)` needs that `F` itself does not depend on `s`. This is true if no outer group shares a square with a group of `f`, so for `d ≥ 3`. For `d ≤ 2` Theorem J is trivial. Say both.

**4. Section 5: short steps.** All hold. [P]
* `A` is defined only where the outer blocks next to `Λ` have coordinates in `K`, since `(x_f, v_f)` of a face at the rim needs both blocks. That event is measurable for `𝒢` and has probability at least `1 − ε`.
* "Conditioning gives exactly `m_ξ`" is true because `A` is membership in `K`. It would be false with "all blocks are good" in place of `A`. Worth a sentence.
* `8√ε + 4ε ≤ 12√ε` needs `ε ≤ 1`. For `ε > 1` the theorem is trivial.

**5. The test is blind for several numbers of the theorem.** [C]
I tried 11 damages of my own with the draft's criterion. Two were noticed: four faces per block instead of eight, and paths of one direction only. Nine were not:

| Program | Damage |
|---|---|
| both | squares at the cut counted as 0 |
| both | one face instead of four in the frozen block (enters 41√β) |
| `decay146.py` | clusters not counted (`NEAR = 1`) |
| `decay146.py` | check of the directions `v'` removed |
| `decay146.py` | check of the densities removed |
| `decay146.py` | turning left out |
| `decay146.py` | `e_f` and the splitting of `v'` left out |

The undamaged programs are right at all these places. *Repair:* compare the number of squares at the cut, the frozen block and the number of clusters. In `decay146.py` the number of squares has to be the exact count, not `8n³`.

**6. Numbers that are typed in, not computed, or that stand in one program only.**
* `own146.py` has no check of the directions `v'` and none of the densities. So `10⁷β` and `10¹²` are not confirmed twice.
* `10¹²`, `10⁶` and `‖M₀⁻¹‖ ≤ 4.5` are in no program as results. Mine: `‖M₀⁻¹‖ = 3.43` [M]; second logarithmic derivative of `J_B` at most `200 Σ|b'|²` [P, with 3.43]; the action takes at most `360β|v'|²` [P, C]. For `J_f` I have only a rough estimate, far below `10¹²` [B]. The room is a factor `10⁷`, so nothing is at risk.
* 17, `(2d+5)²` and the factor 2 of the Gaussian kernel are in no program. I checked them by hand; they are right.

**7. Section 6, `weights.py`: 0.753 belongs to the torus with 3 blocks.** [M]
My own program gives the draft's numbers there (0.753, 0.751, 0.589, 0.163, −0.677). With 4 and with 6 blocks the smallest eigenvalue is 0.585. With weights it is already negative at 0.65 per block (4 blocks; with 6 blocks it is 0.045 at 0.6, and I did not go further):

| weight per block | 0.04 | 0.4 | 0.5 | 0.6 | 0.65 | 0.7 |
|---|---|---|---|---|---|---|
| 4 blocks, distance from one block | 0.584 | 0.374 | 0.240 | 0.067 | −0.035 | −0.156 |

So write "0.585; negative from about 0.63; a length of about 1.7 blocks". Other sets `D_f` (every second block, layers, a random third) are less bad than one block. The proof's 0.126 is well below 0.585.
Also, `forget.py` says "random, or the worst direction". It contains only the random one.

**8. Trifles.**
* (a) Section 3: "Blocks and faces with `u = 0` keep their fields." At a face between `u > 0` and `u = 0` the coordinates `x, v` stay, but the links move with `s_f`, by at most `uλ`. Two lines later this is counted correctly.
* (b) 0.411 is 0.41101 in the program, and the Jacobian bound is 4.712·10⁹, not 4.71·10⁹. Round up.
* (c) The table contains two allowances that the text does not name: `(a+b)² ≤ 1.01a² + 101b²` for `v'`, and `s_f''` counted at face squares without the cancellation. Both are on the safe side.
* (d) `ξ'` is introduced in section 4 and not used. `n` is a number of blocks and a number of squares.
* (e) The title should say "given the block averages, over a nearly flat coarse field, for `β ≥ 9²²`".
* (f) The programs do not run from the draft folder with the repository copy of Review 144: the digests belong to the search repository. The files differ only in comments and in the path to `cover143.py`.

## The points of section 8 of the draft

1. *Repair of one cluster.* Local and free of the volume. [P] All blocks up to the distance 1502 are good. A cost is charged only at squares whose blocks all have `u > 0`, and the curls that bound it lie in the same region, where action is saved. Cut squares save nothing and are charged separately. On both sides the far field is integrated as raw links. The origin is unique: every near block fixes its own gauge, and the blocks at the distance 1501 keep theirs.
2. *(1), `v'`, `D² log J`.* Correct. [P] The commutators and the self-terms of the links fit into `(Σ₄ω)²`.
3. *(2).* Correct. [P] The frozen groups only restrict the directions. A linear change of variables makes `|·|_*` Euclidean; `K` stays a product and the projection still acts group by group. `φ` is one number on `(x_f, v_f)`. The constant is 1, because the weighted form is at least `1·|η|²_*`, where Review 142 has `β/2`. The theorem of Bubeck, Eldan and Lehec needs a convex body with 0 and a ball inside, and a convex potential with bounded Lipschitz gradient. I looked this up (abstract and summary, not the proof). It fits.
4. *(3).* Smoothness of `F`, the groups at distance at most 2, the groups of `h` at distance at least `d−2`, and 300² are right. [P] Together this gives `e^{−(d−4)/25}`.
5. *Event `A`.* Findings 3 and 4.
6. *`n`, `d`, small cases.* Consistent. [P] `d = 0` (overlapping sets, where the gauge step would fail), `d = 1, 2` and tori with 3 blocks are trivial cases. Sets `D_f` that are not connected need nothing extra.

## My numbers next to the draft's

| Quantity | Draft | Mine | |
|---|---|---|---|
| squares per block, per link, all four orientations | 216, 216, 54; `n`, `6−n`, `k ≤ 3` | the same, all 26244 links of a torus | [C] |
| mean and longest path; weight of a crossing link | 635/81, 11, 1/27 | the same, four directions | [C] |
| mean on internal links is a gradient | used | true in both blocks, four directions | [C] |
| load of an internal link, eight faces | (program) | 635/81 | [C] |
| (a), (b), (c) | 100/199, 5/4, (27/10, 51/100) | proved by my own exact product, (c) in four directions; best 0.5, 1.2215, 0.983 of the right side | [C] |
| `K₀`; angles on `K` in 10⁻⁵ | 2.3·10⁻⁴; 6.4, 15.9, 25.3 | 2.23·10⁻⁴; 6.40, 15.81, 25.22 | [C] |
| `|ξ−Dη|/Σω` | 1.92·10⁻⁴ | 1.42·10⁻⁴, attained | [P, M] |
| bending `I`, `G` | 0.195, 0.048 | 0.191, 0.045 | [P, C] |
| weights | 0.216, 0.141 | 0.203, 0.131 | [P, C] |
| left; on every link | 0.579, 0.802; 0.126 | 0.596, 0.814; 0.130 | [P, C] |
| upper bound | 26.1 | 24.3 | [P, C] |
| weights cost (section 3) | 0.411 | 0.4102 | [P] |
| `β(t−t')` | 4.642·10¹⁰ | 4.657·10¹⁰ | [P] |
| Jacobian; densities and block | 4.71·10⁹; 1.1·10⁸ | 4.711·10⁹; 1.08·10⁸ | [P] |
| exponent; needed | 4.16·10¹⁰; 3.28·10¹⁰ | 4.176·10¹⁰; 3.283·10¹⁰; the ratio grows from 1.27 to 1.42 with `β` | [P] |
| squares at the cut | 1.8·10¹³ | 1.7514·10¹³ | [C] |
| cost of the cut, in bad squares | < 10⁻⁶ | 10⁻¹⁰ | [P] |
| one frozen block | 4.84·10⁻⁸β + 10⁴ | the same | [C] |
| 41√β + 2·10⁷; 17 | | 40.25√β + 1.8·10⁷; 16.97 | [P] |
| the two terms of Theorem J are equal at | 4·10¹¹ | 4.10·10¹¹ | [P] |

## Programs

* *Read completely:* `decay146.py`, `own146.py`, `test_decay.py`, the three exploration files, and `full144.py` and `own144.py` of Review 144.
* *Run in `work/copy`:* `test_decay.py`. Both accept, outputs as stored, 11 numbers agree, 20 of 20 damages noticed, 6.4 minutes (`work/test_decay.log`). For this I copied the two programs of Review 144 and `repair_test.py` from the search repository on this machine. I only read there.
* *Run:* `forget.py 12`, `weights.py 3`, `curvature.py` with factors 1 and 3000. They print what the draft says.
* *Same choices in both programs:* formula (1), no cancellation of `s''`, the first bound 30 of Review 143, paths of one direction turned into the other three. I checked each: safe or correct.
* *Steps missing in both:* see finding 6.
* My programs are in `work/own`; my damages are in `work/damage.log`.

## Numerical attacks (floating point, not evidence)

| Test | Outcome |
|---|---|
| (1) for one square, ascent over links, velocities and second derivatives, links up to 0.15 | bilinear bound reached to 1.00000, lower bound to 0.9987; never exceeded |
| bounds of `s`, `s'`, `s''` with directions `v'`, mean over all paths, walls 30 and 400 times wider; random fields, no ascent | 0.007, 0.988 (from `v'`), 0.019 of the bounds |
| (2) in a model with 4 groups, two scales, walls that bite; 288 cases | at most 0.22 of the bound |
| Brascamp–Lieb in the same model | at most 0.74 of the bound |
| flat weighted problem, 3, 4 and 6 blocks, up to five sets `D_f` | never below 0.58 at 1/25 |

**No counterexample to (1), (2) or the Proposition.** The test of (3) is only the draft's `forget.py`. Theorem J itself, as a statement about the integral, was not tested.

## Not checked

* Reviews 131 to 141, and Review 142 outside section 7.
* Review 143: I used Lemma 1 and the first bound `30δ` of a link without deriving them again. An earlier reader did.
* Review 144: I derived (1), (2), the sum and the constants of section 5 again for the new numbers, but not its densities (`13u_B`, `u_f/10`).
* The proofs of Brascamp–Lieb on a convex set and of the theorem of Bubeck, Eldan and Lehec.
* `D² log J_f` beyond a rough estimate.
* Whether the repaired section 7 leads to a cluster expansion.
