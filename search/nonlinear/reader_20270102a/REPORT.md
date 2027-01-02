# Second reading of Draft 10 (Theorem K, Corollary L) and of the proposed replacement, 2 January 2027

This is a reading by an AI of the same kind as the author. It is not a human review and not an external review.
Labels: **[P]** proved by me on paper; **[C]** checked by an exact program; **[M]** measured in floating point, not evidence; **[B]** believed.
Constants marked [P] are formulas I derived on paper and evaluated with 40 digits, not with intervals.

Order of work: I derived sections 3 to 5 and wrote a first verdict before I opened the programs of Draft 10 and before I read the outside text. The outside text is one file, so I then saw parts I to IV together. One point of my first verdict was wrong; part II corrected it (finding 5).

## Verdicts

| Item | Verdict |
|---|---|
| **Theorem K** | **Correct as stated** [P], given Draft 9 section 4, Review 142 section 7, Reviews 143 and 144. |
| Section 3: formula (1), the rims, `m_Γ` | Correct after repair of the wording: three definitions are missing (finding 4). |
| Defects and bent squares, factor nine | Correct as stated. |
| Lemma 1 | Correct as stated. |
| Lemma 2 | Correct as stated. |
| Lemma 3 | Correct as stated. The proof has a gap at the distances 3 and 4; one line closes it (finding 3). |
| Section 4, Lemma 4 | Correct as stated. |
| Section 5 | Correct as stated. One step needs a line (finding 5). |
| **Original proof of Corollary L (section 6)** | **False.** I agree with the counterexample (finding 1). |
| Replacement, step 1 (axial link) | Correct as stated. |
| Replacement, step 2 (velocity, cutoff, `F`) | Correct as stated. |
| Replacement, step 3 (shell at the hard edge, limit) | Correct as stated. |
| Replacement, step 4 (Theorem K for the changed law) | Correct as stated. |
| Replacement, step 5 (`B`, `D`, constant) | Correct as stated. |
| **Corollary L as a statement** | **Correct as stated, by the replacement, given Theorem K** [P]. The constant can be much smaller (finding 2). |
| Part IV (densities) | Correct as an estimate. I followed it on paper; it has large room. |

I found no counterexample to Theorem K, no false estimate that enters it, no hidden factor of the volume, and no second silent choice like the rotation in section 6. I looked for one in particular at the places listed under "Silent choices".

## Findings, most serious first

**1. Section 6: the first step is false.** [P, C]
A path is `A_P W_ℓ B_P`. Turning the link gives `e^{s·Ad(A_P)w}` in front, not `e^{sw}`.
My own whole-number check (`own/rot_own.py`), for all four directions and all 10473 paths: with `h = i` on the 27 source sites the average is exactly 1 before. After the turn by `(3+4j)/5` it is `(3−4j)/5`, and section 6 claims `(3+4j)/5`.
With a random based gauge the paths do not even turn together. So no rule with one rotation for all 27 links can work.
Small squares do not help. Inside `K`, in the gauge of `K`, the identity is still only approximate, because `A_P` is not 1.
*Consequence:* the formula `∂∂'A = −β²Cov(∂S,∂'S)` has lost its proof. (I did not show that the formula itself is false.) The withdrawal is right. Theorem K does not use section 6.

**2. The replacement proves Corollary L, and with a much better constant.** [P]
Details are below. As it stands it gives `64·110002 β² e^{−d/25} ≤ 7.1·10⁶ β² e^{−d/25}`. The bound `3.2·10⁹` is the old allowance.
*Better, carried out:* let the six factors of `χ` fall between `s_p = 4·10⁻⁸` and `10⁻⁷`. On `K` all `s_p ≤ 3.4·10⁻⁸`, so still `χ = 1` there. Now `|YS| ≤ 6·(27/0.99)·√(2·10⁻⁷) = 0.0732`. The rest of `F` is below `2·10⁶`, which is nothing against `β`. So `|D| ≤ 0.074β`.
The four errors are then at most `(0.074β)²H` each, and `P^{−2} ≤ 1.01`. Result: **`|∂∂'A(C)| ≤ 2500 β² e^{−d/25}`**.
It holds for every `d ≥ 1`: the two pairs of blocks only have to be disjoint. The condition `d ≥ 3` is not needed.

**3. Lemma 3: the quoted argument does not cover the distances 3 and 4.** [P, C]
The argument of Draft 9, (3), replaces `f` by its conditional expectation `F` in `Cov(f, ∂_sV)`. This needs that `∂_sV` does not contain a group of `D_f`.
`∂_sV` contains free groups up to the distance 4 from `γ` (checked by enumeration, `own/collar.py`). So at the distances 3 and 4 the step fails.
*Repair:* for `dist ≤ 7` use the trivial bound 2, which is far below `604√β e^{−7/24}`. Or use Brascamp–Lieb: `|Cov(f,∂_sV)| ≤ 300|ξ−ξ̃|_*`. No number changes.
The first term of section 5 has no such gap, since `d > 290`.

**4. Section 3: three definitions are missing. All choices that make sense work.** [P]
* *When is a face outside `K`?* `x_f` has no meaning for wild crossing links. Say: a face between two blocks in `K` passes if its 27 links, in the gauges of the two blocks, are `e^{x+s}C_f` with `(x, v)` in `K` and `s` the small shift. Otherwise both blocks are defects. Review 143 gives exactly this for squares below `10⁻⁵`.
* *Faces between a defect and a block in `K`.* They have no coordinates. Take the links themselves, after the `h` of the block in `K` has been taken off on its side. Haar measure does not change. So `h` leaves the density, and `a(γ̂)` and `Z(Γ)` are free of it. This needs invariant observables, which section 5 has.
* *The outer edge of `γ̄`.* A face between the distances 2 and 3 has frozen coordinates `(x, v)`, but its links contain `s_f`, which depends on the **free** block. The terms must be sorted by all their groups, including both blocks in the shift. The sorting in the text does this, because it speaks of "its two blocks". Say it.
With this, `w(Γ) = Π a · Z(Γ)` is exact. Every term with both free and frozen groups has all its blocks at distances 1 to 4 from `γ`. The condition "exactly these defects" is entirely in `γ̄`.

**5. Section 5, `A_{γγ'} ≤ q^{|γ'|}ε`: true, but the reason given is too short.** [P]
"Both have integrals of at most `q^k` and a quotient within `e^{±ε}`" gives by the obvious estimate `|u−v| ≤ ε·max(u,v)` only `2q^kε`. In my first verdict I called the factor missing. That was wrong.
Point 5 of part II has the right line: `|u−v| ≤ (u+v)tanh(ε/2) ≤ ε(u+v)/2`. Integrate; the result is `q^kε`, also for large `ε`.

**6. Lemma 1: the number 0.442 rests on a cancellation that the text of Draft 10 does not name.** [P]
In a face square the two crossing links carry the same `s_f''` in opposite directions. With this my share is 0.410. Without it my rough sums give 0.512, more than the 0.5 that is saved, so my proof would not close.
The cancellation is real: what is left is below `10⁻³` of the term. Review 144, section 5, and both programs use it. Draft 10 should repeat the sentence.

**7. The programs still check the withdrawn section 6, and the test does not see section 5.** [C]
* `gas147.py` and `own147.py` still test `162²·110014·e^{2/25} ≤ 3.2·10⁹`. This belongs to the false proof. Replace it by the numbers of the replacement.
* I tried 11 damages of my own with the criterion of `test_gas.py` (`damage.log`). Three were noticed. Eight were not: in both programs the diameters of clusters, the blocks near a block, the lattice sum and the squares at the cut can be left out.
* This is harmless for the theorem: section 5 needs an exponent of 282 and has `2.9·10¹⁰`. But the test says nothing about section 5 or the cut. Print and compare these numbers.

**8. Trifles.**
* (a) `5.3·10¹³` squares at the cut in `gas147.py`; `own147.py` has `1.75·10¹³`; the true number is `2918918592648` for one block [C].
* (b) The gain `4.21·10¹⁰` comes from averages within `10⁻¹²`. With `100τ ≤ 10⁻²β^{−1/2}` it is `4.33·10¹⁰`.
* (c) Draft 9, section 5: "the outer blocks next to `Λ`" has to mean the distances `d` **and** `d+1`, as its section 4 says. The count there already covers both. The outside text is right.
* (d) The last point of section 8 and "It is not shown that the blocked action is local" in section 1 need new words after the replacement. Keep: this is one mixed second derivative at a flat `C`, not a form of the action that a next step could use.

## The replacement for section 6, step by step

**III.1, axial link: right.** [P, C] Only the three offsets with no transverse part use the central crossing link. After cancellation all three give the straight product `a`. So `V = z + a/27`, `|z| ≤ 26/27`, and `z` does not contain `a`. The six squares at this link are face squares of the same two blocks; there is no corner.

**III.2, velocity: right.** [P, M]
* With `V' = rX = wV − cV`, `c = a·(wV)/h`: `a·X = 0`, and the part of `V'` across `V` is `wV`, so `H' = wH`. This moves the whole mean, which section 6 failed to do.
* From `h²(1+c²) ≤ |V|²` follows `|X| ≤ |V|²/(rh) ≤ 27.3`.
* My bounds: `‖DX‖ ≤ 34` (text 1000), `|∇χ| ≤ 4800` (text `2·10⁶`), `|div Y| ≤ 1.4·10⁵` (text `10⁹`), `|YS| ≤ 0.74` (text 1). So `|F| ≤ 2β`.
* On `K`: `h ≥ 1 − 1.1·10⁻⁷` and `s_p ≤ 3.4·10⁻⁸`, so `χ = 1`. A residual forces a defect at an endpoint.
* The residual is not empty even in a perfect neighbourhood. `a ≈ −C` also has the right average (`V = (25/27)C`), with six squares bent by almost π. There `χ = 0`.
* `χ` is once continuously differentiable and `V ≠ 0` on its support, so the integration by parts is allowed.

**III.3, hard edge: right.** [P, M]
* *The factor.* `δ(θ−t) = δ(L)·2u(1+u²)b²`. Right.
* *`p ≥ r/4`.* Level density at most `1/(πrp) ≤ 928`. With the factor, the density of the angle is at most about `1860t`.
* *`p < r/4`.* `|a_⊥| < 0.251`, `|∂_ρb| < 0.26`, one root for each ray, slope at least `ρ`. Density of the angle at most about `5.2·10⁴t²` for both charts together.
* So `10⁶` has a room of more than `10¹⁴` for `t ≤ 10⁻¹²`. Measured `P(θ<t)/t²` against the bound `1/(πrp)`: 400 of 928 at `p = r/4`, 336 of 464 at `p = r/2`, 196 of 232 at `p = r` (`own/shell.py`).
* *Continuity.* The equation for the end points contains a square root on one side and a linear function on the other, so it is never an identity. Dominated convergence works, also as `C` moves.
* *The limit.* `k_ε'` tends to `k'` plus a mass at `100τ`. The bound `10¹⁰τ^{−4}` does not depend on `ε`. The derivatives of `𝒵_ε` converge boundedly to continuous functions, so these are the derivatives of `𝒵`.
* *Two faces.* The two axial links occur in different squares and different averages. So both steps can be done at once.

**III.4, Theorem K for the changed law: right.** [P] This is the step with the most content. I went through Lemmas 1 to 4 again.
* *Invisible on `K`.* `p = k + (1−χ)|k̇_ε| = k` as soon as both end blocks and the face are in `K`. If an endpoint is a defect of `γ`, the pair, its 27 links and its squares lie in `γ̄`. So `p` belongs to `a(γ̂)`, and no free group and no other cluster sees it. The support and the based gauge invariance do not change.
* *Lemma 1, above.* First compare the action. After that nothing but the kernels depends on the inner links. Then integrate the axial link of a selected face first: at most `sup k + 10¹⁰τ^{−4}`, for every value of the other links. No other kernel contains this link. If both faces touch `γ`, there are two different axial links.
* *Lemma 1, below.* The repaired fields lie in `K`, so `p = k` there. Selected faces elsewhere keep `v_f`, or are frozen and cancel.
* *The price.* At most `4000023.1` in the exponent for each face, `8.0·10⁶` in all. My reserve at `9²³` is `4.95·10⁹`. It grows with `β`. The same `q` holds.
* *Lemmas 2, 3, 4.* They use only the free groups, where nothing changed, and `q`. The altered factors `a` cancel in the quotient. The constants are the same.

**III.5, formulas and constant: right.** [P]
* `|D| ≤ 2β` and `0 ≤ B ≤ 1` hold pointwise, and both depend on the pair only. `BB' = 1` unless one of four blocks is a defect, so `P ≥ 1 − 8q`.
* The numerator is exactly `δ₁E[BB'] + D̄D̄'δ₂ − δ₃E[BD'] − D̄B̄'δ₄`, with `δ` the four covariances. Each part is at most `4β²H`. So the sum is at most `16β²H`, and with `P^{−2} ≤ 4` at most `64β²H`.

**A shorter proof, sketch.** [P for the steps named, not written out in full]
Take the kernel `κ = const·(e^{−|v|²/2τ²} − e^{−5000})` for `|v| ≤ 100τ`. It has no jump, and `|k̇| ≤ 8τ^{−4}` holds pointwise. Then III.3, `ε` and `k_ε` are not needed: put `p = k + (1−χ)|k̇|` at once.
Theorem K holds for this kernel with the same constants. Its second derivative is at least `1/τ²`. The ratio `sup κ/∫_{|v|≤a}κ` is as before. The upper bound 300 is used for mixed derivatives only, and `κ` belongs to one group. The theorem on the random walk is used on `|v| ≤ (100−δ)τ`, then `δ → 0`.
The price: the definition of the step changes by a relative `e^{−5000}`. For the kernel of Draft 10 itself step 3 is needed.

## Part II, the six points

1. *Membership in the chart:* right and needed as a definition (finding 4). The factor nine follows.
2. *Product conditional law:* right. The remark on the outer edge of the collar is the useful part; not in the text.
3. *Repair at fixed clusters:* right. Already in the text, except that only the outer groups have to be one to one.
4. *Rims:* right. The bound 2 up to the distance 7 closes finding 3. "Only where the weight is positive" is a good precision.
5. *Gas inequality:* right. The line with `tanh` is needed (finding 5). The rest is in the text.
6. *Constants:* right. I have the same: 3.41 and 602.1.

## What I derived, and my numbers

*Lemma 1.* The left side is the weight of all fields with the defects `γ` outside `Γ̄`, divided by `Z(Γ)`. All outer groups are in `K`; shrinking keeps them there. All blocks up to 3000 from `γ` are no defects, and the cut is at 1500. Cost at a square is bounded by curls of squares that do not touch `γ`, so the full action of the bent squares is a gain. [P]
*Lemma 2.* The quotient is `Z(Γγγ')Z(Γ)/(Z(Γγ)Z(Γγ'))`, and the average is over a product of two weights. Replacing defects by 0 in the mixed derivative is allowed. [P]
*Lemma 4.* I sorted `LF(Γ∪γ̂) − LF(Γ)` term by term. Both suprema run over `w > 0`, and both generators stay there. The bound `cW_γe^{−t/2}` solves the integral equation with equality; positivity of the kernel gives the comparison. The limit `t → ∞` goes through `∅`. [P]
*Section 5.* Diameters, `k ≤ e^k`, the exchange of 1/24 and 1/25 and the sum over `Z⁴` are right. `n` enters only through the sum over `B`. Small tori and overlaps with clusters are harmless. [P]

| Quantity | Draft | Mine | |
|---|---|---|---|
| paths of a face, mean and longest length, weight of a crossing link | 10473, 635/81, 11, 1/27 | the same, four directions | [C] |
| mean on internal links is a gradient | used | true, both blocks, four directions | [C] |
| the three inequalities, best constants | 0.5025, 1.25, ratio 1 | 0.5000, 1.2215, 0.983 | [M] |
| share of the action that the weights cost | 0.442 | 0.410 | [P] |
| gain; Jacobian | 4.21·10¹⁰; 7.4·10⁹ | 4.326·10¹⁰; 7.405·10⁹ | [P] |
| densities and block | 1.5·10⁸ | 1.56·10⁸ | [P] |
| left; needed at `9²³` | 3.45·10¹⁰; 2.954·10¹⁰ | 3.569·10¹⁰; 2.954·10¹⁰ | [P] |
| left / needed for larger `β` | grows | 1.21, 1.44, 1.47 at `9²³`, `9²⁴`, `9²⁶` | [P] |
| cost of the cut / gain | < 10⁻⁵ | 2.0·10⁻⁶ | [P] |
| floor on `K` at the rate 1/24 | 0.122 | 0.1258 | [P] |
| ball of radius 3; blocks in a mixed term | 129; from the distance 1 on | 129; distances 1 to 4 | [C] |
| Lemma 2; Lemma 3; first term | 4; 604; 1.07·10⁵ | 3.409; 602.06; 1.0633·10⁵ | [P] |
| bracket at `d = 290`, `d = 291` | trivial; not trivial | 1.008; 0.969 | [P] |

## Silent choices: where I looked

* Second block of a face turned by `C_f`: constant in the block, harmless for the gradient identity and for (c). [P]
* Which end carries `h`: finding 4. Left or right derivative in `C_f`: in the replacement `V` and `C_f` turn from the same side. [P, M]
* The four directions of a face and the eight faces of a block: counted separately. [C]
* All 54 corner squares have the angle `2.6·10⁻⁴` in both programs, and so have all others: safe. [P]
* `s_f''` at face squares: finding 6.

## Programs

* *Read completely:* `gas147.py`, `own147.py`, `test_gas.py`, `toy_gas.py`, `rotation.py`, `ym4_draft10_face_check.py`, `full144.py`, `own144.py`, `decay146.py`. Of `own146.py` the first 150 lines.
* *Run in a private copy:* `test_gas.py`. Both accept, outputs as stored, eight numbers agree, 22 of 22 damages noticed (`test_gas.log`).
* The changes that the two programs make in their child programs are the right ones: the walls of `K` replace the links near good blocks, the angle `2.6·10⁻⁴` enters the costs, and the bent square keeps the angle `10⁻⁵`, divided by nine.
* *Steps missing in both:* Lemma 3 at the distances 3 and 4, the line for `A`, everything in section 3. No number is wrong because of this.
* My programs: `work/own`. The two checks of the rotation (author, outside) are right as far as they go.

## Numerical tests (floating point, not evidence)

| Test | Outcome |
|---|---|
| Theorem K's argument in a chain of 8 spins with rare defects, all sums exact (`toyK.py`): clusters with values, `λ`, `ρ`, `A`, `Φ`, `Ψ` | the decomposition of section 5 holds to rounding. The logarithm of Lemma 2 falls by a constant factor per site (0.037, 0.0054, 0.00079, 0.00012). Lemma 4 holds, quotient at most 0.71 |
| the same, 10 random chains of 7 spins | quotient at most 0.86 |
| `D_aH[X] = wH`, `a·X = 0` at random points | to `4·10⁻¹⁰` and `10⁻¹⁵` |
| derivative of `∫k e^{−βS}da` in `C`, hard edge with a large jump, against `∫F k e^{−βS}da`, near branch | equal to `1.2·10⁻⁶` in 10 cases |
| `test_gas.py` criterion with 11 damages of mine | 8 not noticed |

In two earlier settings of the third and fourth test the kernel reached the rim of the image of `a`, and my quadrature was useless there (once off by 70 per cent, before that not defined). I then moved the kernel away from the rim. The rim is the fold that step 3 treats.

## Not checked

* Theorem K and Corollary L as statements about the SU(2) integral. Only their parts and a toy model were tested.
* Reviews 131 to 141; Review 142 outside section 7; the first bound of a crossing link in Review 143.
* The densities `13u_B` and `u_f/10` of Review 144. I used them.
* The Proposition of Draft 9 beyond my own evaluation of its table at the rate 1/24.
* The proofs of Brascamp–Lieb and of the theorem of Bubeck, Eldan and Lehec.
* `test_decay.py` and `test_full.py` were not run.
* Part IV: I followed the estimates and got 437400 for a block and at most 60386 for a face, as the text allows. Measured: `‖M₀⁻¹‖ = 3.43`, below `√20`. I did not test the second derivatives numerically.
* The sketch of the shorter proof is not a written proof.

# Second look, 2 January 2027

Same reader, same limits: an AI of the same kind as the author. I read the second version of Draft 10 by diff, derived the new section 6, and ran the two changed programs. Labels as above. New programs: `own2/edge.py`, `own2/step5.py`.

| Item | Verdict |
|---|---|
| Section 6, steps 1 and 2 | Correct as stated [P] |
| Step 3, the edge in closed form | Correct as stated [P, M] |
| Step 4, price `10⁶ + 3` for each face | Correct as stated [P] |
| Step 5, fixed `ε`, limit at the end | Correct as stated [P, M]. One line on uniformity would help (remark 1) |
| Corollary L, the inequality for the mixed difference | **Correct as stated**, given Theorem K [P] |
| Corollary L, the sentence on the mixed second derivative | Correct where this derivative exists; existence is no longer shown (remark 2) |
| Section 3: face in `K`, coordinates at a defect, outer edge | Correct. One word is ambiguous (remark 3) |
| Lemma 1, cancellation | Correct. With the draft's own sums the cost without it is 0.617 [C], so "above 0.5" is true |
| Lemma 3, distance at least 8 | Correct. Mixed terms reach only to the distance 4 |
| Section 5, `tanh` line | Correct |
| `gas147.py` part 5 and its counterpart | Correct arithmetic; some inputs are typed in (remark 4) |

**I found no remaining gap in Theorem K or in the inequality of Corollary L.**

**Your three questions**
1. *Step 3.* Right. The density `ub²/(πpr)` follows from `2ub²du = 2pry dc` with `c` uniform. I derived all cases. For `u ≤ p` the set lies in `|ry − p| < u`. For `p < u` it lies in `|ry − ub| < p`, and `ub` changes with `y` by less than `0.3ur`; both give the length `2.01·min(u,p)/r`. The closed form agrees with my Monte Carlo at five points. The largest values I found are `36u` (allowed `1900u`) and `23201u²` (allowed `54000u²`). `sup κ·τ³ = 1.2533`, so `τ⁻³ ≤ sup κ ≤ 2τ⁻³`. "Every small `ε`" has to mean `ε ≤ 10τ`; then `(100τ−ε)²/2τ² ≥ 4050`.
2. *Step 5.* Right, and better than the version I read first. At fixed `ε` all four formulas are exact, because `k_ε` is continuously differentiable. `|D| ≤ 0.074β` holds although `k̇_ε` grows like `1/ε`, because `p` contains it. The derivative at a field between `C` and `C^{s,s'}` is the same derivative with this field as the base, with its own `ν`. Then only `𝒵_ε → 𝒵` at four fields is needed. I tested the formula `∂∫k_ε = ∫[Fk_ε + (1−χ)k̇_ε]` with both branches and with `χ` falling inside the support: equal to `2·10⁻⁵`.
3. *Step 4.* Right. The loss is `log(1 + 10τ⁻⁴/sup κ) ≤ 10⁶ + 2.4`. After both faces `3.4498·10¹⁰` is left, and `2.9543·10¹⁰` is needed.

**Remarks. None of them changes a number.**
1. *Uniformity in step 5.* "For small `ε`" has to hold for all fields of the rectangle at once. It does: where no endpoint is a defect, `p = k`. So the shell of one face has at most the weight `ε·sup κ·(sup κ + 10τ⁻⁴)·(sup κ)^{m−2}/𝒵`, `m` the number of faces. `𝒵` is continuous and positive on the closed rectangle, hence bounded below. Where an endpoint is a defect, use `8q`; this does not depend on `ε`. Say both, because on defects the weight of the shell does not vanish with `ε`.
2. *"So the mixed second derivative … is at most".* The inequality bounds it where it exists. Existence was a result of the limit in the outside text, which this version does not carry out. Write "wherever it exists", or "every limit of the difference quotient". Also define "the fields between": all `C^{σ,σ'}` with `σ` between 0 and `s` and `σ'` between 0 and `s'`.
3. *Section 3.* "after the `h` of the other block, if that is in `K`, has been taken off": a defect can also be in `K`. Write "if that is no defect". Both readings work, since the raw links of the defect fix its `h`.
4. *Programs.* Typed in, not computed, in both: `sup κ ≤ 2τ⁻³`, `10τ⁻⁴`, `10⁶ + 3`, 3000 for `div X`. All are safe; I get `1.2533τ⁻³`, `0.77τ⁻⁴`, `10⁶ + 2.4` and about 100. A comment in `gas147.py` says `8/tau`, the text has `10/τ`.
5. *Letters.* `p` is a length in step 3, a weight in step 4 and a square in `s_p`.
6. *Title.* "the blocked action is local" has no hypotheses. Proved is a weak coupling of two far coarse links, over nearly flat `C`, for `β ≥ 9²³`. The list "What this is not" says it correctly; the title should too. The number 1460 is right (1459.0 at `9²³`) and grows like `25 log β`.

**Programs, what I could and could not run.** Both new programs stop here at the digest, because they expect newer versions of `decay146.py` and `own146.py` that are not in my folder. With the digests of the versions I have (changed in a private copy, `work/copy2`) both accept: force 0.0732, constant 2362, exponents 157, 277, 206, 217 against 159, 278, 207, 218, cut 17513546559552 squares in both.
**Not checked:** the new versions of the two programs of Draft 9; the new `test_gas.py` ("sixteen common numbers", "35 damaged copies"); Corollary L as a statement about the integral.
