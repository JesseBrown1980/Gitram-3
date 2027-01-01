# Second reading of Draft 5 (all links at once, decay of correlations), 1 January 2027

I am an AI of the same kind as the author. **This is not a human review and not an external review.** Shared blind spots are possible.
Labels: **[D]** derived by me, **[E]** whole-number program run again, **[F]** own floating-point calculation (no proof), **[R]** only read.
Nothing outside `work/` was changed. My programs are in `work/`.

## 1. Verdicts

| Part | Verdict |
|---|---|
| **Theorem A** (moved walls) | **correct as stated** [D][E] |
| **Theorem B, 1 and 2** (good regions, free energy) | **the statement is correct** [D][E]. The proof in section 4 as written does not give the table; named repair in finding 1 |
| **Theorem B, 3** (separated bad members) | **correct as stated** [D][F]. I attacked this most and found no gap |
| **Theorem C** (decay on a product set) | **correct as stated** [D][E][F], relying on Bubeck-Eldan-Lehec, which I know only from memory (no network). Wording repairs in findings 9 and 10 |
| **Theorem D** (`K` holds almost everything) | **correct as stated** [D][E][F]. One test is missing in the second program (finding 4) |

**I found no false estimate in a theorem and no counterexample.** I did find: one proof step that does not give the printed numbers, one false sentence, one claim that holds only for a special weight, a test that misses all the damages I tried, and an important limit that is not stated.
All of this stands on Reviews 131, 135, 137, 139, 140 and 141, which I read but did not check again as a whole.

## 2. Findings, by importance

**1. Section 4: the argument as written does not give the table of Theorem B.** [F]
*Place.* "By Theorem A the average of member `i` is at most `m` times its bound", with `m = 1/15` and `1/20` from section 3.
*Why wrong.* With these `m` and formula (1) most entries of the table are missed:

| `κ` | `e_ℓ` table / with `m` | `e_p` table / with `m` | `e_□` table / with `m` |
|---|---|---|---|
| 4/5 | 1.1e-6 / 1.10e-6 | 4e-7 / **5.9e-7** | 7e-5 / **9.6e-5** |
| 17/20 | 9e-8 / **9.2e-8** | 3e-8 / **4.8e-8** | 6e-6 / **7.7e-6** |
| 9/10 | 6e-9 / **6.3e-9** | 2e-9 / **3.2e-9** | 4e-7 / **5.2e-7** |
| 19/20 | 4e-10 / 3.6e-10 | 1e-10 / **1.8e-10** | 2e-8 / **2.9e-8** |

The worst square kind is `f2` (constant 1.625, average 0.038), not the kind with the largest average (`k2`).
*The programs do it right:* they use the average of each of the 17 kinds from the closing program.
*Repair.* State in Theorem A, or at the end of section 3, that the averages by kind (list printed by `joint142.py`) hold for every `Ω_s`. In section 4 write "the average of its kind". Section 5 refers to "`t_p` as in section 4" and is repaired with it.

**2. An important limit is not stated: between `9⁷` and `9¹⁰` nothing says that the sets of Theorem C carry any mass.** [D][F]
*Place.* "What this is not"; Theorem C has `β ≥ 9⁷`, Theorem D has `β ≥ 9¹⁰`.
*Why it matters.* At `9⁷` the wall 1/820 is only 1.8 proved standard deviations of a crossing link (constant 2.175 at 1/820), and the wall 1/1700 for `x_ℓ` is 0.47 of the proved ones (constant 2.748²). Even with the largest covariance of a crossing link at the flat field (0.271/β) the second wall is at about 2.5 standard deviations. So at the target coupling one has to expect (estimate, not proved) that `K` of section 8 cuts off a fixed share of the mass in **every** block, and that its free energy is not close to that of `ν`. In `β`, Theorem D is a factor 729 above the target.
*Repair.* One more item in "What this is not". Also repeat "angles at most 1/3000, existence of `U` assumed" in the sentence "So for `β ≥ 9¹⁰` ...", which now reads as if it needed only `β`.

**3. `test_joint.py` does not compare the main number of the two decay programs.** [E]
*Place.* `test_joint.py`, function `numbers` and the criterion "refused or differs from the other program".
*What happens.* I tried 22 damages of my own (`mydam.py`). **All 22 run through and none is noticed by the criterion of the test.** 14 change the output, so the frozen outputs would show them for the stored files; 8 leave it unchanged. Examples in `decay142.py`: corners with the small weight (0.196), `c_f` left out of `|w|` (0.117), `y'` left out (0.475), face weight a quarter (0.413).
*Repair.* Require that the loss printed by `decay142.py` lies between 0.48 and 0.50, the bracket that `owndecay142.py` proves. This catches these four. Let `owndecay142.py` test a tighter bracket (0.4830 and 0.4834), which also catches the lifts (0.4821). Compare the averages, the table and the sum for `K` of `joint142.py` and `own142.py` with a tolerance.
*Could one error pass both programs?* Yes: both take `2 sinh²`, the incidences 54 and 108, the two density brackets and `β/2` from the same text. I derived these separately and agree.

**4. `own142.py` does not test the densities at the walls of `Ω` in the part about `K`.** [D][E]
*Place.* The call `averages(HIGH, 1, 1, 1000, 1000)` and the line `halt(2 * 10 ** 4 * sum(ends) <= E, ...)`.
*What is missing.* The closing program is given the density `10⁻⁴` for the walls `|Φ_p| = r` and `|z_ℓ| = R`. Only the new walls of `K` are tested; the old ones, in particular **all squares**, are not. `joint142.py` tests both.
*Consequence: none.* The true value is below `4·10⁻⁶` already with eight standard deviations. But "second program for every number" is not true here.
*Repair.* Add `wall_density` at 9¹⁰ for both kinds.

**5. A false sentence in section 6: "the losses are quadratic in the size of the links".** [E]
From `X = 0.00694` to `0.00127` (factor 5.47) the two losses inside a block fall from 0.1418 to 0.0112 (factor 12.6) and from 0.0620 to 0.0113 (factor 5.47). A quadratic loss would fall by 29.9. The loss from (3) of Review 140 is linear in `X`; in the other one the gradient contains `r`, which stays 1/205.
*Repair.* "The losses fall at least linearly; the program computes them." No number changes. The floors 0.38 and 0.023 are right (section 4 below).

**6. Section 8, remark: two numbers do not fit together.** [D]
"less than `10⁻⁶`" and "`6·10⁻⁷`". The difference of the covariances is at most `6ε`, `ε = ν(outside K)`. `ε < 10⁻⁶` gives only `6·10⁻⁶`. For `N ≤ 10²⁰` the theorem gives `ε ≤ 10⁻⁷`, and then `6·10⁻⁷` is right.
*Repair.* Replace `10⁻⁶` by `10⁻⁷`.

**7. Section 9: the numerical test of (6) uses a favourable weight.** [F]
The proof needs every `φ` that changes by at most `μ` per unit of the **sum** of the coordinate distances. The draft tests `e^{μx₁}`. The weight `e^{μ(x₁+x₂+x₃+x₄)}` is also allowed and costs four times as much: 0.0087 at `μ = 1/100`, against 0.0022 (which I reproduce). At `μ = 1` the sentence "still above the floor" is true for `e^{μx₁}` (1.09 times the floor) and **false** for the diagonal weight (−38.6).
*Repair.* Give both, and restrict the sentence about `μ = 1` to one axis. Theorem C is not affected.

**8. "A factor of about five per block" is not what the printed numbers show for the second step.** [F]
0.27, 0.052, 0.0017, 0.00034, 0.000067: the factors are 5.2, **30**, 5.2, 5.1. I reproduce all five entries. *Repair.* "a factor of five or more".

**9. Section 7, two copies: three small things to say.** [D]
(a) The same step and number of steps for both chains is allowed because the theorem of Bubeck, Eldan and Lehec asks only for upper bounds of the Lipschitz constants and for the radii of `K`; take common bounds for `V` and `V − sg`, `|s| ≤ s₀`. (b) Their body contains a unit ball and the chain starts at 0: 0 is an inner point of `K`, so rescaling is enough. (c) The bound `C` may depend on the volume and on `φ`; it disappears with `h → 0` **before** `s → 0`. I had no network and quote their theorem from memory; the exact hypotheses should be checked against the paper.

**10. Section 7, the density of a face: the displayed inequality is not true as a bilinear inequality.** [D]
`|V_f|` and `det A_f` give terms `(E_PΣ|a'_w|)(E_PΣ|a'_{w'}|)`. They are not below `E_P(Σ|a'_w|)(Σ|a'_{w'}|)` for all pairs, only for `w = w'`. The draft says so in brackets, but the definition of `B_q` asks for the bilinear bound, and the step with `u = η + (cosh ψ − 1)η` uses it.
*Repair.* Define `B_q` with the product of the two means (nonnegative coefficients), do the `cosh` and `sinh` step, and compare the quadratic forms only at the end. No number changes.

**11. Smaller points.**
* Title: "correlations that decay" holds for a measure cut off at a product set. Add "for a cut-off measure".
* `d` in Theorem C is the distance between **groups**. A component of a crossing link depends on three groups (its face and both blocks), so `d` is smaller than the distance of the links. Say it next to the number 44.5.
* `joint142.py` holds `1/(1−Λ)` as a typed number "printed by `decay142.py`". It is right (`Λ = 3.0820·10⁻⁴`), but no test compares the two.
* `f` and `g` are functions of the gauge-fixed coordinates of one background. Worth one sentence.
* "beyond about 400 blocks": I get 333 to 510, depending on the kinds of the two links. Fine as it is.

## 3. What I derived, and when

I read the draft first, as the task asks, so nothing is blind in the strict sense. "Before" means: before I opened the draft's programs.

**Before the programs.**
* **A.** Uses of `Ω` in Review 141, sections 3 to 6: convex, symmetric, contains 0 (`tz ∈ Ω_s`; `V_0` even gives average 0); lower bound of `βT`; variance, exponential moments and fourth moment (Brascamp-Lieb, Prékopa) on any convex subset with the same `c`; `|z_ℓ| ≤ R` and `X`; one use of `|z| ≤ 1/173` in the lift of the closing programs; the density at the wall. All pass to `Ω_s`, for each member separately. The maxima by kind are taken over all members, so unequal walls do no harm. Moving the reading corner of `Φ_p` by a symmetry enters only the boundary term, which is bounded by the sum over four links. No circle: at a given `t` the densities use averages at the same `t`, at most `M* < 1/15, 1/20`.
* **B1, B2.** Chain of conditional probabilities: each conditional measure is `ν` on an `Ω_s` with walls at `κ` or 1. Also under `ν` restricted to any `Ω_s` (walls `min(s,κ)`).
* **B3.** (2) is one inequality for all `w` with the **same** `ξ̂(w)` in all terms. The operator norms and the 2×2 form of Review 140 enter only the constants `f_i`, `f_c` of a global inequality; afterwards its right side is a sum of nonnegative local terms. `G − D > 0` is tested by the window program. I went through `set140.py` line by line for what each constant uses:
  * `C_IN`: eight windows of the block, `ω` at the two ends, which depends on internal links of that block only;
  * `C_CR`: one window, `ω` in the two blocks, the lift row of its own face;
  * corner: `F_p²`, four windows, the lifts of four faces, `ω_c` in one of the four blocks. The corner that depends on `w` is harmless, since the bound takes the maximum over all sites;
  * the constants maximal over all links (`SC`, `SI`, `YF`, `SITE`) are numbers; for a given member they are applied to links whose windows are in `N(p)`. For a square at a face this needs all windows of both blocks, and `N(p)` has them.
  * "Separated" is strong enough: two members share a window only if their blocks are equal or neighbours.
  * The Gaussian averaging for vectors gives `(1 − λσ²)^{−3/2}` and the product of the tails (1).
* **Section 6.** (4) is a bijection with inverse `c_f = A_f(0)⁻¹Dg_f[w_cr]`, `x_f = (1−P)w_cr`; `c_f` splits by blocks because it is linear in `w_int`; `‖P‖ ≤ 1/(1−Λ)`; `‖1−P‖ = ‖P‖`; (5).
* **Section 7.** Groups of every piece: internal square, `det J` inside, block determinant (`B*` sees internal links only): one group. Two-link square, `det J` across, `|V_f|³ det A_f⁻¹`: `f, B, B'`. Corner: four faces, four blocks. Frames, `C_f`, `κ_f`, `τ` belong to `U`; the gauge condition is linear inside one block; the multiplier does not occur in `V`. **No piece depends on more than stated.** Second derivatives including mixed ones and `y''`: right. Identity and `2 sinh²σ`: right. Ranges `μ/2` and `μ`: right (a corner has diameter 2). A positive periodic vector bounds the norm on every torus: right (nonnegative symmetric matrix, invariant under translations).
* **Coupling.** Projection group by group, contraction, `β/2`, the limit `h → 0`, dual norms: right, with finding 9.
* **D.** `K` is a product; `1/1700 + 2/3200 = 0.0012132 < 1/820 = 0.0012195`; `4/820 = r`; boundary terms of the added walls; chain over 216 + 108 + 8 conditions.

**Only after opening the programs:** directions of rounding, findings 3 and 4, the typed `Λ`.

## 4. What I recomputed

| Quantity | author | mine |
|---|---|---|
| density at a wall at 4/5: link, square | 0.12, 0.07 | 0.1156, 0.0683 [F] |
| largest averages, walls at 4/5: `c3`, `k2` (first closing program with my change) | 0.0649, 0.0470 | 0.06481, 0.04695 [E] |
| one link, one square, one block beyond 4/5 | 1.01e-6, 3.3e-7, 6.7e-5 | 1.01e-6, 3.27e-7, 6.64e-5 [F] |
| beyond 17/20 | 9e-8, 3e-8, 6e-6 | 8.32e-8, 2.51e-8, 5.23e-6 [F] |
| beyond 9/10 | 6e-9, 2e-9, 4e-7 | 5.70e-9, 1.60e-9, 3.43e-7 [F] |
| beyond 19/20 | 4e-10, 1e-10, 2e-8 | 3.23e-10, 8.5e-11, 1.87e-8 [F] |
| `X`, `α`, `θ_c`, `θ_f` at 1/820 | 0.00127, 0.9897, 0.00786, 0.00767 | 0.0012689, 0.98974, 0.007856, 0.007660 [F] |
| floors 0.38, 0.023 at 1/820 (`set140.py` with one line changed) | accepted | accepted: 0.036686 · 0.001435 > 0.006385² [E] |
| **`λ`, own construction of the 324 × 324 matrix** | **0.4833** | **0.48326** [F]; corners alone 0.389, squares at faces alone 0.101, densities 8e-9 |
| one component: inside, across | 2.64, 44.5 | 2.632, 44.42 [F] |
| constants of section 8 | 2.75, 1.40 | 2.748, 1.391 [F] |
| averages at `9¹⁰` | below 1e-4 R | 6.3e-5 R [E] |
| one block outside `K` | 3.4e-28 and 1.4e-30 | 1.5e-30 [F] |

**Numerical tests, all floating point.**
* *Local bounds of section 7 on a curved background* (`curved.py`, `curved2.py`): random SU(2) links with random gauge on 2 × 2 blocks, largest angle exactly 1/360, links pushed to 1/820, the real nonlinear lift. Largest value / bound: `y'` 0.05, `y''` 0.19, second derivative of a corner square 0.999, of a square at a face 0.963, density of a face 0.07, weighted difference at a corner 0.12 and at a face 0.24. Never exceeded. The bound for one square is sharp.
* *Inequality (2)* with the real window matrix `G` of Review 140 at the flat field (`gmat.py`, `test2.py`): lowest eigenvalue of `T` minus all windows minus all corner squares on the slice, over 15 momenta: **0.132**, at least 0 needed.
* *Section 5*: one internal link in every second block (separated, every window used once): at most 0.922 of the constant.
* *(6) at the flat field* (`flat.py`, `axis.py`): see finding 7. Lowest eigenvalue 4.93 times the floor.

**The author's test** (copy in `work/prog`, two workers in place of four to respect the limit on processes): all four programs accept, outputs as stored, 19 damages refused, 3 differ, failures 0, 2 min 46 s. As the draft says.

**The programs compute what the text says.** Folding modulo the block, 54 and 108 incidences, 54 + 216 squares, `1/√floor` on both sides, `27X/α`, `2 sinh²` from above: right, and all roundings I followed go the safe way. What is cut off from `set140.py` and `own140.py` is the constants of single links and squares and the test of eight standard deviations. That test fails for links at 1/820, and it is not needed there. All conditions that matter (lift, angles, multiplier, the eleven conditions, injectivity, block operator, floors) stand before the cut and run again.

## 5. What I did NOT check

* Reviews 131, 135, 137, 139, 140 and 141 themselves, beyond reading and the points above. In particular the second-order allowances of Review 131, and the sums over the witnesses of Review 141: I used the frozen outputs.
* The splittings of the window table (I took them as accepted when I built `G`).
* The texts of Bubeck-Eldan-Lehec, Brascamp-Lieb, Kato and Szyld (no network).
* The averages on sets with moved walls by simulation.
* Inequalities (2) and (6) as a whole on a curved background; only the local pieces there, the whole only at the flat field.
* The three programs in `exploration/`; I reproduced their numbers with my own code but did not read them.
* The damages that I tried are mine alone, 22 in number; no systematic search.
