# Second reading of Draft 7 (Theorem F), 1 January 2027

This is a reading by an AI of the same kind as the author. It is not a human review and not an external review.
"Proved" = I derived it on paper. "Checked by program" = exact program of the draft, read and run by me. "Measured" = my floating point, not evidence.

## Verdict

| Item | Verdict |
|---|---|
| **Theorem F** | **Correct as stated.** I found no false estimate that enters it. All numbers survive. |
| **Proposition** (section 3) | Correct after a repair of its wording: the hypotheses `κ ≠ 0`, `η ≤ 10⁻¹¹` and "squares of `C` at most 3·10⁻⁹" are missing (finding 3). |
| **Corollary** | Correct as stated. |
| Section 2 (coordinates, formula (1)) | Correct. "Unique" has to read "unique among small shifts". |
| Section 4 (three inequalities) | Correct. The proof of (a) without a computer is correct. |
| Section 5 (repair) | Correct after two repairs of the text: one false sentence (finding 1), one formula that is wrong if read literally (finding 2). The programs do both correctly. |
| Section 6 (proof of Theorem F) | Correct. Three steps are too short (finding 6). |
| Limits ("What this is not") | Honest, but one limit is missing (finding 7). |

It rests on Draft 6 (Lemma 1, Lemma 2, the frames, the identity). I derived again what is used here; see "Not checked".

## Findings, most serious first

**1. Section 5, squares that touch `Y`: a false sentence. Numbers survive.**
"The constants of (2) are large enough to cover the first term" is false for face squares.
Needed: `0.55 r² = 4.49·10⁻⁴`. Constant in (2): `(3/2)(e^{r/2}−1)² = 3.11·10⁻⁴`. At corners it is true (`1.26·10⁻³`).
Both programs silently use the larger number (`cf = max(...)`, `side = max(...)`), so 0.424 is right. The text does not say so.
*Repair:* either say that `0.55r²` replaces the constant at faces, or use this: in a face square that touches `Y` the two crossing links carry the same `s_f` and `C_f` and cancel exactly, and the internal link in `Y` is 1.
So the angle is exactly `(1−e^{−r})|b|` for one link, the action at most `½r²|b|²= 4.1·10⁻⁴|b|²`, and after `(Σ₄√q)² ≤ 4Σq` formula (2) offers `1.24·10⁻³e^{−r/2}|b|²`.

**2. Section 5, `θ̄² ≤ 1.001(δ₁² + θ̄N/4)`: `N` is not defined there. Numbers survive.**
It must be the bracket `(Σ₄ velocities)² + Σ|s_f''|` **without** `sin θ̄`. Read with the `N_p` defined one line above, the inequality does not follow and would give a `θ̄` that is too small.
Derivation: `φ(λ) ≤ max(φ(0),φ(1)) + N_p/8` with `N_p = sin θ̄·[…]`. The programs use the bracket. *Repair:* name the bracket `M_p`.

**3. Proposition: missing hypotheses.** "Let `W` have the bad set `Y`" is not enough. Without `κ ≠ 0` the crossing links between good blocks are not bounded, `v_f` is not small and `W'` is not defined. Section 6 uses it only where they hold.

**4. `test_full.py` does not notice some missing steps.** The tolerance is 1 per cent of the exponent, which is larger than several whole terms.
I tried 15 damages of my own with the draft's own criterion. Ten were noticed. Five were not:

| Program | Left out | Size of the term |
|---|---|---|
| both | cost of the smallest `η` (`3·10⁶` per face) | 2.4·10⁷ |
| both | change of the densities (`13u_B`, `u_f/10`) | 3.1 to 3.2·10⁸ |
| `full144.py` | term `864·5.5ε₀²` | 4·10⁻¹⁴ in `t'`; the output does not even change |

So the sentence "all are refused or move a number away" is true for the 28 chosen copies only. *Repair:* print and compare densities and the inner cost in both programs, and compare the exponent to 1 part in 1000.
The terms themselves are present and correct in both programs.

**5. `full144.py`, `positive()`: the reason given for the rounding is false. The result stands.**
The comment says each step changes an entry by at most 2. The error is `|s|/F + 1`, and entries of size `64F` and more occur: I found up to 77.
Needed from the diagonal: up to `n²·77 ≈ 1.6·10⁷` units for `n = 459`; taken: `4n² = 8.4·10⁵`.
Harmless, because the unit is `2⁻⁸⁰` and the pivots are larger than 0.1, and because `own144.py` proves the same inequalities by an exact product. *Repair:* take off `400n²`.

**6. Section 6: three short steps.**
* *Domain.* "Every field has outer coordinates" has to become a fixed set `𝒟` of outer coordinates over which both integrals run. Take: `|b| ≤ 0.00054`, `|b_cross| ≤ 0.00225`, `|v| ≤ η`, and angles at most `δ₁` on all squares with `T(p)∩Y = ∅`. It contains the coordinates of every `W` in question, it is measurable, and section 5 uses nothing else about the outer part.
* *Gauge.* `h` at the rim of an outer block also multiplies the inner crossing links. This is harmless, because these have Haar measure. It should be said.
* "Their action is that of `W'` up to `1/β`" is meant **per bad block**. I get less than `10⁻³/β` per bad block.

**7. A limit that is missing.** Theorem F is not connected with the cut-off measures of Draft 5 and Review 142.
Those live on `Ω` or `K` around a *constrained stationary* background whose existence is assumed, and with *exactly* fixed averages. Here the comparison field is not stationary and the averages are smeared.
So nothing says yet that the full measure has the free energy **of those measures**, and no decay carries over. Also, the title should say "for a nearly flat coarse field".
On the size of `C`: my estimate for the Gaussian lattice field (measured) gives a typical coarse square of about `0.65·10⁻⁹` at `β = 9¹⁹`, and a probability of about `7·10⁻¹⁴` per square to exceed `3·10⁻⁹`. So the draft's sentence on this point is fair, rather pessimistic.

**8. Section 7: "below 2 per cent of the bounds (1)" holds for the author's fields only.** By gradient ascent I reach 31 per cent (`s'`), 52 per cent (`s''`) and 12 per cent (`s`). The bounds hold; the room is a factor 2 to 8, not 50. Likewise the change "about −1.07" goes down to −1.03.

**9. Section 5: `e^{2r}` is used without a reason.** It is enough and it is needed. Proof: every curl that bounds a cost at `p` belongs to an outer block of `T(p)` or to a face between two of them, so its weight is at least `e^{−r·max d}`.
For good squares the cost has weight `e^{−r(min+max)/2}`, and `max − min ≤ 2`: ratio at most `e^{r}`. For squares that touch `Y` the cost has weight 1 and `max d ≤ 2`: ratio at most `e^{2r}`. Both values occur (checked on tori).

**10. Trifles.**
* Section 2: "the solution is unique" holds only among shifts that keep the path lengths small.
* "costs ≤ 0.424": the first program proves 0.424063, only the second (0.4238) proves 0.424.
* `N` is used for blocks and for the bracket of finding 2.

## The points of section 9 of the draft

1. *Coordinates near good blocks that touch `Y`:* yes. A square with `T(p) = {B}` is owned by `B`; a square between two good blocks is owned by one of them. So all 216 and 486 squares needed have angles at most `δ₁`, whatever happens in `Y`. Brouwer's argument and Lemma 1 use no other square.
2. *Formula (1) with different factors:* correct. The identity needs only that the divergence vanishes in each block separately; a factor per block and the constant turn `Ad(C_f)` of the second block keep this. Convention: `|AYB − Y| ≤ (|a|+|b|)|Y|` for unit quaternions, so the bound is `K`, not `2K`. The factor 2 of `Ad` appears only in `[x,y]`, `|[x,y]| ≤ 2|x||y|`, and is in `(Σ₄)²`.
3. *Formula (2):* correct. `φ` depends on the blocks of `T(p)` and the faces between them only. At `λ = 0` the shift is `s_f = v_f`, so a face square is exactly 1 and a corner has at most `3·10⁻⁹ + 4η`.
   `φ'' = |ξ|²cos θ + ξ'·Im P`; the diagonal terms of `(Σ₄)²` cover the self-term of a crossing link, which is of size `|X||X'|²`. The factors `1+u/2`, `3/4`, `3/2` are right.
4. *Weights:* finding 9.
5. *Inner links and lower bound:* correct. `vol(η)^{−n}`, `n` the number of inner faces, stands on both sides and cancels. What stays is the volume of `|v| ≤ min(η, 1/(10⁴β))`. From above one needs only that every field has coordinates; injectivity is needed from below only, and there all `b` are small, so the contraction applies.
6. *Small tori:* correct for three blocks per direction. Kinds 216, 216, 54; 864 squares at a block; the four blocks of a corner are different. Sums over a torus are at most those over `Z⁴`: lift every block, and every face by its nearer block.

`Y` = all blocks is covered too. `β > 9¹⁹`: `t − t' = 5.45·10⁻⁸` against `1/(3·10⁷) = 3.33·10⁻⁸`, and the rest grows like `1056 log β`. So `q` is right for **all** `β ≥ 9¹⁹`.

## My constants

| Quantity | Draft | Mine |
|---|---|---|
| (a), best constant | 100/199 = 0.5025 | 0.5000 (proved and measured) |
| (b), best constant | 1.25 | 1.2215 (measured) |
| (c), left side / right side, worst field | ≤ 1 | 0.983 (measured) |
| Lemma 1: inside; crossing, k = 0…3 | 3/2; 3, 4, 5, 6 | the same (linear program) |
| `E|P|`, `E|P|²`, longest path | 635/81, 5321/81, 11 | the same |
| largest link inside, crossing | 0.00054, 0.00225 | 0.000539, 0.002216 (own rough start `30δ`) |
| `K` | 0.0078 | 0.00760 |
| `θ̄` | 0.00041 | 0.000402 |
| load of an internal link, eight faces | (program) | 7.84 |
| factor from curl to angle | 1.04 | 1.036 |
| share of the costs | 0.424 | 0.398 (finer in `k`) |
| `t`, `t'` | 6.377·10⁻⁸, 9.3·10⁻⁹ | 6.3776·10⁻⁸, 9.253·10⁻⁹ |
| largest square of `W'` | 0.00070 | 0.00065 |
| `Σu_B` per bad block | 2.41·10⁷ | 2.4017·10⁷ (also by direct count) |
| Jacobian | 1.805·10¹⁰ | 1.8047·10¹⁰ (also by direct count) |
| density of a block per unit weight | 13 | 0.14 |
| density of a face per unit weight | 1/10 | below 0.05 on paper; 10⁻⁴ measured |
| exponent at `9¹⁹` | 5.52·10¹⁰ | 5.526·10¹⁰ |

*Proof of (a), checked.* On fields without divergence `curlᵀcurl` is the sum of the four path Laplacians. A mode with only one nonzero eigenvalue has one component and is a gradient, hence 0. So at least two eigenvalues are at least 1. The value 2 occurs six times, once per plane.

## Programs

I derived the argument before I opened them. I read `full144.py`, `own144.py`, `test_full.py` and `cover143.py` completely.
Every formula of sections 5 and 6 is in both, with upper bounds rounded up and lower bounds down. Apart from findings 1, 2, 4 and 5 I found no difference to the text and **no step that is missing in both**.
`test_full.py`, run in a private copy: both accept, nine numbers agree, 28 of 28 damaged copies noticed, 173 seconds (`test_full.log`; my own damages: `damage.log`). The private copy is deleted, so `damage.py` needs a new copy of `draft/search` in `work/copy` to run again.

## Numerical tests (floating point, not evidence)

Own code (`su2.py`, `geom.py` and the `t_*.py` files), torus with 3 blocks per direction, `C` in a random gauge, rate 1/35.

| Test | Outcome |
|---|---|
| Coverage: 8 fields not built from the coordinates, random gauge, one or three bad blocks with Haar random links; own gauge fixing | always found; inside at most 0.00017, crossing at most 0.00034; `|v| = η`; divergence 10⁻¹⁵ |
| Extremal one-colour fields from the linear program, in SU(2) | 1.50000, 3.00000 and 6.00000 times `δ₁`: inside 0.000536, crossing 0.002143 |
| Formula (1), gradient ascent, groups with different speeds, all 10473 paths | 0.31, 0.52 and 0.12 of the bounds |
| Formula (2), ascent for single squares (inside, face, corner; one and two bad blocks) | left side at most 0.04 of the right side |
| Proposition without any credit for `Y`, ascent: tiny fields against the curvature of `C` | at most 0.023 of the allowed increase |
| The same at the largest allowed size: random, near `Y`, smooth with three colours | saved at least 1.028 `Σu_p s_p` (the proof: 0.076) |
| Linear problem, smallest saved share of all fields, 2 and 3 blocks per direction | 1.027 |
| `worst.py` of the draft, 2 blocks per direction | 1.000, 1.000, 0.602, −0.259 at the rates 1/35, 0.4, 0.7, 1.0, as the draft says |

**No field violates (1), (2), the Proposition or the coverage.**
Limits of these tests: 70 to 300 steps of ascent, so the maxima are lower bounds. A first, longer run for formula (2) was stopped by a time limit; the table gives the shorter run.
In the coverage test the averages of the faces at a wild block were not fixed. The proof uses only `κ ≤ 1/vol(η)` there.

## Not checked

* Reviews 131 to 142 and Draft 5: used for definitions only.
* Draft 6: I derived Lemma 2, step 2 and step 3, and checked Lemma 1, the identity and the sums 4.7512 and 5.3655 by my own code. I did not derive the constant 15.5 for the first bound of a crossing link; my rough value 30 gives the same end result.
* The sentence that the range from the strong side ends at 0.93.
* `repair_test.py` and `shift_test.py` were read in part and not run.
* The theorem as a statement about integrals was not tested numerically; only its ingredients were.
