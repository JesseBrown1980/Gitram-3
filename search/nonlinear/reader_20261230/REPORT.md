# Referee report on DRAFT-2 (every small field, radius 1/1100)

30 December 2026. I am an AI. This is not a human review and not an external review.
I made my derivations and my own code first. I opened `lab/` only afterwards.
Labels: **[D]** derived again, **[E]** recomputed exactly, **[F]** tested in floating point (no proof), **[R]** only read.

## 1. Verdicts

| Statement | Verdict |
|---|---|
| **Theorem 1** | **Correct after listed repairs** (findings 3 and 4). It stands on the proof of Review 131, sections 3 to 5, with the certificate of Review 134. |
| **Theorem 2** | **Correct after listed repairs** (findings 3 and 4, both short). Radius 1/1100, floors 1/100 and 1/1000 and every constant survive unchanged. |
| **Theorem 3** | **Correct after listed repairs. As written the density is false**: a factor `Π_f \|V_f\|³` is missing (finding 1). One step of the injectivity proof is invalid as written (finding 2). After repair 182 becomes 239. The constants 3/4, 9/10, `β ≥ 10⁶` and both covariance bounds survive. |

No counterexample to Theorem 1 or 2 was found. The smallest quotients found are 42 (Theorem 1) and 177 (Theorem 2) times the bound.

## 2. Findings, by weight

### Finding 1. Theorem 3: the density lacks the factor `Π_f |V_f|³`. The formula is false for the blocking map

* **Place.** Section 5, "Density", and Theorem 3.
* **What is wrong.** The averages of the blocking map (VOL14-C) are `V_f/|V_f|` in SU(2). On the fibre `V_f = |V_f| C_f`, so the variation of the average is `Dg_f/|V_f|`. Its Jacobian in `y_f` is `det(A_f)/|V_f|³`. So the density of Haar measure with these averages fixed is

      𝒥 = Π_ℓ det J(a_ℓ) · Π_blocks det(B*T_U J(a)⁻¹D_W) · Π_f |V_f(W)|³ det A_f(a)⁻¹.      [D]

  The draft's formula is the one for the delta function of `g_f = Im(C_f⁻¹V_f)` with `C_f` frozen. That has the same zero set but is another measure. It is not the conditional Haar measure of a blocking step.
* **Test [F].** I computed the full Jacobian of `(z, gauge, average) → links` in dimension 2 (216 variables) and 3 (1944 variables), coarse side two. Log density relative to `z = 0`:

  | d, `\|z\|_∞` | full Jacobian | draft's formula | with `\|V_f\|³` |
  |---|---:|---:|---:|
  | 2, 0.05 | -0.05046549 | +0.01004599 | -0.05046549 |
  | 2, 0.40 | -1.69070200 | +0.39563277 | -1.69070200 |
  | 3, 0.40 | -7.01644828 | -2.61735993 | -7.01644828 |

  All other factors and exponents, `J⁻¹` in the block factor and the block-triangular structure are therefore right.
* **It is not small.** At both backgrounds in dimension 4 the second derivative of `log det A_f⁻¹` is up to +3.49 per `|w|²`. That of `3 log|V_f|` is -3.49 in the same direction. They nearly cancel. In all directions I tried, the true `log 𝒥` is concave (sum -0.72 to -1.50). The draft's formula gives up to +2.3.
* **Consequence for the numbers [D], [E].** With `r = |V_f| = ⟨C_f, V_f⟩` on the fibre, `D² log r ≤ r''/r` and `|r''| ≤ (1 + 1/α) E(Σ_P|a'|)²`. With `r ≥ 1 − 2e > 0.969` this adds at most 56.64. The sum is 238.02. The condition in the program is `KJ ≤ 250` for 3/4 at `β = 10⁶`. So 3/4, 9/10 and the covariances stay.
* **Repair.** Put in the factor. Replace 182 by 239, and `assert KJ <= 200` by 250. My repaired copy `check_repaired.py` passes. A sharper bound would use that `r''` is mostly negative.

### Finding 2. Theorem 3, injectivity: spectral radii are added

* **Place.** `check_radius.py` line 152, `inj = rad + kp*F(18, 1000)`; text "the contraction is below 0.355".
* **What is wrong.** The iteration needs the spectral radius of `KE + 0.018 KP`. The program adds bounds of the two spectral radii. For nonnegative, nonsymmetric matrices `ρ(A+B) ≤ ρ(A)+ρ(B)` is false: `[[0,1],[0,0]]` and `[[0,0],[1,0]]` have radius 0, their sum has radius 1. The two test vectors in the program are different, so they give no common norm.
* **Repair [E].** `perron` applied to `KE + 0.018 KP` itself gives 0.349358. The conclusion and the number 0.355 stay.
* Other uses of `perron` are right. For `Ω`, for the norms and for the losses the matrix is symmetric. For `KE` alone only the radius is needed. Line 154 uses operator norms, correctly.

### Finding 3. `⟨y, A_f y⟩ ≥ (1−Λ)|y|²` is not what step 2 of the sharper bound proves

* **Place.** Section 1 (definition of the multiplier), section 2 ("take `y = μ_f/|μ_f|`"), section 4 step 1.
* **What is proved [D].** `⟨Y, A_f(κYκ⁻¹)⟩ ≥ (1−Λ)|Y|²` with `κ = E s/|E s|`. The common midpoint velocity in step 1 of SHARPER-MULTIPLIER is `κYκ⁻¹`, not `Y`. With `κ = 1` the method gives only about `2.67e ≈ 0.041` in place of `Λ = 0.0314`.
* **Size of the slip [F].** At angle 1/36 I pushed fields. `1 − ⟨y, A_f y⟩` reached 0.0154, that is `0.49 Λ`. With `κ` it was `0.075 Λ`. I found no violation of the literal claim. It is unproved, not refuted.
* **Consequence: none for the numbers [D].** The proved form still gives `‖A_f⁻¹‖ ≤ 1/(1−Λ)`, hence the definition of `μ_f`, `|μ_f| ≤ 1.6289` and `‖A(a)⁻¹‖ ≤ 1/α`. The lift is unique, because `y' ↦ g(U exp(z + τ κy'κ⁻¹))` with `κ` fixed at `U` is strongly monotone.
* **Repair.** State the `κ` form. In section 2 take `y = κ(μ_f/|μ_f|)κ⁻¹`. In section 4 replace `⟨y, A(a)y⟩ ≥ α|y|²` by `‖A(a)⁻¹‖ ≤ 1/α` and the monotone form. Say also that `y` and `μ_f` are compared in the window frame carried to the target centre.

### Finding 4. Section 4 uses Theorem 1 for a multiplier that Theorem 1 does not cover

* **Place.** Section 3 defines `μ(W)` with the directions `J(a)τ_U y`. Theorem 1 defines it with `τ_W y`. Step 6 says "Theorem 1 at `W`".
* **Facts.** The two multipliers differ: by `5·10⁻⁶` at `|z|_∞ = 1/1100` and by 0.013 at 1/20 [F]. The certificate holds for **every** vector with `|μ_f| ≤ μ̄ = 1.6861` [D]. The first multiplier satisfies `|μ(W)| ≤ 1.6716`.
* **Repair.** State Theorem 1 for every `μ` with `|μ_f| ≤ (54δ+72δ²)/(1−7225δ²/72)`. Then say that the `τ_W` multiplier is one such choice. No number changes.

### Finding 5. `check_radius.py` evaluates; it does not guard

* I damaged 23 places. **16 damaged copies end with PASS.** The refusals are 7.
* Accepted: `C_e` with one frame mean forgotten; `D1` with 99 for 198; the lemma with 48 for 99; `M1` without the 54 single squares; `G_W−B` halved; `σ` with one end only; `ceil` replaced by `floor`; the loss of `|ξ̂|²` forgotten; the term `3σ²` forgotten; the crossing gradient set to 0; `n_ℓ` with four of eight faces; an unsymmetric `B*B`; a wrong lowest eigenvalue; half the block determinant; `p_i = 0`; the lift with `E|P|` for `E|P|²`.
* Refused: sign in `K`; `m_ℓ` with four faces; radius 1/1050; `X = 1/850`; background 1/41; one window per internal link; no cancellation of retraced links.
* The counts 99, 99, 48 and 1057/54 are asserted, but they are typed again by hand in `lemma`, `D1` and `e_`. So the asserts do not protect the formulas.
* **The program as it stands computes what the text says** (read line by line; all roundings that matter go the safe way). My own program `own_const.py` shares no code and reproduces every printed constant.
* **Repair.** Ship the expected output and compare it byte for byte. Use the asserted variables in the formulas. Keep a second program.
* Cosmetic: `show` rounds up, also for the lower bounds in the line "final test".

### Finding 6. Section 6 and the orders of magnitude (text)

* "Largest quotients 0.27 (gradient), 0.026 (ω)" come from fields that were not pushed. My search gives **0.94** (gradient on crossing links), **0.82** (change of the multiplier) and **0.34** (`ω`). The gradient bound on crossing links and the multiplier bound are nearly sharp.
* "At least 300 times below its bound" (step 5) is not robust either. I found 0.091, that is 11 times below.
* "By a factor of about 500 in the floor" compares 0.58 with 1/1000 alone. Against the right side of Theorem 2, `(1/100, 1/1000)`, the lowest quotient found is **177**.
* "With DRAFT.md it was `10²²`" does not use the same rule. Eight fluctuations with the covariance `4000/β` and radius `1/(4·10⁹)` need `β ≈ 4·10²⁴`. The figure `10²²` is about one fluctuation. The new figures `10¹¹` and `10⁸` are right (1.03·10¹¹, 1.3·10⁸).
* Section 4, step 5: "the loss is of order X²" is right for the change of the form. But step 6 has a loss of **first** order in `X`, `2 s |ξ|σ` from `|ξ̂|²` against `|ξ|²`. It is in the program. It is 0.0046 of the 0.0133. Say so.
* "`|D² log 𝒥| ≤ 182` wherever it could hurt" hides that the bound is one-sided and that the convex part of `−log det J` was dropped. Write `D² log 𝒥(z)[w,w] ≤ 239‖w‖²`.
* "Coordinates for the fields near `U`": proved are injectivity and a nonzero Jacobian on `Ω`. That every field of a stated size is reached is not proved. Say "onto an open set of the fibre".
* Theorem 2: say `z, w ∈ Z`. Section 7: the searches with 5 to 25 per cent more allowance are not in the folder. I could not check them.

## 3. Question 1: where stationarity enters

| Input | Uses stationarity? |
|---|---|
| Review 131, section 2 (change of slice, `m`, `κ = 113/100`) | **yes**, `D𝓛(U) = 0`. Not used by Theorem 1; `m` is then pure surplus |
| Review 131, section 3 (frame, `F_p`, corners, `E_ℓ`) | no, geometry at angle ≤ δ |
| Section 4, squares, pair term, two-face squares (Review 130, section 4) | no, identities for one square |
| Section 4, multiplier term | **only `\|μ_f\| ≤ μ̄`**, and `⟨Cμ, V⟩ = 0`, which is the definition `C_f = V_f/\|V_f\|` |
| Section 4, mean condition | no: `Im(V̄Z) = 0` is `Dg[a] = 0` with that `C_f` |
| Section 4, block condition | no |
| Section 5, gluing, lending, splittings | no |
| Review 129, section 3 (`μ̄`) | **yes**, `DS = Σ μ·Dg`. Replaced by the definition |
| D3M face estimate | no. Theorem 1 does not even need it: the sharper bound replaces it |
| Reading of 28 December, sections 3 to 7 | no. Section 1 yes, section 2 is geometry |

* `μ_f` is well defined at every field with angles ≤ 1/36, by finding 3. Steps 1 to 3 of the sharper bound give 1.6289 without stationarity [D].
* The certificate uses `(54δ+72δ²)/(1−7225δ²/72) = 1.68611` (`s.mu` in `window134.py`) [E].
* `s₁ = m + 8/400`: `m/8` is charged on an internal link in each of eight windows, and 1/400 is certified on every link of every window (table line `surplus|250000000` over 10¹¹). `s₂ = 1/400`: a crossing link lies in one window [D]. I replayed `window134.py`: it accepts.
* `C_f`: at `W = U exp a(z)` the constraint gives `V_f(W) ∥ C_f(U)`, with positive sign. So `C_f(W) = C_f(U)` and both places mean the same [D], [F to 10⁻¹⁶].

## 4. Items and outcome

| Item | How | Outcome |
|---|---|---|
| Sharper bound, steps 1 to 3 | [D], sums 1057/54, 99, 48, counts 27/54/54 [E] | right, with `κ` |
| Theorem 1, last sentence | [D] | right |
| Identity (1), acceleration, choice of `μ` | [D]; own code against finite differences and against the chain rule [F] | right; agreement 10⁻¹⁵ relative with the chain rule, at 1/1100 and 1/20 |
| `\|R\| ≤ (7/10)\|a\|\|a'\|²` | [D]: the leading term is `(2/3)\|a\|\|a'\|²` | right |
| Step 5, `½D𝓛(W)[[b, Ad(W⁻¹)ω_x + ω_y]]` | [D]; at a field with angle 1/11, not stationary [F] | sign and factor right, ratio 1 to 14 digits |
| Resulting inequality with `3σ²` | [D]: `σ²` would do | right, safe |
| Order in `X`, crossing links, difference of slices | [D] | nothing lost; see finding 6 for the first-order term |
| Step 1: `E\|P\| = 635/81`, `E\|P\|² = 5321/81`, lift, angles | [D], [E] | right |
| No reduced word passes a link twice; the crossing link once, forwards | [E], all 10473 words | right |
| Step 2: 54 + 54, `\|D(0)\|`, `4X`, `D₁ = 28.22`, 1.6716, `M₁ = 267.5` | [D], [E] | right |
| Step 3: `G_ℓ`, factor `1+X²` | [D], [E] | right |
| Step 4: equation for `ω`, `C_e`, `√3.998`, `\|G_W−B\|`, `\|ω\| ≤ XΩ\|w\|`, 24.26 | [D], matrices rebuilt [F] | right |
| Step 6: faces see two blocks (`√2`), crossing links once, `√shell`, 2×2 form | [D], rebuilt [F] | right: 0.00816, 0.00146, 0.00227 |
| Table of section 7: 1/750 and 1/700 | rebuilt [F]: 1/747; the 2×2 form with zero floors fails from about 1/720 | right as orders |
| Theorem 3: `det_block`, `det_face`, `det_link` | [D], rebuilt [F]: 94.85, 86.27, 0.25 | right for the factors they treat |
| Brascamp–Lieb: `Ω` convex, density smooth and positive, Hessian bounded below on `Z`; passage from `Z` to diagonal blocks | [D] | hypotheses hold; `4000/(3β)` and `1000/(9β)` right |
| `‖η‖ ≤ 8.1X`, 18X per link | [D]: `X + 2·8.1X = 17.2X` | right |
| Backgrounds `.npz` | own code [F] | stationary to 10⁻¹¹, angle 1/43.10, multipliers agree |
| Damage tests | 23 copies, `damage.py` | 16 not noticed |

## 5. Largest quotients found (all [F])

Search: conditional gradient over `|a_ℓ| ≤ X = 1/1000`, or gradient ascent over fields, own code, side 6, both backgrounds.

| Bound | Largest quotient |
|---|---:|
| `\|A(a)−A(0)\|` against `E\|P\|X` | 0.84 |
| lift `\|y\|` against `α⁻¹E\|P\|²X\|z\|_∞` | 0.002 |
| change of `Dg_f[w]` against `XΣn_ℓ\|w_ℓ\|` | 0.46 |
| 54 single squares, change, against `216X` | 1.000 (sharp) |
| 54 double squares, change, against `D₁X` | 0.047 |
| `\|μ(W)−μ(U)\|` against `M₁X` | 0.82 |
| gradient against `G_ℓX`: centre link, other internal links, crossing links | 0.12, 0.81, **0.94** |
| `\|T_Wξ−T_Uw\|` against `C_eX\|w_e\|`, shells 1 to 4 | 0.33, 0.60, 0.71, 0.78 |
| `\|ω\|` against `XΩ\|w\|` | 0.34 |
| change of slice against step 5 | 0.091 |
| `\|R\|` against its bound | 0.952 |
| `1−⟨Y, A_f κYκ⁻¹⟩` against `Λ` at 1/36; the literal form | 0.075; 0.49 |
| `D² log det` block 94.86; face 86.28; link 0.26 (+ convex part) | 0.83; 3.49; -0.67 (values) |

**Theorem 1, fields not stationary, angle exactly 1/36.** `|D𝓛|` is up to 0.13 there. Six searches, alternating lowest mode and field.

| | start fields | after the search | needed |
|---|---:|---:|---:|
| lowest eigenvalue of `D²𝓛 − F²/8` on the slice | 0.498 to 0.51 | **0.4004** | > 0 |
| smallest `(D²𝓛 − F²/8)/(s₁‖a_int‖²+s₂‖a_cr‖²)` | 49.3 | **41.8** | ≥ 1 |
| coarse side four, best field continued periodically: lowest eigenvalue | | 0.4004 | > 0 |

**Theorem 2.** `z` pushed at `|z|_∞ = 1/1100`: lowest eigenvalue of `D²F` 0.5789 and 0.5782. Smallest quotient against the right side: 177.5 and 176.9.

## 6. Not checked

* The proofs of Review 131, sections 3 to 5, were followed for the use of stationarity. I did not derive all second-order allowances again; two earlier readers did. I ran `window134.py` and read it; I did not run or read `recon134.py`.
* The bound `|G_W − B|`, `|D(0)|` and the window-local form were not pushed numerically. Earlier readers did the last.
* VOL14-C, D3M and Review 128 were only read. The return constant `κ = 113/100` was not derived again; Theorems 1 to 3 do not need it.
* Theorem 1 was searched on coarse side two, and run once on side four. A larger torus could allow worse fields.
* Theorem 3 was tested in dimensions 2 and 3 for the density, and at two backgrounds for the second derivatives. No integral and no covariance was computed.
* The larger-allowance searches of section 7 and the table under search are not in the folder.
* My numerical work is a search for counterexamples, not evidence for the theorems.
* Two of my own scripts first had errors (frame at the target centre in `t11.py`, an index type in `t12.py`). The numbers above come from the corrected runs.

## 7. Files (all in /home/claude/readers/n2/work)

`own_const.py` constants; `check_repaired.py` exact program with the two repairs of Theorem 3; `damage.py`, `damage.log`; `ym.py`, `core.py`, `coord.py`, `adv.py` own laboratory;
`t2.py` identity (1); `t3.py` step 5; `t4.py`, `t10.py`, `t14.py` quotients; `t6.py`, `t7.py`, `t9.py` Theorem 1; `t8.py` density; `t11.py` `κ`; `t12.py` second derivatives of `log 𝒥`; `t13.py` Theorem 2.
