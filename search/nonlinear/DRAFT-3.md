# Draft 3: a convex set that holds eight standard deviations at the target coupling 9⁷ (31 December 2026)

**Draft, not registered.** Written by an AI (Claude). Read on 31 December 2026 by a second AI agent of the same kind ([report](reader_20261231b/REPORT.md)): correct after small repairs, no false estimate. **The repaired version, with better constants, is prepared for the main repository as Review 140; this text is kept as it was read.** No human review, no external review.
It continues [DRAFT-2](DRAFT-2.md) and Reviews 137 and 139 of the main repository; notation as there. `YM4-27S`, `YM4-27` and the continuum stay OPEN whatever this draft says.

## 0. The idea in four sentences

Reviews 137 and 139 use a cube `|z_ℓ| ≤ R` and the *worst* floor of the second derivative. That asked for `β ≈ 1.6·10⁸`, a factor 34 above the target `9⁷ = 4782969`.
Three things were wasted. (i) The angle of a square was bounded by four links, `4R`, although a typical curl is much smaller than four typical links: so cut the set by the curls as well. (ii) The fluctuation of **one** link is not governed by the lowest eigenvalue of the window form but by one entry of its inverse, which is ten times better.
(iii) The background has angles `1/B` far below the angle `δ` of the table, so the multiplier and the gradient at the background are small. With these changes the window table at 1/72 that already exists reaches `9⁷`.

## 1. Statement

`δ = 1/72`; the table [`table_s72_room1120`](../angle_search/passed/table_s72_room1120.txt.gz): for every field `W` with fine angles at most `δ`, every family `|μ_f| ≤ (112/100)μ̄♯` and every `a` in the slice of Review 131 at `W`, `D²(S−μ·g)(W)[a,a] ≥ Σ_f ⟨ã, G ã⟩ + Σ_{corners p} F_p(a)²` with the certified window matrix `G` (section 3).
`U`: a constrained stationary background with fine angles at most `1/B`, `B = 480`. Coordinates `z ∈ Z`, `a(z) = z + τy(z)`, `F(z) = S(U exp a(z))` as in Review 137, section 3.

For a square `p` with corners `x, x+e_a, x+e_a+e_b, x+e_b` let `Φ_p(a) = Ad(U_{(x+e_a,b)})⁻¹a_{(x,a)} + a_{(x+e_a,b)} − a_{(x+e_b,a)} − Ad(U_{(x+e_b,a)})⁻¹a_{(x,b)}`: the first variation of the square, a linear map into `R³`. Put

    Ω = { z ∈ Z : |z_ℓ| ≤ R for every link, |Φ_p(z)| ≤ r for every square },    R = 1/170,  r = 1/177.

`Ω` is convex and contains 0 in its interior.

**Theorem.** (a) `F` is strictly convex on `Ω`, uniformly in the volume, with `z = 0` as its only stationary point there. The map `z ↦ U exp a(z)` is injective on `Ω` modulo gauge transformations equal to 1 at the block centres, and the conditional Haar measure has a density `𝒥` with `D² log 𝒥 ≤ K‖w‖²`, `K < 380`.
(b) Let `β ≥ 9⁷` and `T = D²F(z) − β⁻¹D² log 𝒥(z)`. For all `z ∈ Ω`, `w ∈ Z`, unit vectors `n ∈ R³`, links `ℓ` and squares `p`

    (n·w_ℓ)² ≤ c_ℓ T[w,w],    (n·Φ_p(w))² ≤ c_p T[w,w],    64 c_ℓ ≤ 9⁷R²,   64 c_p ≤ 9⁷r².

(c) So for `β ≥ 9⁷` the probability measure on `Ω` with density proportional to `e^{−βF}𝒥` is log-concave, and every component of every `z_ℓ` has standard deviation at most `R/8`, every component of every `Φ_p(z)` at most `r/8`. Moreover `P(|f − E f| ≥ t·R/8) ≤ 2e^{−t²/2}` for `f = n·z_ℓ`, and the same with `r` for `f = n·Φ_p(z)`.

(c) follows from (b): Brascamp–Lieb on a convex set gives `Var f ≤ E⟨∇f, (βT)⁻¹∇f⟩ ≤ c/β`; the same bound holds for the measures tilted by `e^{sf}`, so `(log E e^{sf})'' ≤ c/β`, which gives the tail.

**What this is not.** The constants 8, 170, 177 are a choice; nothing is said about the mean `E f`, about fields outside `Ω`, about the mass that the full conditional measure gives to the outside, about a second step, or about the continuum. "Eight standard deviations fit" is a statement about the measure cut off at `Ω`.

## 2. The field at a point of Ω

Let `X` be a bound of `|a(z)|_∞`, `Y` of the correction `|y_f|`. With the lemma of Review 139, section 3, `Y = ν₂R²/(2α)`, `ν₂ = 5321/81`, `α = 1 − Λ_B − (635/81)X`, `X > R + Y`. Here `Λ_B` is the constant `Λ` of Review 135 at the angle `1/B`: the frames `κ_f`, the midpoint velocities `τ` and the reference values belong to `U`, whose angles are at most `1/B`. `Δ_B = (101/100)/B`.

**Squares.** Along `U exp(ta)` the square changes with speed `|Φ^t_p(a)|`, where `Φ^t` has `Ad(e^{−ta'}U⁻¹)` in place of `Ad(U⁻¹)` in its two carried terms. So the distance of the square from its value at `U` is at most `|Φ_p(a)| + 2X²`. And `Φ_p(a) = Φ_p(z) + Φ_p(τy)`:
* no crossing link in `p`: the last term is 0;
* two links that cross the same face: they carry one common midpoint velocity, and `|Φ_p(τy)| ≤ (d_A + d_C + 2min(d_B,d_B'))Δ_B Y ≤ 5Δ_B Y` (Review 137, step 2);
* a square across two faces (a *corner*): its four links cross four different faces, `|Φ_p(τy)| ≤ 4Y`.

So the angles of `W = U exp a(z)` are at most `θ_f = 1/B + r + 2X² + 5Δ_BY` for the first two kinds and `θ_c = 1/B + r + 2X² + 4Y` for corners. Both are at most `δ`: **the certificate applies at `W`.**
The square read from another corner is a conjugate by at most two links; the derivative then changes by at most `2·(1/B)·X` for each of them. So, read from any corner, a square changes by at most `Δ_f = r + 2X² + 4X/B + 5Δ_BY`, or `Δ_c = r + 2X² + 4X/B + 4Y` at corners.

**Multiplier.** `μ(W)` is defined as in Review 137, section 3, `D(S∘exp_U)(a)[τy] = ⟨μ, A(a)y⟩`, and `⟨Y,A(a)κYκ⁻¹⟩ ≥ α|Y|²`. The 54 corners at a face contain one crossing link of it: each gives at most `θ_c`. The 54 squares with two crossing links give `⟨Im W_p, D⟩`, `|D| ≤ |D_U| + 4X`, `Σ|D_U| ≤ 198Δ_B`. Hence

    α|μ(W)| ≤ 54θ_c + θ_f(198Δ_B + 216X),
    α|μ(W) − μ(U)| ≤ 54(Δ_c + X/B) + Δ_f·198Δ_B + θ_f·216X + |μ(U)|(635/81)X,

with `|μ(U)| ≤ (54/B + 99Δ_B/B + 24Δ_B²/B)/(1−Λ_B)`. (`X/B` is the effect of `J(a)` on a square of angle `1/B`.) The first is below the allowance `(112/100)μ̄♯`.

**Gradient.** `D𝓛(U) = 0`. So in the velocity on the link `ℓ` the gradient of `𝓛 = S − μ(W)·g` at `W` is at most

    γ_ℓ = [6(Δ + X/B) + |μ(U)|n_ℓX + |μ(W)−μ(U)|m_ℓ](1+X²),    Δ = Δ_f inside a block, Δ_c on crossing links.

## 3. What the window certificate gives

Review 131, section 5: for `ξ̂` in the slice of `W`, `D²𝓛(W)[ξ̂,ξ̂]` is at least the sum over windows of `⟨ã, Gã⟩`, plus the terms that its proof drops because they are not negative. One of them is needed here. For a corner `p` the text of Review 131, section 4, gives `D²S_p ≥ F_p² − (θ+2θ²)Σ|a_ℓ|²`; the charge is in `G`, and the whole `F_p²` is free (the reference share `ρF_p²` and the dropped `(1−ρ)F_p²`). Here `F_p² = ¼Σ_c|w_c|²`, `w_c` the first variation of the square seen from the corner `c`.

Keep back a budget: `D = diag(d_i, d_c)` with `d_i = 600/10⁴` on internal and `d_c = 300/10⁴` on crossing links. [`kappa.py`](set/kappa.py) computes for every link and every square of the window, with `v` its coordinate or its flat curl, an upper bound `k_v ≥ vᵀ(G−D)⁻¹v`. So

    ⟨ã,Gã⟩ ≥ d_i|ã_int|² + d_c|ã_cr|² + |v·ã|²/k_v.                                                  (1)

A crossing link lies in one window, an internal link and an internal square in eight. So for one link or one square at a time

    D²𝓛(W)[ξ̂,ξ̂] ≥ 8d_i‖ξ̂_int‖² + d_c‖ξ̂_cr‖² + Q,                                                      (2)

`Q = |ξ̂_ℓ|²/k_ℓ` for a crossing link; `Q = Σ_{8 windows}|ξ̂_ℓ|²/k` for an internal link; `Q = |λ_p·ã|²/k_p`, or the sum over eight windows, for a square that is not a corner; `Q = F_p(ξ̂)²` for a corner.

## 4. Losses

`w ∈ Z`, `a' = w + τy'`, `ξ = J(a)a'`, `ξ̂ = ξ + D_Wω` in the slice of `W`, all as in Review 137, section 4. `|y'_f| ≤ (X/α)Σ n^f_ℓ|w_ℓ|`, `|ω| ≤ XΩ|w|` entry by entry, `σ_ℓ = |ω_x| + |ω_y|`.

**A better bound of `D_Wω` itself.** Let `e = T_Wξ − T_Uw`, `|e_ℓ| ≤ C_ℓX|w_ℓ|`. From `B*(T_Wξ + G_Wω) = 0` and `B*T_Uw = 0`: `Bω = −Π(e + (G_W−B)ω)`, `Π` the orthogonal projection onto the range of `B`. So `G_Wω = −Πe + (1−Π)(G_W−B)ω`, and

    ‖D_Wω‖ ≤ qX‖w‖ on every block,    q = max C_ℓ + ‖(frame error)·(|ω_x|+|ω_y|)/X‖ < 10.2.                 (3)

Review 137 used `σ`, that is a factor of about 60 instead of 10.2, also for this purpose.

**Sum.** `D²𝓛[ξ,ξ] ≥ D²𝓛[ξ̂,ξ̂] − Σγ_ℓ(2|ξ_ℓ|σ_ℓ + 3σ_ℓ²)` and `D²F(z)[w,w] ≥ D²𝓛[ξ,ξ] − (7/10)Σγ_ℓ|a_ℓ||a'_ℓ|²` (Review 137, steps 5 and 6). On internal links `‖ξ̂‖² ≥ (1 − 2X² − 2qX)‖w‖²` by (3). On crossing links as in Review 137. The term `β⁻¹D² log 𝒥 ≤ (K/β)‖w‖²` is taken from the same budgets. What is left is a `2×2` form in `‖w_int‖`, `‖a'_cr‖`; [`check_set.py`](set/check_set.py) shows

    T[w,w] ≥ Q + f_i‖w_int‖² + f_c‖w_cr‖²,    f_i = 950/10⁴,  f_c = 75/10⁴.                              (4)

This gives (a) except for the density.

## 5. One link

From `n·w_ℓ = (J⁻ᵀn)·(ξ̂ − D_Wω)_ℓ − n·(τy')_ℓ`, `|J⁻ᵀ| ≤ 1+X²`, `|D_Wω|_ℓ ≤ σ_ℓ`:

    |n·w_ℓ| ≤ (1+X²)|ξ̂_ℓ| + X·Σ_k (row_ℓ)_k|w_k|.

`row_ℓ` has the entries `(1+X²)(Ω_{xk}+Ω_{yk})` and, for a crossing link, `n^f_k/α` in addition. By Cauchy–Schwarz with (4)

    c_ℓ = (1+X²)²k_ℓ + X²|row_int|²/f_i + X²|row_cr|²/f_c,    k_ℓ → 1/Σ_{8}(1/k) for an internal link.

## 6. One square

Write `|·|_T` for the smallest constant with `|·| ≤ constant·√T`. So `|w_ℓ|_T ≤ √c_ℓ`; `|y'_f|_T ≤ Y'` and `|ω_c|_T` by Cauchy–Schwarz with (4); `|ξ̂_ℓ|_T ≤ √k_ℓ` by (1). Four steps from `Φ_p(w)` to the certificate, each read from the corner that is best:

1. Another corner instead of `x`: `(2/B)|w|` for each of at most two links.
2. `Φ_p(w) = Φ_p(a') − Φ_p(τy')`; the last term as in section 2, now with `y'` (for a corner the sum of four faces is estimated in one step).
3. `U` against `W` and `a'` against `ξ = J(a)a'`: at most `X(3|a'_1| + |a'_2| + |a'_3| + 3|a'_4|)`: a factor 1 from `J`, and 2 more for the two carried velocities.
4. `ξ = ξ̂ − D_Wω`: a gauge transformation changes the variation of the square seen from `c` by the commutator of the square with `ω_c`, at most `2δ|ω_c|`.

For a **corner** take for `c` the corner with the smallest `|w_c(ξ̂)|`; it is at most `F_p(ξ̂) ≤ √T` by (4) with `Q = F_p²`. For the **other squares** compare with the flat curl in the window frame: the two velocities next to `c` turn by at most `(d_i + 2d_j)Δ` and the other two by `d_jΔ`, `Δ = (101/100)δ`, so `|w_c(ξ̂)| ≤ |λ_p·ã| + Σ(…)|ã_i|`, and `|λ_p·ã| ≤ √k_p √T`. The sum of all terms is `√c_p`.

## 7. The density

As in Review 137, section 5, with one step made sharper. If `U exp ã` is the gauge transform of `U exp a` by `h = e^η`, `|η| ≤ 8.1X`, then along `e^{sη}` the coordinate `a(s)` runs from `a` to `ã` with constant speed at most `|η_x|+|η_y| ≤ 16.2X`. **Both ends** have length at most `X`, so the mean over `s` of `|a(s)|` is at most `X + 16.2X/4 = 5.05X`, and the mean of `|J⁻¹(±a(s)) − 1|` at most `(101/100)·5.05X`. Review 137 used `18X`. The contraction is below 0.39. The bound of `D² log 𝒥` is the formula of Review 137 at the new `X`: `K < 380`.

## 8. The numbers

`python3 -I -B set/kappa.py …` and `python3 -I -B set/check_set.py KAPPA 72 1120 480 170 177 950 75 4782969`, integers only:

| | |
|---|---|
| `X`; angles of `W`, squares and corners | 1/141; 0.0079 and 0.0127, allowed 0.01388 |
| multiplier; its change; largest `γ` | 0.740; 0.631; 0.672. Allowed for the multiplier 0.868 |
| losses inside a block: second order; from (3) | 0.161 and 0.069, of 0.480 |
| `c_ℓ` internal, crossing | 0.242; 2.563 |
| `c_p` corner, face, inside | 2.351; 1.868; 1.849 |
| **`8√(c/9⁷)`** | **0.005856 ≤ R = 0.005882; 0.005609 ≤ r = 0.005649** |

The room is about half a per cent. It is small because the table was made for another purpose. New tables with a smaller allowance for the multiplier and almost no reference share are being searched.

## 9. Where to look for an error

1. Section 3: is the whole `F_p²` of a corner free, and is each window matrix `G` valid for the vector `ã` of `ξ̂` in the frames of `W`?
2. (3): the projection argument, and that the frame error may be bounded with `|ω| ≤ XΩ|w|`.
3. Section 2: angles of squares by `|Φ_p(a)| + 2X²`; the change of the corner; the four different faces of a corner.
4. The use of `1/B` instead of `δ` for `Λ`, `Δ`, `μ(U)`, and of `δ` for `C_ℓ`, `Ω` and the frame errors at `W`.
5. Section 6, step 3: the factors 3, 1, 1, 3, also when a link is run through backwards.
6. Section 7: constant speed of the path, and both ends in `Ω`.
7. The first program only: there is no second program for these constants yet. `set/damage_set.py` tries 21 damaged copies; all are noticed, by comparison with the stored output.

## 10. A test in floating point (not evidence)

Side 6, that is coarse side two, with the lattice code of the reader of 31 December; background with largest angle 1/480.05, `z = 0`. Largest `eᵀ(D²F)⁻¹e` found for the functionals of (b), against the proved constants:

| | true, `z = 0` | proved |
|---|---|---|
| a crossing link, an internal link | 0.277, 0.094 | 2.563, 0.242 |
| a square at a corner, at a face, inside | 0.480, 0.493, 0.499 | 2.351, 1.868, 1.849 |

At a random point of the set (squares at the full 1/177, links up to 1/397) and at a smooth one (links at the full 1/170, squares up to 1/311) the numbers are the same to two digits. These points were not pushed towards the worst case.

So the proved constants are 3 to 9 times too large; there is much room below `9⁷` for a better certificate.

## 11. A better table, and a second program (31 December 2026, afternoon; newer than the copy that the second reader has)

Section 2 shows that the multiplier at `W` stays below `μ̄♯`. So the certificate needs no room above it. A new search at 1/72 with the smaller allowance `|μ_f| ≤ (96/100)μ̄♯` and reference share 1/500 gave [`table_s72_room0960`](../angle_search/passed/table_s72_room0960.txt.gz) (sha256 of the text `dbec1c05…7ee2`): surplus 9948058179/10¹¹ on every window link, accepted in integers by both window programs (GitHub run 52995430913).
Nothing in the proof changes. With `R = 1/173`, `r = 1/174`, `f_i = 1000/10⁴`, `f_c = 80/10⁴` and the same background `1/480`:

| | table of section 1 | new table |
|---|---|---|
| `c_ℓ` crossing; largest `c_p` | 2.563; 2.351 | 2.366; 2.268 |
| links: needed, allowed | 0.005856 of 0.005882 | **0.005626 of 0.005780** |
| squares: needed, allowed | 0.005609 of 0.005649 | **0.005509 of 0.005747** |

The room is 2.7 per cent for links and 4.1 per cent for squares, in place of about half a per cent.

**Second program.** [`own_kappa.py`](set/own_kappa.py) and [`own_set.py`](set/own_set.py) compute everything again without shared code: the window matrix from the second window program, the constants of links and squares from an approximate inverse with an exact residual, the norms by a factor `LLᵀ` with its remainder. They agree with the first programs for both tables ([README](set/README.md)). Same author, same formulas: they find slips in the programs, not errors in this draft.

The same run gave tables at 1/60, 1/66 and 1/80 with the allowance 96/100. At 1/60 and 1/66 the settings above fail. At 1/80 the target is reached for backgrounds up to 1/1000.
