# Draft 4: the average field on the set of Review 140 (31 December 2026)

**Status on 1 January 2027: read and repaired.** A second AI agent read this draft ([report](reader_20270101/REPORT.md)): *the theorem and the corollary are correct as stated; no false estimate; small repairs*. The repaired text with two chains of programs is prepared as Review 141 for the main repository (`NOTE-YM4-AVERAGE-FIELD-R141-20270101.md`, `tests/review141/`). This file stays as it was read, apart from a few lines added before the second program and about the boundary term; the programs in `mean/` are the earlier versions. Known faults of them, without effect on the stored results: `response.c` cuts some second-order terms down instead of up, `own/own_sums.c` reads memory that is not set at the rim of a small box. No human review and no external review. Written by an AI.
It continues Review 140 (main repository, `docs/certificate-atlas/NOTE-YM4-LINKS-AND-SQUARES-R140-20261231.md`); notation as there: `U`, `Z`, `a(z) = z + τy(z)`, `F`, `𝒥`, `Ω`, `R = 1/173`, `r = 1/205`, `Φ_p`, `T`, `c_ℓ`, `c_p`.

## 1. Statement

The coarse torus has even side, at least four. `U` is a constrained stationary background; **its existence is assumed**. `β ≥ 9⁷ = 4782969`. `ν` is the probability measure on `Ω` with density proportional to `e^{−βF}𝒥`.

**Theorem.** Let the fine angles of `U` be at most **1/3000**. Then, uniformly in the volume, for every link `ℓ` and every square `p`

    |E z_ℓ| ≤ R/15,    |E Φ_p(z)| ≤ r/20

(lengths of vectors in `R³`, not only single components). For comparison: the standard deviation of one component is at most `R/8`, `r/8` by Review 140. The bounds found for the separate kinds of links and squares are in section 7.

**Corollary.** `ν(|z_ℓ| ≥ 17R/20) ≤ 3·10⁻⁶` and `ν(|Φ_p(z)| ≥ 17r/20) ≤ 3·10⁻⁶` for each single link and square.
So under `ν` one given link or square is almost never close to the edge of `Ω`. This was the second gap named in Review 140, section 1.

**What this is not.**
* `ν` is still the measure **cut off at `Ω`**. Nothing is said about fields outside, or about the mass that the full conditional measure gives to them.
* One link or one square at a time. In a large volume some link will be near the edge.
* The background angle is 1/3000, not 1/360 as in Review 140. For backgrounds between the two nothing is shown about the average.
* Nothing about a second step or the continuum. `YM4-27S`, `YM4-27` stay open, the checked range in `β` does not change.

## 2. Idea

`Ω` is symmetric, but `ν` is not: `F` has cubic terms. If `F` were quadratic and `𝒥` constant, the average would be 0. So the average is an effect of the cubic terms, of size `1/β`, while the set has size `R`, eight standard deviations.
To bound `E z_ℓ` one integrates by parts with one constant field `w ∈ Z` that is close to the response of the lattice to a unit force on `ℓ`. The response at a **flat** background is computed once and for all, on a finite box, in whole numbers. The curved background is then an error, and this error is again linear in the averages. So one gets a system

    M ≤ A M + b/β + (quadratic terms),        M = the largest averages by class,

with `A` of the order of (background angle) × (a large constant). At 1/3000 it closes.

**Classes.** Up to the symmetries of the blocked lattice there are 8 kinds of links, `i0…i3` inside a block and `c0…c3` between two blocks (the number counts the nonzero transverse coordinates), and 9 kinds of squares, `s0…s2` inside a block, `f0…f2` across one face, `k0…k2` across two faces (corners). A symmetry of the lattice maps `U` to another background with the same angles. It may move the corner from which `Φ_p` is read in the definition of `Ω`; nothing below depends on that corner. `M_c` is the supremum of `|E z_ℓ|` over links of kind `c`; `N_k` that of `|E Φ_p(z)|` over squares of kind `k`, read from any of the four corners. The constants `c_p` of Review 140 allow a change of the corner (section 6, step 1 there), so they hold for all four readings.

## 3. Integration by parts, and why the argument is not circular

For `0 < t ≤ 1` let `V_t(z) = βt⁻²(F(tz) − F(0)) − log 𝒥(tz)`, `V_0 = ½βD²F(0)[z,z] − log 𝒥(0)`, and `ν_t ∝ e^{−V_t}` on `Ω`. `ν_1 = ν`. Since `Ω` is convex and contains 0, `tz ∈ Ω`, and `D²V_t(z) = βD²F(tz) − t²D² log 𝒥(tz)` has the same lower bound as `βT` in Review 140. So for `f = n·z_ℓ` (constant `c_ℓ`) or `n·Φ_p(z)` (constant `c_p`), for all `t`:

* the variance is at most `c/β`; the fourth central moment at most `3(c/β)²` (Brascamp–Lieb, J. Funct. Anal. 22 (1976), Theorem 5.1: the central moments `E|f−Ef|^α`, `α ≥ 1`, are at most those of the Gaussian with that curvature); `E e^{s(f−Ef)} ≤ e^{cs²/2β}`.

*Moments used.* `ζ = z − E z`. For fixed `v ∈ R³` and two linear functions `X, Y` with values in `R³` and constants `c_X, c_Y`:

    |E v·(X×Y)| ≤ |v|·(2√(c_Xc_Y)/β + |EX||EY|) =: |v| P(X,Y),        E|X||Y| ≤ S_XS_Y,   S_X² = 3c_X/β + |EX|²,
    E of a product of up to four lengths ≤ product of L_X,             L_X = (3√3 c_X/β)^{1/2} + |EX|.

(The first: only the two components orthogonal to `v` enter, two products of two. The last: Hölder and Minkowski with the fourth moment.)

*Integration by parts.* For constant `w ∈ Z`, `E ∂_wV_t = −B_w`, where `B_w` is the integral of `⟨w,normal⟩e^{−V_t}` over the boundary of `Ω`, divided by the total mass. Write `H = D²F(0)`. Then

    β H[E z, w] = E ∂_w log 𝒥(tz) − β E ρ_t(z)[w] − B_w,     ρ_t(z)[w] = t⁻¹(DF(tz)[w] − H[tz,w]).                     (1)

Every bound of `ρ` below is a sum of terms of degree at least two in `z`, with nonnegative coefficients; so the bounds for `t = 1` hold for all `t ≤ 1`.

*Boundary.* The part of `∂Ω` with `|z_ℓ| = R` contributes at most `|w_ℓ|q_ℓ`, `q_ℓ` the density of `|z_ℓ|` at `R`; the part with `|Φ_p(z)| = r` at most `|Φ_p(w)|q_p ≤ q_pΣ|w|`, the sum over the four links of `p`, whatever the corner from which `Φ_p` is read. By Prékopa's theorem `G(s) = ν_t(|z_ℓ| ≤ s)` is log-concave, so `q_ℓ ≤ −log(1 − ν_t(|z_ℓ| > s₀))/(R − s₀)`. If `|E z_ℓ| ≤ R/10`, take `s₀ = 17R/20`: then `|ζ_ℓ| > 3R/4 ≥ 6σ` with `σ² = c_ℓ/β ≤ R²/64`. The bound of the exponential moments gives for three components `P(|ζ| > tσ) ≤ (t²/3)^{3/2}e^{3/2−t²/2}`, for `t = 6` less than `2.9·10⁻⁶`. Hence `q_ℓ ≤ 67·10⁻⁴`, and in the same way `q_p ≤ 79·10⁻⁴`. This is also the corollary.

*No circle.* The averages are continuous in `t` (the volume is finite), and they are 0 at `t = 0`, because `V_0` is even. Let `M*` be the numbers of section 7, all at most one tenth of the bounds. Sections 4 to 6 show: if at some `t` all averages are at most `M*`, they are at most `0.999 M*`. So the set of `t` with this property is closed, open and contains 0; it is `[0,1]`.

## 4. The flat response and the comparison with the curved background

**Everything on `Z⁴`.** Lift `U` and `E z` to periodic fields on `Z⁴`. A field `w` with finite support on `Z⁴` that satisfies the linear conditions of `Z` for the lifted background gives, summed over the periods, an element of `Z` on the torus, and `H[E z, w]` can be computed on `Z⁴`. All quantities below are linear in `|w|`. So **one finite box serves all volumes**; there is no truncation.

**The witness.** For the functional `e` (a unit on one link, or the flat curl of one square) the program finds numbers `w₀` on the links, `λ_f` on faces and a flow `λ_v` on the sites of the block or blocks at `e`, all multiples of `2⁻³²` or `2⁻⁴⁰`, and computes the exact remainder `res` in

    curlᵀcurl w₀ = e − dλ_v|_int + Gᵀλ + res,                                                           (2)

`G` the flat mean conditions. How the witness was found does not matter.

**Frames.** Choose a centre `x₀` near `e`. For a site `x` let `Q_x` be the direction of the mean of all shortest paths from `x₀` to `x`. Put `Q_xU_ℓQ_y⁻¹ = e^{u_ℓ}` for the link `ℓ` from `x` to `y`, and let `z̃_ℓ = Ad(e^{u_ℓ/2}Q_y)z_ℓ`, the velocity seen from the middle of the link.

*Lemma.* `|u_ℓ| ≤ h_ℓ = (1001/1000)·½Σ_{j≠a}|d_j|/B · (1 − A²/2B²)⁻¹`, `a` the direction of `ℓ`, `d` the coordinates of its far end from `x₀`, `A = Σ_{j<k}|d_jd_k|`.
*Proof.* Take a random shortest path to the far end `y` and mark one of its steps in direction `a` at random. Move this step to the end: what remains is a uniformly distributed shortest path to `x` followed by `ℓ`. The move passes over the later steps in other directions, one square each, on average half of them. So the two means, one carried along `ℓ`, differ by at most `½Σ|d_j|/B`. Two shortest paths enclose at most `A` squares, so each mean has length at least `1 − A²/2B²`. The factor 1001/1000 is for chord against angle. ∎

Let `n` be the unit vector of the functional, `w̃` the field with `Ad(…)w̃_ℓ = n w₀(ℓ)` in these frames, and

    w = w̃ + τv + D_Uω ∈ Z.

`v_f` restores the mean conditions: `|v_f| ≤ (101/100)|Dg_f(U)[w̃]|`. `ω`, zero at the centres, restores the block condition; this does not disturb the mean conditions.

**The terms.** `F(z) = 𝓛(a(z))` with `𝓛 = S − μ_U·g`, because `g = 0` for fields with the averages of `U`; and `D𝓛 = 0` at `U`. So `H = D²𝓛` on `Z`, and **`H[·, D_Uω] = 0`**: a stationary point of a gauge invariant function. Let `m = E z`. From (2)

    n·m̃_ℓ₀ = H[m,w] − H[m,τv] − {H[m,w̃] − Σ_p(curl w₀)(n·curl m̃)} − Σλ_f G_f(n·m̃) + Σ(dλ_v)(n·m̃) − Σ res·(n·m̃).      (3)

1. *Squares.* Read from a corner, a square is `Re(e^{x₁}e^{x₂}e^{x₃}e^{x₄}H_p)`, `x_i` the four velocities with signs, carried to that corner. So
   `D²S_p[a,b] = cos θ_p⟨Φ(a),Φ(b)⟩ + Σ_{i<j}⟨h_p, x_i(a)×x_j(b) + x_i(b)×x_j(a)⟩`, `h_p = Im H_p`, `|h_p| ≤ 1/B`. In the frames `x_i = ±Ad(g_i)z̃_i`, and `g_i` is a product of exponentials of `±u`. To first order this gives terms `C(u_j × m̃_k)·n` with explicit `C`, linear in `w₀`, and terms with `h_p`.
2. *Mean conditions.* `Dg_f(U)[m] = 0` reads `Σ_P w_PΣ_{i∈P} Im(C_f⁻¹A_i(±z_i)B_i) = 0`. To first order `C_f⁻¹A x B` is `x + (a − b − c)×x`, with `a`, `b` the sums of the `±u` before and after the link and `c` the mean of the sums over whole paths. So `G_f(n·m̃) = −Σ_{i,j}K_{ij}(u_j×m̃_i)·n` up to second order, `K_{ij} = Σ_Pw_P s_is_j(1[j before i] − 1[j after i]) − G_iG_j`.
3. **The first-order terms of 1 and 2 are added with their signs**, link by link over all squares and all faces, before absolute values are taken with `|u_j| ≤ h_j`. This is the main point of the calculation; with absolute values throughout, an earlier version of this calculation did not close at 1/2000 and would have needed a background of about 1/4000.
4. *Second order.* If the exponents between two points add up to `s`, the rotation differs from its first-order part by at most `s²/2·(1+s)`; for the mean conditions, including the direction `C_f`, by at most `t²` with `t` twice the largest sum of `h` along a path of the face. Both are added in absolute value.
5. *Multiplier.* `|μ_U| ≤ (54/B + 99Δ/B + 24Δ²/B)/(1 − 3(1057/54)Δ²)`, `Δ = 101/100B` (Review 135). `D²g_f[m,w̃] = −Σ_i(m̃_i × n)Σ_j K⁰_{ij}w₀(j)` up to a factor `t + t²` times the sum over all pairs; `K⁰` is `K` without the product `GG`.
6. *Flow.* The block condition of `m` holds in the frames of the block. The frames of section 4 differ from them by a rotation of at most `2(max(S_x + h_ℓ, S_y) + ½h_ℓ)`, `S` the largest sum of `h` along a shortest path from the centre of the block.
7. *Violation.* `|Dg_f(U)[w̃]| ≤ |G_fw₀| + Σ_j|Σ_iw₀(i)K_{ij}|h_j + t²Σ_iM_i|w₀(i)|`: again the sum over `i` is done with signs. Here `H[m,τ_fv] ≤ |v|·𝓕(M,N)`, where for a field `b`

       𝓕 = Σ_{54 corners} N_p + (1/B)Σ_{corners}Σ_{links}M + 5ΔΣ_{54 face squares}N_p + (2/B)Σ_{face squares}Σ_{links}M + |μ_U|Σ_jm_jM_j.

8. *Repair of the block condition.* `ω` is bounded site by site with the exact Green function of the grounded block; `|D_Uω|` and `|τv|` are added to `|w₀|` in everything that follows.

## 5. The cubic and higher terms

`DF(z)[w] = D𝓛(a)[a']` with `a = z + τy`, `a' = w + τy'`. Expanding `𝓛` at `U`,

    ρ(z)[w] = ½D³𝓛[z,z,w] + H[z,τy'] + H[τy,w] + H[τy,τy'] + D³𝓛[z,τy,w] + ½D³𝓛[τy,τy,w] + ½D³𝓛[a,a,τy'] + (fourth order).

1. *`½D³𝓛[z,z,w]`.* The cubic part of one square is `cos θ_p⟨Φ, x₁×x₂ + x₃×x₄⟩`, because `[x₁+x₂, x₃+x₄] = [x₁+x₂, Φ]` is orthogonal to `Φ`; up to `θ_p(Σ|x|)³/6`. So

       ½D³S_p[z,z,w] = ⟨Φ(w), z₁×z₂ + z₃×z₄⟩ + ⟨Φ(z), w₁×z₂ + z₁×w₂ + w₃×z₄ + z₃×w₄⟩ + (at most ½θ_p(Σ|z|)²Σ|w|).

   `w` is not random, so each product has the form `v·(X×Y)` with fixed `v`, and `P` of section 3 applies. The corner may be chosen for each square. The multiplier adds `½|μ_U|E_P(Σ|z|)²Σ|w|`.
2. *The lift.* `g(U exp a) = 0` gives `A_f(0)y_f = −½D²g_f[z,z] − …`, and `|y_f| ≤ (1/2α)E_P(Σ_P|z|)²`; `|y'_f| ≤ (1/α)(E_P(Σ|z|)(Σ|w|) + |y_f|E_PΣ|w|)`. In the frames `A_f` is one rotation up to `2(t+t²) + E_PΣ|a|`.
3. *`H[z,τy']`.* `H[z,τ_fv] = Λ_f(z)·v` is the force on the face. Main part: `Λ_f(z)·(z_i×n)Σ_jK⁰_{ij}w(j)`, again of the form `n·(X×Y)`. The constant of `Λ_f`: all corner terms `F_p²` of Review 140, section 3, are free at the same time, so `Σ_{54}F_p ≤ √54(ΣF_p²)^{1/2}`, and with the losses of Review 140, section 6,

       √c_Λ ≤ √(54 + (54s)²) + 54(8X + 4/B)(√c_cr + Y') + (small terms of 𝓕),    s = Y'_4 + 2δ max N(row of ω).

   `|E Λ_f| ≤ 𝓕(M,N)`.
4. *`H[τy,w]`.* By (3) with `τy` in place of `m`; now `Dg_f[τy] = A_fy_f` is not 0 and gives `Σ_f|λ_f||n·A_fy_f|`, whose main part is `½|n·D²g_f[z,z]|`. `H[τy,D_Uω] = 0`, `H[τy,τv]` by 𝓕.
5. *The rest* is of degree three and four in `z` and is bounded with `L`. Derivatives of products of exponentials are at most the products of the sums of the lengths.
6. *Density.* `𝒥 = Π det J(a_ℓ)·Π_blocks det(B*T_UJ(a)⁻¹D_W)·Π_f|V_f|³ det A_f⁻¹`. `|∂_w log|` of the first factor is at most `X Σ|a'|`. For a block it is `|tr M⁻¹M'| ≤ Σ_ℓ 3·(105/100)|w_ℓ|(|C_x|+|C_y|)`, `C = M⁻¹B*T_U`; at the flat field `|C_x|+|C_y|` is the electrical resistance of one link of the block, at most 1; with the errors the constant is below 1.81. The last two factors give at most `3(1/r₀ + 1/α)Σ_fE_PΣ|a'|`, `r₀` the lower bound of `|V_f|`.

## 6. The programs

* [constants.py](mean/constants.py) runs the merged program `set140.py` and writes the constants of Review 140 by class. They are those at 1/360 and hold for smaller backgrounds.
* [response.c](mean/response.c) finds the witness for one class by conjugate gradients in fixed point and then computes, from the whole numbers `w₀, λ, λ_v` alone, the coefficients of `A` and all sums over `w`, rounded up. No floating point.
* [average.py](mean/average.py) computes the right side of the system for given averages, with every operation rounded up in units of `10⁻³⁰`, and checks `f(M*) ≤ 0.999M*` and `M* ≤ 1/10` of the bounds.

* **Second program, without shared code** (folder [own](mean/own)): `own_tables.py` takes the constants from the second constants program of Review 140 (`own140.py`) and the exact Green function of a block; `own_sums.c` reads only the witness `w₀, λ` and computes the remainder of (2) and all sums again: one row per link with its own list of columns, exact fractions over 46656² for the signed first order, sums over the paths path by path, the first-order table of a square from ordered products of quaternion units; `own_average.py` is the closing inequality derived again from sections 3 to 5. `compare.py` puts the 248 numbers of each kind side by side.

    ./run_all.sh 3000 4 OUT && python3 -B constants.py REPOSITORY_4D > constants.txt && python3 -I -B average.py constants.txt OUT

## 7. The numbers

Background 1/3000, `β = 9⁷`, boxes of 9⁴ blocks (one or two more in the directions of the observed link or square), 17 witnesses. Shares of `R` for links, of `r` for squares, rounded up; the second number is the value without feedback, `b/β`.

| kind | bound | without feedback | | kind | bound | without feedback |
|---|---|---|---|---|---|---|
| `i0` | 0.0139 | 0.0056 | | `s0` | 0.0262 | 0.0110 |
| `i1` | 0.0125 | 0.0047 | | `s1` | 0.0234 | 0.0089 |
| `i2` | 0.0145 | 0.0054 | | `s2` | 0.0248 | 0.0092 |
| `i3` | 0.0180 | 0.0065 | | `f0` | 0.0344 | 0.0129 |
| `c0` | 0.0242 | 0.0092 | | `f1` | 0.0352 | 0.0131 |
| `c1` | 0.0361 | 0.0132 | | `f2` | 0.0375 | 0.0139 |
| `c2` | 0.0501 | 0.0178 | | `k0` | 0.0426 | 0.0200 |
| **`c3`** | **0.0642** | 0.0223 | | `k1` | 0.0442 | 0.0206 |
| | | | | **`k2`** | **0.0466** | 0.0214 |

The second program accepts with `c3` at 0.0646 and `k2` at 0.0469. The sums of the two programs differ by less than 2 per cent in the large entries (other choices of the reading corner, other rounding; the largest relative difference in any entry is 13 per cent, in a small one).

So the theorem has the numbers `1/15 = 0.0666…` and `1/20 = 0.05`. About two thirds of each bound is feedback through the curved background.
For the hardest kind, `c3`: `Σ|w₀| = 11.50`, with repairs 12.10; remainder of (2) 0.028; `Σ|λ_f| = 7.26`; `Σ|v_f| = 0.0069`; row sum of `A` 0.92, of which first order 0.75, curvature 0.04, multiplier 0.04, second order of the mean conditions 0.03, flow 0.03, remainder 0.03. `√c_Λ ≤ 30.3`.

*How far this goes* (exploration, rescaled sums, not a claim): one tenth of the bounds would still come out near 1/2600; below about 1/2400 the system no longer closes.

[test_average.py](mean/test_average.py) damages the input in 12 ways (missing, repeated, negative or cut rows, wrong class or background, larger feedback, larger constants, `β = 9⁶`, a sharper claim); all are refused. The output is stored in [EXPECTED-average.txt](mean/EXPECTED-average.txt).

## 8. What was tested (floating point, not evidence)

| Item | Outcome |
|---|---|
| second derivative of one square in frames, first order and curvature with signs, 300 random cases ([unit.py](mean/unit.py)) | remainder at most 0.13 of the second-order bound |
| cubic part of one square, the four choices of the corner | agree with a numerical third derivative to 0.2 per cent |
| first and second derivative of the path mean with random link logarithms | first order removes 99 per cent; remainder far below `t²` |
| the comparison of section 4 as a whole ([endtoend.py](mean/endtoend.py)): random SU(2) background on the 12⁴ torus with angles 1/78 and 1/156 after a random gauge transformation, random field that obeys both conditions, witnesses for `c3` and `k2` | first-order sums with signs agree with the exact values; what is left is of second order (about 1 per cent of the first order at 1/156) |
| the lemma on `|u_ℓ|` in the same backgrounds | holds |

## 9. What is not checked

* The second reading is not finished. Both programs take the witness from `response.c`; that is harmless, because only the exact remainder counts. Both closing programs follow the same text: an error in the formulas of sections 3 to 5 would be in both.
* The theorem rests on Review 140 (constants, the density formula, the freedom of all `F_p²` at the same time) and through it on Reviews 131, 135, 137 and 139.
* The bounds are far from sharp: the true average has not been measured.
