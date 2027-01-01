# Draft 6: every nearly flat field lies inside the safe set (1 January 2027)

**Status: draft, not read by anyone but its author.** Written by an AI. Two whole-number programs without shared code (`coverage/`). No human review, no external review.
It continues Reviews 137, 140 and 141 and [Draft 5](DRAFT-5.md); notation as there. It starts on the fields **outside** the set `Ω`, about which nothing was known so far: Review 137 says "it is not shown that every field of some given size lies in the image of `Ω`".

## 1. Statement

`U` is a constrained stationary background (its existence is assumed), `C_f = V_f(U)/|V_f(U)|` its block averages. The *angle* of a group element `e^X` is `|X| ≤ π`. `W` is any other field on the same lattice with the same block averages, `V_f(W)/|V_f(W)| = C_f` for every face.

**Theorem E (coverage).** Let the squares of `U` have angles at most 1/20000 and those of `W` at most `1/N`. Then there is a gauge transformation, equal to 1 at the block centres, that turns `W` into `U exp a(z)` with `z ∈ Z`, and

| `N` | bound of the links of `z` | so |
|---|---|---|
| 1300 | 0.00570 | `z ∈ Ω` (`1/173 = 0.00578`; squares 0.0014 of 0.0048) |
| 7400 | 0.00119 | all links at most 1/820, as Theorem C of Draft 5 needs |

If both angles are at most 1/60000, `z` lies in the set `K` of Draft 5, section 8.

**Corollary.** A field with the averages of `U` that is not in the image of `Ω` has at least one square with an angle above 1/1300. This square alone has the action `1 − cos(1/1300) > 2.9·10⁻⁷`; with `β = 9¹⁰` the factor `e^{−βS}` of this square is below `e^{−1000}`.

**What this is not.**
* It says what fields outside `Ω` look like. It does **not** bound their weight: the rest of the field may have less action than `U`, and the number of places where something can go wrong grows with the volume. That is the next step (section 6).
* The background must be flatter than in Draft 5: 1/20000 instead of 1/3000.
* At `β = 9⁷` the square above costs only a factor of about 1/4. The corollary is useful for large `β` only.
* `YM4-27S`, `YM4-27` and the continuum stay OPEN.

## 2. The linear problem has whole numbers as answer

Flat field, one block or two neighbouring blocks, one component. `k` is the number of nonzero transverse coordinates of a link.

**Lemma 1.** (a) If the divergence of `b` vanishes inside a block and every square of the block has curl at most `G`, then `|b_ℓ| ≤ (3/2)G` for every link of the block.
(b) If this holds in both blocks, every square of the two blocks and between them has curl at most `G`, and the mean over the paths of the face of the signed sum of `b` is at most `m`, then `|b_ℓ| ≤ (3+k)G + m` for a crossing link.

*Proof of (a).* For a field without divergence on the block (the centre included, since all divergences add up to 0) `curlᵀcurl b = Δb`, where `Δ` acts on the component `b_0` as `L_0 + Σ_jΔ_j`: `L_0 = [[2,−1],[−1,2]]` on the two links in the direction 0 and `Δ_j` the Laplacian of the path with three points. So `b_0 = Σ_j∫_0^∞ e^{−tL_0}Π_ie^{−tΔ_i} ∇_jᵀF_j dt`, with `F_j` the curl in the plane `0j`. The kernels are positive; the rows of `e^{−tL_0}` add up to `e^{−t}`, those of `e^{−tΔ_i}` to 1. The differences of the kernel of `e^{−tΔ_j}` add up in absolute value to `e^{−t}` from an end point of the path and to `2e^{−3t}` from its middle. Since `∫e^{−2t} = ∫2e^{−4t} = 1/2`, each of the three directions `j` gives `G/2`. ∎
*(b)* is proved by a certificate: numbers `g` on the 486 squares and `v` on the 160 sites with `e_ℓ − mean = curlᵀg + grad v`, `Σ|g| = 3+k`. Both programs find them with `curlᵀcurl + grad gradᵀ` and compute the remainder exactly (below `10⁻⁹`; the bounds used are 1.500001 and 3.000001 to 6.000001). ∎
A linear program shows that no smaller numbers are possible, and true fields come within ten per cent (section 5).

## 3. Small rules

**Lemma 2.** If `Σ|X_i| ≤ 15/100`, then `|log(e^{X_1}…e^{X_n}) − ΣX_i| ≤ (11/10)Σ_{i<j}|X_i||X_j|`.
*Proof.* Two factors: `Z(t) = log(e^Xe^{tY})` has `Z' = J(Z)⁻¹Y` and `|J(Z)⁻¹Y − Y| ≤ s|Z×Y|`, `s = (1+((1−θcot θ)/θ)²)^{1/2} ≤ 1.0013`, `θ = |Z|`. For `D = Z − X − tY`, `|D|' ≤ s(|X||Y| + |D||Y|)`, so `|D(1)| ≤ |X|(e^{s|Y|} − 1) ≤ 1.09|X||Y|`. For more factors add one at a time; the logarithm of a partial product is at most the sum of the lengths. ∎

**Frames.** In a block let `Q_x` be the direction of the mean of all shortest paths from the centre to `x`. By the lemma of Review 141, section 4, an internal link of a field with angles at most `δ` has, in these frames, the form `e^{u}`, `|u| ≤ (1001/1000)(j/2)δ/(1−18δ²)`, `j ≤ 3` its number of nonzero transverse coordinates.
*Crossing links.* Put the frames of the second block into those of the first by `C_f`: `Q''_y = C_fQ'_y`. A crossing link is then `e^{u}`, where `|u|` is the angle between the direction of `M_xU_ℓM'_y*` (the mean of all paths centre – shortest – `x` – `ℓ` – `y` – shortest – centre) and that of `V_f`. Compare both means with the product along the axis. Take the transverse letters out of a path one by one, the last one that goes out first: each sweeps one square for every link in direction 0 between its two occurrences, and one for every other letter that comes back before it without having gone out after it. The mean number of squares is `2k + k(k−1)/4` for the paths through `ℓ` and 8 for `V_f`. So `|u|` is at most the sum of the two, times `δ`, plus cubic terms: at most `15.5δ`. This is a rough bound, used for the start only.

## 4. Proof of Theorem E

`δ_U, δ_W` are the two angles, `u_ℓ` the links of `U` in its frames.

**1. A first gauge.** Let `h_x = (Q^U_x)⁻¹Q^W_x`, 1 at the centres. In the frames of `U` the links of `W^h` are those of `W` in its own frames, `e^{w⁰}`, with the bounds of section 3 for `δ_W`. Here the equality of the averages is used: both fields have the same `C_f`.

**2. Into the slice.** Turn by `e^{η_x}` in the frames, `η = 0` at the centres, and write the result as `e^{w_ℓ} = e^{u_ℓ/2}e^{b_ℓ}e^{u_ℓ/2}`. Then the field is `U exp a` with `|a_ℓ| = |b_ℓ|`, and the block condition of Review 131 for `a` is exactly: the flat divergence of `b` vanishes at the 80 sites. With `K = (B*B)⁻¹B*`, `B` the flat gradient, this is a fixed point of `η ↦ −K(b(η) − Bη)`. By Lemma 2, `b(η) − Bη = w⁰ − u +` (products of two lengths). `Σ_ℓ|K_{xℓ}|j_ℓ/2 ≤ 4.7512` and `Σ_ℓ|K_{xℓ}| ≤ 5.3655`, so the map sends the ball `|η_x| ≤ ρ`, `ρ` slightly above `4.76(δ_U+δ_W)`, into itself. Brouwer's theorem gives `η`. So now `b` has no divergence inside the blocks, and there is a first bound of all `|b_ℓ|` (at most 0.029 for `N = 1300`).

**3. The true size.** In the frames the product around a square is conjugate to the square of the field. By Lemma 2 for `W`, for `U`, and for `w = log(e^{u/2}e^be^{u/2})`, the curl of `b` is at most `δ_U + δ_W` plus products of two lengths. This gives `G`.
On a path of a face the product in the frames is `U_PC_f⁻¹`. Since `C_f` is the direction of the mean, the imaginary part of the mean of these products is 0, for `U` and for `W`. By Lemma 2 and `|Im e^Z − Z| ≤ |Z|³/6` the mean of the signed sum of `b` is a sum of products of at least two lengths. This gives `m`.
Lemma 1 then bounds `b` by the first bound: inside the blocks first, where only their own squares are needed, then between them. Insert the new bounds and repeat. The bounds decrease to the values of the table; each round is an implication, so nothing has to converge.

**4. Back to `z`.** Let `A_f(0)y_f = Dg_f(U)[a]` and `z = a − τy`. Then `z ∈ Z`. Since `g_f(U exp a) = 0 = g_f(U)`, Taylor's formula gives `|Dg_f(U)[a]| ≤ ½E_P(Σ_P|a_ℓ|)²`, so `y` is of second order (below 0.0001). All links are below 1/145, where the lift of Review 139, section 3, is unique; so `a = a(z)`.
`Φ_p(a)` is the sum of the four velocities carried to one corner, and the product of their exponentials is `W_pU_p⁻¹` read from there. So `|Φ_p(a)| ≤ δ_U + δ_W +` (products), and `|Φ_p(z)| ≤ |Φ_p(a)| + 2|y|` or `4|y|`. ∎

*Locality.* The estimates for one block use only its squares, those for a face only the squares of the two blocks and between them. So the bounds also hold in a region where only the squares near it are nearly flat. Section 6 needs this.

## 5. Programs and tests

[cover143.py](coverage/cover143.py) (certificates by conjugate gradients in whole numbers, generator by elimination without fractions) and [own143.py](coverage/own143.py) (one elimination with rounding per region; the remainders are computed exactly in both). Same results to all printed digits. Limits: with a background at 1/20000, `N = 1200` is refused for `Ω` and `N = 7100` for 1/820.
Floating point, not evidence ([sharp.py](coverage/sharp.py)): the extremal fields of the linear program, disturbed at random and made into SU(2) fields, have links of 2.7, 3.6, 4.5 and 5.4 times their largest angle; the bounds are 3, 4, 5 and 6.

## 6. The way from here to the fields outside

The aim: for large `β` and very flat backgrounds the **full** conditional measure, not cut off, has the same free energy per block as the measure on `Ω`, up to a tiny number. A plan, nothing of it proved:
1. *This draft.* Outside `Ω` some square is bent by more than 1/1300; where all squares are flatter, the field is `U exp a` with small `a`, also locally.
2. *Choice of the bad region.* For a field `W` let the energy near a block be the sum of the actions of all squares, weighted by `e^{−(distance)}`. The bad region `Y` is where this is above a threshold. So every block of `Y` costs a fixed amount of action, and outside `Y` the field is in the chart.
3. *Repair.* Replace `W` in `Y` by a field of the chart that agrees with `W` outside. Show that the action falls by at least a fixed amount for each block of `Y`. Here the decay of Draft 5 or a slowly changing cut-off is needed, and the background has to be much flatter than `√(action per block)`.
4. *Counting.* Compare the integrals over the inside of `Y`. The bad fields have at most the volume of the group, 1; the good ones have about `β^{−3/2}` per link, so very roughly `e^{−15000}` per block at `β = 9¹⁴`. This is why `β` has to be large: the action saved has to be larger.
5. *Sum.* If each `Y` costs `e^{−c|Y|}`, the sum over all subsets of `N` blocks is at most `(1+e^{−c})^N`. No further geometry is needed.

A first estimate of the sizes: `β` of the order `9¹³` to `9¹⁵`, backgrounds flatter than `10⁻⁵` to `10⁻⁶`. These are constants, and at weak coupling `β` is as large as one likes; but they are far from the `9⁷` of the earlier reviews.

## 7. What is not checked

* Nobody has read this draft. The steps to attack first: the count of squares for the crossing links (section 3), the fixed point (section 4, step 2), the use of the averages in the frames (step 3).
* The existence of `U` is assumed, here with angles at most 1/20000.
* It rests on the lemma about frames of Review 141 and on the lift of Review 139.
