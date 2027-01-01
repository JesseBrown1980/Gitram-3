# Draft 6: every nearly flat field with the block averages of a much flatter background lies inside the safe set (1 January 2027)

**Status: read and repaired.** Written by an AI. A second AI agent of the same kind read the first version on 1 January, derived everything again and tried to break the theorem with SU(2) fields ([report](reader_20270101c/REPORT.md)): *Lemmas 1 and 2, Theorem E and the corollary are correct as stated; one clause of the table was not proved; the plan of section 6 failed as written*. The repairs are carried out (section 8) and were not read again. Two whole-number programs (`coverage/`). **No human review and no external review.**
It continues Reviews 137, 140 and 141 and [Draft 5](DRAFT-5.md); notation as there. It starts on the fields **outside** the set `Ω`, about which nothing was known so far: Review 137 says "it is not shown that every field of some given size lies in the image of `Ω`".

## 1. Statement

`U` is a constrained stationary background (its existence is assumed), `C_f = V_f(U)/|V_f(U)|` its block averages. The *angle* of a group element `e^X` is `|X| ≤ π`. `W` is any other field on the same lattice with the same block averages, `V_f(W)/|V_f(W)| = C_f` for every face.

**Theorem E (coverage).** Let the squares of `U` have angles at most 1/20000 and those of `W` at most `1/N`. (Only these angles are used, not that `U` is stationary.) Then there is a gauge transformation, equal to 1 at the block centres, that turns `W` into `U exp a(z)` with `z ∈ Z`, and

| `N` | bound of the links of `z` | so |
|---|---|---|
| 1300 | 0.00570 | `z ∈ Ω` (`1/173 = 0.00578`; squares 0.0014 of 0.0048) |
| 7400 | 0.00119 | `z` lies in the product set `z_ℓ` at most 1/3000 inside the blocks, `c_{f,B}` at most 10⁻⁵, `x_ℓ` at most 1/837 (lengths), on which all links are at most 1/820: a set of Theorem C of Draft 5 |

If both angles are at most 1/22000, `z` lies in the set `K` of Draft 5, section 8.

**Corollary.** A field with the averages of `U` that is not in the image of `Ω`, up to gauge transformations equal to 1 at the block centres, has at least one square with an angle above 1/1300. This square alone has the action `1 − cos(1/1300) > 2.9·10⁻⁷`; with `β = 9¹⁰` the factor `e^{−βS}` of this square is below `e^{−1000}`.

**What this is not.**
* It says what fields outside `Ω` look like. It does **not** bound their weight: the rest of the field may have less action than `U`, and the number of places where something can go wrong grows with the volume. That is the next step (section 6).
* The background must be flatter than in Draft 5: 1/20000 instead of 1/3000. **The theorem is not about every nearly flat field.** A slowly varying field with curvature 1/1300 has averages that belong to no background with angles 1/20000, and nothing is said about it.
* At `β = 9⁷` the square above costs only a factor of about 1/4. The corollary is useful for large `β` only.
* `YM4-27S`, `YM4-27` and the continuum stay OPEN.

## 2. The linear problem has whole numbers as answer

Flat field, one block or two neighbouring blocks, one component. `k` is the number of nonzero transverse coordinates of a link.

**Lemma 1.** (a) If the divergence of `b` vanishes inside a block and every square of the block has curl at most `G`, then `|b_ℓ| ≤ (3/2)G` for every link of the block.
(b) If this holds in both blocks, every square of the two blocks and between them has curl at most `G`, and the mean over the paths of the face of the signed sum of `b` is at most `m`, then `|b_ℓ| ≤ (3+k)G + m` for a crossing link.

*Proof of (a).* For a field without divergence on the block (the centre included, since all divergences add up to 0) `curlᵀcurl b = Δb`, where `Δ` acts on the component `b_0` as `L_0 + Σ_jΔ_j`: `L_0 = [[2,−1],[−1,2]]` on the two links in the direction 0 and `Δ_j` the Laplacian of the path with three points. So `b_0 = Σ_j∫_0^∞ e^{−tL_0}Π_ie^{−tΔ_i} ∇_jᵀF_j dt`, with `F_j` the curl in the plane `0j`. The kernels are positive; the rows of `e^{−tL_0}` add up to `e^{−t}`, those of `e^{−tΔ_i}` to 1. The differences of the kernel of `e^{−tΔ_j}` add up in absolute value to `e^{−t}` from an end point of the path and to `2e^{−3t}` from its middle. Since `∫e^{−2t} = ∫2e^{−4t} = 1/2`, each of the three directions `j` gives `G/2`. ∎
*(b)* is proved by a certificate: numbers `g` on the 486 squares and `v` on the 160 sites with `e_ℓ − mean = curlᵀg + grad v`, `Σ|g| = 3+k`. Both programs find them with `curlᵀcurl + grad gradᵀ` and compute the remainder exactly (below `10⁻⁹`; the bounds used are 1.500001 and 3.000001 to 6.000001). ∎
For vectors apply the lemma to the component along `b_ℓ`. A linear program shows that no smaller numbers are possible; SU(2) fields with one colour attain `3/2` and `3, 4, 5, 6` exactly (section 5).

**An identity (found by the reader).** *The mean over the paths of a face, restricted to the internal links of one block, is the gradient of a function on the sites.* Both programs check it on all 216 links of both blocks, in whole numbers. So on a field without divergence inside the blocks this part of the mean vanishes: the mean in (b) is the mean over the 27 crossing links alone, and the shift `c_{f,B}` of Draft 5, section 6, is zero to first order. Over a curved `U` an insertion at a link of a path differs from `b_ℓ` by at most `(Σ_P|u|)|b_ℓ|`, so

    |c_{f,B}| ≤ (1−Λ)⁻¹ E_P[(Σ_P|u|)(Σ_{P∩B}|b|)].                                                     (1)

## 3. Small rules

**Lemma 2.** If `Σ|X_i| ≤ 15/100`, then `|log(e^{X_1}…e^{X_n}) − ΣX_i| ≤ (11/10)Σ_{i<j}|X_i||X_j|`.
*Proof.* Two factors: `Z(t) = log(e^Xe^{tY})` has `Z' = J(Z)⁻¹Y` and `|J(Z)⁻¹Y − Y| ≤ s|Z×Y|`, `s = (1+((1−θcot θ)/θ)²)^{1/2} ≤ 1.0013`, `θ = |Z|`. For `D = Z − X − tY`, `|D|' ≤ s(|X||Y| + |D||Y|)`, so `|D(1)| ≤ |X|(e^{s|Y|} − 1) ≤ 1.09|X||Y|`. For more factors add one at a time; the logarithm of a partial product is at most the sum of the lengths. ∎

**Frames.** In a block let `Q_x` be the direction of the mean of all shortest paths from the centre to `x`. By the lemma of Review 141, section 4, an internal link of a field with angles at most `δ` has, in these frames, the form `e^{u}`, `|u| ≤ (1001/1000)(j/2)δ/(1−18δ²)`, `j ≤ 3` its number of nonzero transverse coordinates.
*Crossing links.* Put the frames of the second block into those of the first by `C_f`: `Q''_y = C_fQ'_y`. A crossing link is then `e^{u}`, where `|u|` is the angle between the direction of `M_xU_ℓM'_y*` (the mean of all paths centre – shortest – `x` – `ℓ` – `y` – shortest – centre) and that of `V_f`. Compare both means with the product along the axis. Take the transverse letters out of a path one by one, the last one that goes out first: each sweeps one square for every link in direction 0 between its two occurrences, and one for every other letter that comes back before it without having gone out after it. The mean number of squares is `2k + k(k−1)/4` for the paths through `ℓ` and 8 for `V_f`. So `|u|` is at most the sum of the two, times `δ`, plus cubic terms: at most `15.5δ`. This is a rough bound (the sharp constant is about 7.3); for `W` it is used for the start only.

## 4. Proof of Theorem E

`δ_U, δ_W` are the two angles, `u_ℓ` the links of `U` in its frames.

**1. A first gauge.** Let `h_x = (Q^U_x)⁻¹Q^W_x`, 1 at the centres. In the frames of `U` the links of `W^h` are those of `W` in its own frames, `e^{w⁰}`, with the bounds of section 3 for `δ_W`. Here the equality of the averages is used: both fields have the same `C_f`.

**2. Into the slice.** Turn by `e^{η_x}` in the frames, `η = 0` at the centres, and write the result as `e^{w_ℓ} = e^{u_ℓ/2}e^{b_ℓ}e^{u_ℓ/2}`. Then the field is `U exp a` with `|a_ℓ| = |b_ℓ|`, and the block condition of Review 131 for `a` is exactly: the flat divergence of `b` vanishes at the 80 sites. With `K = (B*B)⁻¹B*`, `B` the flat gradient, this is a fixed point of `η ↦ −K(b(η) − Bη)`. By Lemma 2, `b(η) − Bη = w⁰ − u +` (products of two lengths). `Σ_ℓ|K_{xℓ}|j_ℓ/2 ≤ 4.7512` and `Σ_ℓ|K_{xℓ}| ≤ 5.3655`, so the map sends the ball `|η_x| ≤ ρ`, `ρ ≤ 5(δ_U+δ_W)`, into itself. Brouwer's theorem gives `η`. One generator per block serves all its eight faces, because only internal links fix it; in the second block of a face everything is turned by the one rotation `C_f`. So now `b` has no divergence inside the blocks, and there is a first bound of all `|b_ℓ|` (at most 0.021 for `N = 1300`).

**3. The true size.** In the frames the product around a square is conjugate to the square of the field. By Lemma 2 for `W`, for `U`, and for `w = log(e^{u/2}e^be^{u/2})`, the curl of `b` is at most `δ_U + δ_W` plus products of two lengths. This gives `G`.
On a path of a face the product in the frames is `U_PC_f⁻¹`. Since `C_f` is the direction of the mean, the imaginary part of the mean of these products is 0, for `U` and for `W`. By Lemma 2 and `|Im e^Z − Z| ≤ |Z|³/6` the mean of the signed sum of `b` is a sum of products of at least two lengths. This gives `m`.
Lemma 1 then bounds `b` by the first bound: inside the blocks first, where only their own squares are needed, then between them. Insert the new bounds and repeat. The bounds decrease to the values of the table; each round is an implication, so nothing has to converge.

**4. Back to `z`.** Let `A_f(0)y_f = Dg_f(U)[a]` and `z = a − τy`. Then `z ∈ Z`. Since `g_f(U exp a) = 0 = g_f(U)`, Taylor's formula gives `|Dg_f(U)[a]| ≤ ½E_P(Σ_P|a_ℓ|)²`, so `y` is of second order (below 0.0001). All `|a_ℓ|` are below 1/145; with this cap and links of `z` up to 0.00570 the lift of Review 139, section 3, is unique, so `a = a(z)`.
`Φ_p(a)` is the sum of the four velocities carried to one corner, and the product of their exponentials is `W_pU_p⁻¹` read from there. So `|Φ_p(a)| ≤ δ_U + δ_W +` (products), and `|Φ_p(z)| ≤ |Φ_p(a)| + 2|y|` or `4|y|`. ∎

**5. The product sets.** `x_f = z_cr − τ_fc_f`, so `|x_ℓ| ≤ |z_ℓ| + |c_{f,B}| + |c_{f,B'}|`, and (1) gives `|c_{f,B}| ≤ 1.8·10⁻⁶` at `N = 7400`. ∎

*Locality.* The bounds for the links of one block need only the squares of this block, for `U` and `W`; those for a face the squares of its two blocks and between them and the equality of its averages; those for a corner square its four blocks and four faces. So they also hold in a region where only the squares near it are nearly flat.

## 5. Programs and tests

[cover143.py](coverage/cover143.py) (certificates by conjugate gradients in whole numbers, generator by elimination without fractions) and [own143.py](coverage/own143.py) (one elimination with rounding per region; the remainders are computed exactly in both). Their 19 common numbers agree to one part in a thousand. Limits: with a background at 1/20000, `N = 1200` is refused for `Ω` and `N = 7100` for 1/820. [test_cover.py](coverage/test_cover.py) runs both, compares them and tries 21 damaged copies: each is refused or changes a common number.
*What the second program is worth:* the certificates, the generator and the identity are checked independently. The nonlinear estimates are the same formulas written twice; they were derived again by the reader, with the same numbers (0.005605 with finer bookkeeping).
Floating point, not evidence: by the reader, on a torus with all 64 faces at once, with the averages matched and random gauges, flat and curved `U`: the largest link of `z` is exactly 3, 4, 5 and 6 times `δ_U+δ_W` for the extremal fields and was never larger; the theorem allows about 6.95. [sharp.py](coverage/sharp.py) shows the same on two blocks.

## 6. The way from here to the fields outside

The aim: for large `β` and very flat backgrounds the **full** conditional measure, not cut off, has the same free energy per block as the measure on the nearly flat fields, up to a tiny number. Nothing of this section is proved.

The first version of this section had a plan that fails, as the reader showed. (a) The bad region was defined by an energy averaged over neighbours. Put the same action into the eight neighbours of one block: then only the block in the middle is bad, it contains no action, and no repair inside it can save any. (b) "The bad fields have at most the volume of the group": the averages are fixed, and the density of `V_f/|V_f|` for wild fields is not bounded by 1.

The plan now:
1. *Bad blocks* are those that own a square bent by more than a fixed angle. Each has a fixed action of its own. Everywhere else the field is `U exp a`, by this draft.
2. *Repair with weights.* Put `a = 0` at the bad blocks, and elsewhere shrink `z` by a factor `1 − u`, `u = e^{−(distance)/w}`. Interpolation towards `U` lowers the action of every square by a share `u`; the differences of `u` between neighbours cost less than this if `w` is large. So the action falls by at least that of the bad blocks, wherever the other action is. This answers (a).
3. *Counting.* Shrinking has the Jacobian `Π(1−u)^{−dim}`, a constant for each bad block. It has to be paid by the action, which fixes the size of `β`.
4. *The averages* are fixed up to a tiny `η` instead of exactly. Then the density is at most `1/vol(η)`, which costs only `log(1/η)` per face. This answers (b).
5. *Sum.* If each set `Y` of bad blocks costs `q^{|Y|}`, all together cost at most `(1+q)^N`.

First estimate of the sizes: `β` of the order `9²⁰`, backgrounds flatter than `10⁻¹⁰`. These are constants that do not depend on the volume, and both scales fit together (a typical angle at this coupling is about `β^{−1/2}`); but they are far from the `9⁷` of the earlier reviews.

## 7. What is not checked

* The repairs of section 8 were not read again.
* The existence of `U` is assumed, here with angles at most 1/20000.
* It rests on the lemma about frames of Review 141 and on the lift of Review 139. The reader derived the frames again, not the other reviews as a whole.

## 8. The second reading

| Finding | Repair |
|---|---|
| `N = 7400`: a bound of the links is not membership in a product set | product set given; the identity of section 2 and (1) |
| The sentence about `K` was three times stricter than needed | 1/22000 instead of 1/60000 |
| "Same results to all printed digits" was false for the first bound (0.0286 and 0.0209); the first program stopped too early in its search for `ρ` | corrected, 0.021; the numbers of the theorem do not change |
| "True fields come within ten per cent": they attain the constants; the ten per cent were noise added by the test | corrected |
| The plan of section 6 fails at two places | new plan |
| The title claimed too much | changed; a class of fields that the theorem does not treat is named |
| Used but not said: stationarity is not needed, one generator for eight faces, the cap of the lift, the hypotheses for locality | said |
| No replay test; missing guards in the programs | `test_cover.py`; guards added |
