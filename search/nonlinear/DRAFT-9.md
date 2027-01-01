# Draft 9: correlations of the full measure of one blocking step decay exponentially, down to an extremely small level (1 January 2027)

**Status: written, not read by anyone.** Written by an AI. Two whole-number programs (`decay/`) agree. **No second reading, no human review, no external review.** Until a second reader has derived it again, treat it as a claim.
It continues Reviews 142 to 144 (Drafts 5 to 7); notation as in Review 144. It uses neither a stationary background nor [Draft 8](DRAFT-8.md).

## 1. Statements

One blocking step, SU(2), four dimensions, blocks of `3⁴` sites, a torus with at least three blocks in every direction, Wilson action `S`. `C` is a coarse field, `V̂_f(W)` the direction of the mean over the paths of a face. The averages are fixed up to a narrow Gaussian: with `v_f = log(V̂_f(W)C_f⁻¹)`,

    μ(dW) = (1/𝒵) e^{−βS(W)} Π_f κ(v_f) ΠdW_ℓ,      κ(v) = const · e^{−|v|²/2τ²} for |v| ≤ 100τ, and 0 else,

`κ` a probability density for Haar measure, `e^{−1000000} ≤ τ ≤ 10⁻⁴β^{−1/2}`. So `κ` is much narrower than the fluctuations of the field, and the step does not change the partition function. This is the **full** measure: no cut, no small-field condition.

*Hypotheses for everything below:* `β ≥ 9²²`, and all squares of `C` have angles at most `10⁻¹⁰`. Put `q = e^{−β/(3·10¹⁰)}`, which is below `e^{−3·10¹⁰}`. A block is *bad* if it owns a square with an angle above `10⁻⁵`.

**Theorem I (bad blocks, uniformly).** In every volume, for every such `C` and every block `B`, `μ(B is bad) ≤ 2q`.

(Review 144 has such a bound only on average, or with a factor that grows with the volume.)

**Theorem J (decay).** Let `f` and `g` be bounded measurable functions of the links in two sets of blocks `D_f`, `D_g` (the links inside the blocks and between two blocks of the set), `d` the distance of the two sets in blocks (sum of the coordinate distances), `n` the smaller number of blocks. Then, in every volume,

    |Cov_μ(f,g)| ≤ sup|f| sup|g| √n (2d+5)² [ (41√β + 2·10⁷) e^{−(d−4)/25} + 17 e^{−β/(6·10¹⁰)} ].

So, with a length of **25 blocks**, correlations of the full measure decay exponentially until they reach the level `e^{−10¹⁰}`; that is for distances up to about `4·10¹¹` blocks.

**What this is not.**
* *Not decay to zero.* Beyond about `4·10¹¹` blocks the bound stops falling. True exponential decay for all distances needs an expansion in the bad blocks (section 7).
* *Not the mass gap.* It is the decay of the fluctuations of the fine field **when the block averages are given**. The blocked field itself, the next steps and the continuum are not touched. In one step this kind of decay is what one expects; the long correlations of the theory sit in `C`.
* `β ≥ 9²² ≈ 10²¹` is enormous, and `C` has to be flat everywhere, to `10⁻¹⁰`. At `β = 9²²` a typical size is `β^{−1/2} = 3·10⁻¹¹`, so in a large volume some squares of a typical coarse field are larger. Nothing is said about such fields.
* The averages are smeared with `κ`, not exact.
* The prefactor contains `√β`, because nothing is assumed about `f` and `g`, not even continuity.
* `YM4-27S`, `YM4-27` and the continuum stay OPEN. The checked range in `β` does not change.

## 2. Idea

Review 142 proves decay on a product set `K` of small fields: two copies of a random walk with the same noise, in the coordinates of the field, are pulled together by the curvature, also in a weighted distance. Two things kept this from the full measure. The set `K` was a cut; and the coordinates needed a background.
Here: (1) the coordinates `(b, x, v)` of Review 144 around the explicit comparison field are used; for small fields the action is convex there too. (2) Fields near a given place lie in `K` with probability `1 − (tiny)`, **whatever the volume**, by Theorem I. (3) Given the field outside a large box around `D_f`, the inside follows the measure on `K` with this boundary, up to a tiny probability; and that measure hardly feels its boundary.

## 3. Proof of Theorem I

*Clusters.* Let `D₀ = 1500`. Join two bad blocks if their distance is at most `2D₀`; the connected sets are the clusters of `Y(W)`. Let `γ` be a given set of blocks. **Claim:** `μ(γ is a cluster) ≤ q^{|γ|}`.

*Proof.* If `γ` is a cluster, every other block within the distance `2D₀` of `γ` is good. Use the repair of Review 144, section 3, for `γ` alone, and stop it at the distance `D₀`:

    u_B = e^{−d(B,γ)/25}  if d(B,γ) ≤ D₀,      u_B = 0  beyond;       u_f = max of its two blocks, but 0 if one of them has u = 0.

Blocks and faces with `u = 0` keep their fields. All estimates of Review 144, section 5, are local: they use squares inside blocks and between blocks with `u > 0`, and these are good. New are only the squares near the cut, whose blocks have partly `u > 0` and partly `u = 0`. They are good; a change of the links by `uλ` changes their action by at most `u(δ₁·4λ + 8λ²)`, `λ` the largest velocity of a link. Here `u ≤ e^{−1499/25}`, and there are at most `1.8·10¹³|γ|` such squares (the owner of such a square is at one of four distances); so the cut costs less than a millionth of one bad square for every block of `γ`.
The constants of Review 144 for the threshold `δ₁ = 10⁻⁵`, coarse angles `10⁻¹⁰`, `r = 1/25`, `β = 9²²`: the weights cost 0.411 of the action where 0.5 is saved; each bad block loses at least `4.642·10¹⁰` in the exponent, the Jacobian takes `4.71·10⁹`, densities and the block itself `1.1·10⁸`. So `4.16·10¹⁰ ≥ β/(3·10¹⁰)` is left, and more for larger `β`.
*The kernel.* Review 144 uses the uniform `κ` on a ball. Its proof needs: the same `v_f` before and after for outer faces; `v` at most `10⁻¹²` (here `100τ ≤ 10⁻²β^{−1/2}`); and for inner faces a bound of `sup κ/∫_{|v|≤a}κ` for `a = min(τ, 1/(10⁴β))`, which is at most `2/vol(a)`. All hold.
*Both sides of the comparison.* The rest of the field, beyond the distance `D₀`, is the same on both sides, with any number of other bad blocks in it. The repaired fields with small inner groups are some fields, so their total weight is at most `𝒵`. Each has only one origin: far blocks are unchanged, near blocks have unique coordinates. So no volume enters. ∎

*Sum.* There are at most `(e·N₀)^{k−1}` connected sets of `k` blocks through `B` in a graph where every block has at most `N₀ ≤ 6001⁴` neighbours. So `μ(B bad) ≤ Σ_k (eN₀)^{k−1}q^k ≤ 2q`, since `eN₀q ≤ 1/2`. ∎

## 4. The measure on small fields

**The set `K`.** Groups: for a block the internal field `b_B` (divergence 0), for a face `x_f` (sum 0) and `v_f`. Let `K` be the product of

    |b_ℓ| ≤ 1.6·10⁻⁵ on internal links,     |x_ℓ| ≤ 6.3·10⁻⁵ on crossing links,     |v_f| ≤ 100τ.

If a block is good, `b_B ∈ K`; if the two blocks of a face are good, `(x_f, v_f) ∈ K` (Review 143: at most `1.51·10⁻⁵` and `6.01·10⁻⁵`). In these coordinates, up to gauge transformations equal to 1 at the centres, which have Haar measure,

    μ restricted to K  ∝  e^{−V},      V = βS̃(b,x,v) + Σ_f|v_f|²/2τ² − log J.

**Norm.** `|η|²_* = (β/10)(Σ|b'_ℓ|² + Σ|x'_ℓ|²) + Σ|v'_f|²/4τ²` for a direction `η = (b',x',v')`.

**Proposition.** Let `φ` be a function on the groups (blocks at the points of the coarse lattice, faces in the middle between their blocks) that changes by at most 1/25 times the distance. On `K`

    D²V[e^φη, e^{−φ}η] ≥ |η|²_*,        0 ≤ D²V[η,η] ≤ 300|η|²_*.

*Proof.* Let `ω_ℓ` be the velocity of a link: `|b'_ℓ|`, or at most `|x'_ℓ| + |s_f'|`, `|s_f'| ≤ (1−K₀)⁻¹(K₀E_P[Σ|b'|+|x'|] + |v'_f|)`, `K₀ ≤ 2.3·10⁻⁴` the length of a path on `K`. As in Review 144, for one square with the four velocities carried to one corner, `ξ` their sum:

    D²S_p[η,η] ≥ |ξ|²cos θ − sin θ [(Σ₄ω)² + Σ|s_f''|],      |s_f''[η,η]| ≤ (1−K₀)⁻¹E_P[(Σ_Pω + |v'_f|)²],
    |D²S_p[η,η']| ≤ (Σ₄ω)(Σ₄ω') + sin θ Σ|s_f''[η,η']|,      with the same form for s''.                             (1)

On `K` the angles are at most 6.4, 15.9 and 25.3 times `10⁻⁵` inside blocks, across one face and at corners.
*Gain.* At corners drop `|ξ|²`. Elsewhere `|ξ|² ≥ 0.99|Dη|² − 99|ξ − Dη|²`, `Dη` the covariant curl of `(b',x')`: the shifts of the two crossing links cancel, and `ξ − Dη` is at most `3·6.4·10⁻⁵Σ₄ω`. With `I`, `G` the sums of `|Dη|²` inside blocks and across faces, this is `0.99(I+G)`.
*Weights.* As in Review 142, section 7: `D²S_p[e^φη,e^{−φ}η]` differs from `D²S_p[η,η]` by at most `2sinh²(σ)` times (1), `σ = 1/25` at corners, `1/50` across a face, 0 inside. `v'` and the Gaussian are one group, so its term `|v'|²/τ²` stays.
*Sums.* By the three inequalities of Review 144, section 4: `Σ|b'|² ≤ (100/199)I`, `Σn|b'|² ≤ (5/4)I`, and over a face `Σ|x'|² ≤ (27/10)G_f + (51/100)(I_B+I_B')`. An internal link lies in `n` face squares and `6−n` inside squares, a crossing link in at most 3 corner squares. In units of `β`:

| lost of | `I` | `G` |
|---|---|---|
| bending, sin θ(…) | 0.195 | 0.048 |
| weights | 0.216 | 0.141 |
| turning | 0.001 | 0.001 |
| **left** | **0.579** | **0.802** |

Since `Σ|b'|² + Σ|x'|² ≤ (0.503 + 8·0.51)I + 2.7G`, at least `0.126β` is left on every link; `0.1β` is used, the rest covers `D² log J`, which is a fixed number (below `10¹²`) against `β > 9·10²⁰`. (`J` is a product over blocks and faces. For a block it is the determinant of a matrix with 648 rows, `M₀` plus a part that is analytic in `b` and of size `|b|`, `‖M₀⁻¹‖ ≤ 4.5`; its second logarithmic derivative is below `10⁶`. For a face it is `Π(sin|b_ℓ|/|b_ℓ|)²` times the determinant of the `3×3` matrix `∂s/∂v`, whose derivatives are bounded by sums of products of velocities along paths with at most 11 links.) The directions `v'` enter with at most `10⁷β|v'|²`, which is small against `1/τ² ≥ 10⁸β`.
The upper bound: `(24·1.07 + …)β ≤ 26.1β ≤ 300·β/10`. ∎

**Decay on `K` with a frozen boundary.** Fix the groups outside a set `Λ` of blocks at values in `K`, and let `m` be the measure `∝ e^{−V}` for the inner groups on their part of `K`. Review 142, section 7 ("two copies"), uses only: `K` a product of convex bodies with 0 inside, `V` smooth, and the Proposition. So for `F`, `h` with continuous second derivatives, and `φ` as above,

    |Cov_m(F,h)| ≤ sup|e^{−φ}∇F|_* · sup|e^φ∇h|_*,                                                     (2)

`∇` the gradient for `|·|_*`. And Brascamp–Lieb: `Var_m h ≤ sup|∇h|²_*`.

**The boundary is forgotten.** Let `Λ` be the set of blocks within the distance `ρ = d−1` of `D_f`. Inner groups: the blocks of `Λ` and all faces that touch `Λ`. Let `ξ`, `ξ'` be two boundary values in `K`, `m_ξ`, `m_ξ'` the measures. Then for `|f| ≤ 1`

    |m_ξ(f) − m_0(f)| ≤ 300² |ξ|_* e^{−(d−4)/25}.                                                       (3)

*Proof.* Let `F` be the conditional expectation of `f` given all inner groups on which `f` does not depend. It is smooth, although `f` is not: `∂_ωF = −Cov(f, ∂_ωV)` under the conditional measure, so `|∂_ωF| ≤ (Var ∂_ωV)^{1/2} ≤ sup_η|D²V[η,ω]|/|η|_* ≤ 300|ω|_*`. Only groups within the distance 2 of `D_f` enter. Along `sξ`, `0 ≤ s ≤ 1`, which stays in `K`, `dm_{sξ}(F)/ds = −Cov(F,h)`, `h = ∂_sV`, and `|∇h|_* ≤ 300|ξ|_*`, only on groups at distances at least `ρ−1`. Use (2) with `φ = −(distance from D_f)/25`. ∎

## 5. Proof of Theorem J

*Gauge.* `μ` is invariant under gauge transformations equal to 1 at the centres, independently in every block. Averaging `f` and `g` over them changes neither `E f`, `E g` nor `E fg`, since `D_f` and `D_g` are disjoint. So let `f`, `g` be invariant. Let `n` belong to `f`.

Let `𝒢` be the field outside: the links of blocks not in `Λ` and of faces between two such blocks. `g` depends on `𝒢` only. With `f̄ = E[f|𝒢]`, for every number `a`,

    |Cov(f,g)| = |E (f̄ − a)(g − Eg)| ≤ 2 sup|g| · E|f̄ − a|.

Let `a = m_0(f)`. Let `A` be the event that all inner groups lie in `K`, and `ε` the probability that some block within the distance `d+2` of `D_f` is bad: by Theorem I `ε ≤ 2q·n(2d+5)⁴`. Except on an event of probability `ε + √ε`, the outer groups near `Λ` lie in `K`, and `P(A|𝒢) ≥ 1−√ε`. There, since conditioning on `A` and `𝒢` gives exactly `m_ξ`, and by (3),

    |f̄ − a| ≤ sup|f| (2√ε + 300²|ξ|_* e^{−(d−4)/25}).

`|ξ|²_* ≤ n(2d+5)⁴(β/(2·10⁷) + 10⁴)`: one block with its four faces has at most `4.84·10⁻⁸β` from the walls of `K` and `4·100²/4` from `v`. Together: `2·300²|ξ|_* ≤ √n(2d+5)²(41√β + 2·10⁷)` and `12√ε ≤ 17√n(2d+5)²e^{−β/(6·10¹⁰)}`. ∎

## 6. Programs and tests

[decay146.py](decay/decay146.py) and [own146.py](decay/own146.py) take the price of a bad block from the two programs of Review 144 with other constants. The curvature is the same formula in both; the kinds of squares, the paths, `sinh` and the cut are computed with different methods. Eleven common numbers agree to three parts in a hundred. [test_decay.py](decay/test_decay.py) tries 20 damaged copies; all are refused or move a number away from the other program.
*What the second program is worth:* the table of section 4 is checked as arithmetic, not as a derivation. It needs a reader.

Floating point, not evidence:
* [weights.py](decay/exploration/weights.py): the flat linear problem on a torus with 3 blocks per direction, all fields. Smallest eigenvalue without weights 0.753; with weights that fall by 1/25 per block 0.752 (the proof keeps 0.126); it becomes negative between 0.7 and 1 per block. So a length of about 1.5 blocks is possible for this kind of proof, and 25 is far from the truth.
* [forget.py](decay/exploration/forget.py): how the mean of the links follows a frozen boundary, flat lattice, 12 blocks along one axis: the largest mean falls by a factor of 4 to 12 per block (0.42, 0.036, 0.0041, 0.0008, 0.0002 at the distances 1 to 5); the proof gives 0.96 per block.
* [curvature.py](decay/exploration/curvature.py): second derivatives of the action in the coordinates `(b,x,v)` on SU(2) fields at the walls of `K`, in random and soft directions: equal to those of the flat lattice to four digits; at walls 3000 times wider still within five per cent.

## 7. What is missing for decay at all distances

Given the field on all bad blocks (the *environment*), the rest decays with (2) at every distance, however large the volume. What remains are correlations between the environment near `f` and near `g`. Bad blocks are a gas of rare clusters, each with weight at most `q^{|γ|}`, which interact through the small fields between them; by (2) the interaction decays too. A cluster expansion of this gas would give decay for all distances, with the length of 25 blocks or a little more. It needs bounds for the interaction of many clusters at the same time, not only of two. This is not done here.

## 8. What a reader should try to break

1. Section 3: is the repair of one cluster really local, and is the comparison free of the volume? The squares at the cut.
2. Section 4: (1), the directions `v'`, and the claim that `D² log J` is bounded by a fixed number.
3. That (2) holds with a frozen boundary and for the norm with two different scales.
4. (3): `F` instead of `f`; which groups enter; the constant 300.
5. Section 5: the event `A`, conditional measures, faces at the boundary of `Λ`.
6. Are `n` and `d` used consistently, and is the theorem trivial where it has to be (small `d`, small tori)?
