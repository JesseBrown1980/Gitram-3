# Draft 9: given the block averages, over a nearly flat coarse field and for β ≥ 9²², correlations of the full measure of one blocking step decay exponentially, down to an extremely small level (1 January 2027)

**Status: written proof, read by a second AI agent of the same kind, repaired.** Written by an AI. The reader derived sections 3, 4 and 5 before it opened the programs, recomputed the constants with its own programs and looked for counterexamples ([report](reader_20270101f/REPORT.md)): *Theorems I and J are correct as stated; no false estimate, no hidden factor of the volume; one sentence of section 7 does not follow*. On 2 January another AI, used by the owner, made a targeted reading of the repaired text and ran the tests again ([reading](outside_20270102/YM4-Drafts9-10-independent-reading.md)): *no counterexample to I or J*; it asked for one more precise condition at the boundary and supplied the estimate of the densities in section 4. The repairs are carried out (section 9); those of 2 January were not read again. Two whole-number programs (`decay/`) agree. **No human review, no external review.**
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

So **from about 1100 blocks on** (at `β = 9²²`, `n = 1`; more for larger `β` or `n`, like `12.5·log(βn)`) the bound falls by a factor `e` every **25 blocks**, until it reaches the level `e^{−10¹⁰}`; that is for distances up to about `4·10¹¹` blocks, as long as `log n ≤ 10¹⁰`. Below 1100 blocks it is weaker than the trivial bound `sup|f| sup|g|`; on a cubic torus with fewer than 544 blocks per direction it says nothing.

**What this is not.**
* *Not decay to zero.* Beyond about `4·10¹¹` blocks the bound stops falling. Exponential decay for all distances is not shown here; section 7 says what is missing.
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

Blocks and faces with `u = 0` keep their coordinates. (At a face next to a block with `u > 0` the links still move a little with the shift `s_f`, by at most `uλ`; this is counted below.) All estimates of Review 144, section 5, are local: they use squares inside blocks and between blocks with `u > 0`, and these are good. New are only the squares near the cut, whose blocks have partly `u > 0` and partly `u = 0`. They are good; a change of the links by `uλ` changes their action by at most `u(δ₁·4λ + 8λ²)`, `λ` the largest velocity of a link. Here `u ≤ e^{−1499/25}`, and there are at most `1.76·10¹³|γ|` such squares (the owner of such a square is at one of four distances); so the cut costs less than a millionth of one bad square for every block of `γ`.
The constants of Review 144 for the threshold `δ₁ = 10⁻⁵`, coarse angles `10⁻¹⁰`, `r = 1/25`, `β = 9²²`: the weights cost 0.4111 of the action where 0.5 is saved; each bad block loses at least `4.642·10¹⁰` in the exponent, the Jacobian takes `4.72·10⁹`, densities and the block itself `1.1·10⁸`. So `4.16·10¹⁰ ≥ β/(3·10¹⁰)` is left, and more for larger `β`.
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

(The table contains two allowances: `(a+b)² ≤ 1.01a² + 101b²` splits off the directions `v'`, and `s_f''` is counted at face squares although it cancels there.) Since `Σ|b'|² + Σ|x'|² ≤ (0.503 + 8·0.51)I + 2.7G`, at least `0.126β` is left on every link; `0.1β` is used, the rest covers `D² log J`, a fixed number (see *Densities*, below `10¹²`) against `β > 9·10²⁰`. The directions `v'` enter with at most `10⁷β|v'|²` (both programs: `6.6·10⁴β|v'|²`), which is small against `1/τ² ≥ 10⁸β`.
The upper bound: `(24·1.07 + …)β ≤ 26.1β ≤ 300·β/10`. ∎

*Densities* (estimate by the owner's other AI, derived again and computed in both programs). `J` is a product over blocks and faces. For a matrix `M` with `m` rows along a unit line, `|(log|det M|)''| ≤ m(‖M⁻¹‖‖M''‖ + ‖M⁻¹‖²‖M'‖²)`.
A block: `M` maps the gauge part `η` (0 at the centre) and the slice part `t` to the velocities `η_x − Ad(e^{b})η_y + (∫₀¹Ad(e^{sb})ds)t` of the 216 links, 648 rows. At `b = 0` the two parts are orthogonal and `‖M₀⁻¹‖ ≤ √20`. `Ad(e^{b})` has derivatives of norm at most 2 and 4, the integral 1 and 4/3, and a site is the end of at most four links; so `‖M'‖ ≤ 2·2+1`, `‖M''‖ ≤ 2·4+4/3`, and on `K` `‖M⁻¹‖ < 5`. Together at most `437400`.
A face: up to constants `J_f = Π_ℓ j(x_ℓ+s_f)·|det H_v|/|det H_s|`, `j(y) = (sin|y|/|y|)²`, `H(s,b,x,v)` the imaginary part of the mean of the paths times `e^{−v}`; `H = 0` defines `s_f`. A path has at most ten internal links, one crossing link and `e^{−v}`, so its velocities add up to at most 12, `|s_f'| ≤ 13`, with the shift at most 25, `|s_f''| ≤ 700`. With `|∇log j| ≤ 1`, `‖D²log j‖ ≤ 2` this gives at most `6.1·10⁴`. (Haar measure for `v` adds 2.)
A block enters eight faces, and the weights cost at most a factor 2: in all below `2·10⁶`. Measured along random unit directions at the walls of `K` ([density.py](decay/exploration/density.py), floating point): about 1.4 for a block; 0.1 for a face, 18 for directions that move only `v` or a few links.

**Decay on `K` with a frozen boundary.** Fix the groups outside a set `Λ` of blocks at values in `K`, and let `m` be the measure `∝ e^{−V}` for the inner groups on their part of `K`. Review 142, section 7 ("two copies"), uses only: `K` a product of convex bodies with 0 inside, `V` smooth, and the Proposition. So for `F`, `h` with continuous second derivatives, and `φ` as above,

    |Cov_m(F,h)| ≤ sup|e^{−φ}∇F|_* · sup|e^φ∇h|_*,                                                     (2)

`∇` the gradient for `|·|_*`. And Brascamp–Lieb: `Var_m h ≤ sup|∇h|²_*`.

**The boundary is forgotten.** Let `Λ` be the set of blocks within the distance `ρ = d−1` of `D_f`. Inner groups: the blocks of `Λ` and all faces that touch `Λ`. Only outer groups that share a square with an inner group enter the measure of the inner groups; they lie at the distances `d` to `d+1` from `D_f`. Let `ξ` be their values, in `K`, `|ξ|_*` the norm of **these** groups only, and `m_ξ` the measure. Then for `|f| ≤ 1` and `d ≥ 3`

    |m_ξ(f) − m_0(f)| ≤ 300² |ξ|_* e^{−(d−4)/25}.                                                       (3)

*Proof.* Let `F` be the conditional expectation of `f` given all inner groups on which `f` does not depend. For `d ≥ 3` no outer group shares a square with a group of `f`, so `F` does not depend on `ξ`. It is smooth, although `f` is not: `∂_ωF = −Cov(f, ∂_ωV)` under the conditional measure, so `|∂_ωF| ≤ (Var ∂_ωV)^{1/2} ≤ sup_η|D²V[η,ω]|/|η|_* ≤ 300|ω|_*`. Only groups within the distance 2 of `D_f` enter. Along `sξ`, `0 ≤ s ≤ 1`, which stays in `K`, `dm_{sξ}(F)/ds = −Cov(F,h)`, `h = ∂_sV`, and `|∇h|_* ≤ 300|ξ|_*`, only on groups at distances at least `ρ−1`. Use (2) with `φ = −(distance from D_f)/25`. ∎

## 5. Proof of Theorem J

For `d ≤ 2` the theorem is trivial, since `|Cov(f,g)| ≤ sup|f| sup|g|`; let `d ≥ 3`.
*Gauge.* `μ` is invariant under gauge transformations equal to 1 at the centres, independently in every block. Averaging `f` and `g` over them changes neither `E f`, `E g` nor `E fg`, since `D_f` and `D_g` are disjoint. So let `f`, `g` be invariant. Let `n` belong to `f`.

Let `𝒢` be the field outside: the links of blocks not in `Λ` and of faces between two such blocks. `g` depends on `𝒢` only. With `f̄ = E[f|𝒢]`, for every number `a`,

    |Cov(f,g)| = |E (f̄ − a)(g − Eg)| ≤ 2 sup|g| · E|f̄ − a|.

Let `a = m_0(f)`. Let `ε` be the bound `2q·n(2d+5)⁴` of Theorem I for the probability that some block within the distance `d+2` of `D_f` is bad; if `ε > 1` the theorem is trivial. Let `A'` be the event that **every block at the distance `d` or `d+1` from `D_f`, and every face with both blocks in these two layers**, has its group in `K`. (One layer is not enough: a coarse square can have its four blocks at the distances `d−1, d, d, d+1`; then it contains an inner face and two outer faces that reach the second layer. Two layers are enough, since every term of `V` belongs to a group, to a face with its two blocks, or to one coarse square.) `A'` belongs to `𝒢`, contains all frozen variables that enter `m_ξ`, and has probability at least `1−ε`, because it holds if all blocks within the distance `d+2` are good. On `A'` let `A` be the event that all inner groups lie in `K` (a face at the rim of `Λ` needs the coordinates of both blocks, so `A` has a meaning only there). Except on an event of probability `ε + √ε`, `A'` holds and `P(A|𝒢) ≥ 1−√ε`. There, since `A` is a condition for each group by itself, conditioning on `A` and `𝒢` gives exactly `m_ξ` (with "all inner blocks are good" in place of `A` this would be false), and by (3),

    |f̄ − a| ≤ sup|f| (2√ε + 300²|ξ|_* e^{−(d−4)/25}).

`|ξ|²_* ≤ n(2d+5)⁴(β/(2·10⁷) + 10⁴)`, which covers both layers: one block with its four faces has at most `4.84·10⁻⁸β` from the walls of `K` and `4·100²/4` from `v`. Together: `2·300²|ξ|_* ≤ √n(2d+5)²(41√β + 2·10⁷)` and, as `8√ε + 4ε ≤ 12√ε`, `12√ε ≤ 17√n(2d+5)²e^{−β/(6·10¹⁰)}`. ∎

## 6. Programs and tests

[decay146.py](decay/decay146.py) and [own146.py](decay/own146.py) take the price of a bad block from the two programs of Review 144 with other constants. The curvature is the same formula in both; the kinds of squares, the paths, `sinh` and the cut are computed with different methods. Eighteen common numbers agree to three parts in a hundred. [test_decay.py](decay/test_decay.py) tries 31 damaged copies, nine of them after the reader; all are refused or move a number away from the other program. The bounds of the densities are computed in both programs, for the second with slightly smaller constants (355513 and 35133).
*What the second program is worth:* the table of section 4 is checked as arithmetic, not as a derivation. It needs a reader.

Floating point, not evidence:
* [weights.py](decay/exploration/weights.py): the flat linear problem on a torus with 3 blocks per direction, all fields. Smallest eigenvalue without weights 0.753, with weights that fall by 1/25 per block 0.752. **These belong to the small torus:** the reader found 0.585 and 0.584 with 4 blocks, 0.585 with 6 blocks (the proof keeps 0.126), and with 4 blocks it becomes negative at about 0.63 per block. So a length of about 1.7 blocks is possible for this kind of proof, and 25 is far from the truth.
* [forget.py](decay/exploration/forget.py): how the mean of the links follows a frozen boundary, flat lattice, 12 blocks along one axis: the largest mean falls by a factor of 4 to 12 per block (0.42, 0.036, 0.0041, 0.0008, 0.0002 at the distances 1 to 5); the proof gives 0.96 per block.
* [curvature.py](decay/exploration/curvature.py): second derivatives of the action in the coordinates `(b,x,v)` on SU(2) fields at the walls of `K`, in random and soft directions: equal to those of the flat lattice to four digits; at walls 3000 times wider still within five per cent.

## 7. Decay at all distances

An earlier version said here: given the field on all bad blocks, the rest decays with (2) at every distance. **This does not follow** (found by the reader). "All other blocks are good" is a condition on squares, which join several groups, so the domain is no product; and next to a bad block the action need not be convex.
The repair, found by the reader and, for Draft 10, by the author at the same time: define the environment by the set `K` and not by angles. Fix all groups outside `K` and everything within the distance 2 of them. Then the rest lives exactly on a product, all its squares have their groups in `K`, and (2) holds at every distance and in every volume.
What remains are the correlations of the environment itself. They are the subject of a separate draft ([Draft 10](DRAFT-10.md)), which is being read; nothing here depends on it.

## 8. What a reader should try to break

1. Section 3: is the repair of one cluster really local, and is the comparison free of the volume? The squares at the cut.
2. Section 4: (1), the directions `v'`, and the claim that `D² log J` is bounded by a fixed number.
3. That (2) holds with a frozen boundary and for the norm with two different scales.
4. (3): `F` instead of `f`; which groups enter; the constant 300.
5. Section 5: the event `A`, conditional measures, faces at the boundary of `Λ`.
6. Are `n` and `d` used consistently, and is the theorem trivial where it has to be (small `d`, small tori)?

(All six were followed by the reader; the answers are in its report.)

## 9. The second reading

| Finding | Repair |
|---|---|
| Section 7: "given the field on all bad blocks the rest decays" does not follow. Theorems I and J do not use it | section 7 written again |
| A limit was missing: below about 1100 blocks Theorem J says nothing | stated under the theorem |
| (3): `|ξ|_*` as written was the norm of the whole outside, a factor of the volume; section 5 counted correctly. `d ≥ 3` is needed | only the groups next to `Λ`; `d ≥ 3` |
| Section 5: three short steps (`A`, conditioning, `ε ≤ 1`) | written out |
| The test did not notice nine of eleven damages of the reader (squares at the cut, the frozen block, clusters, directions `v'`, turning) | seven more common numbers; the damages are in the test; the squares at the cut are counted exactly in both programs |
| `own146.py` did not check the directions `v'` and the densities | added |
| The eigenvalue 0.753 belongs to the torus with 3 blocks | the reader's values for 4 and 6 blocks |
| Rounding of 0.411 and 4.71·10⁹; what blocks with `u = 0` keep; two allowances not named; the title | corrected |
| *2 January, the owner's other AI:* "the outer blocks next to `Λ`" names one layer; the squares reach a second one | `A'` stated with both layers; the count `n(2d+5)⁴` and the numbers already covered them |
| *2 January, the same:* the bound of the densities was typed in | its estimate, derived again, in section 4 and in both programs |
| *2 January, the same:* do not use Draft 10 | no statement here refers to it |

Not checked by the first reader: Reviews 131 to 141, Review 142 outside section 7, the densities of Review 144, the proofs of the cited theorems of Brascamp–Lieb and of Bubeck, Eldan and Lehec. The second one did not check the chain of earlier reviews.
