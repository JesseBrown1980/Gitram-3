# Draft 10: correlations of the full measure of one blocking step decay exponentially at every distance (1 January 2027; section 6 withdrawn on 2 January)

> **2 January 2027: the proof of Corollary L in section 6 is wrong and is withdrawn. Corollary L is not proved.** Jesse Brown's other AI found a counterexample to its first step ([reading](outside_20270102/YM4-Drafts9-10-independent-reading.md), [check](outside_20270102/ym4_draft10_face_check.py)); I have confirmed it with a separate exact calculation ([rotation.py](gas/exploration/rotation.py)). Theorem K, sections 2 to 5, does not use section 6.

**Status of Theorem K: written; the targeted reading of 2 January found no contradiction in it; a full second reading is under way.** Written by an AI. Two whole-number programs (`gas/`) agree. **No second reading, no human review, no external review.** Until a second reader has derived it again, treat it as a claim.
It closes the gap that [Draft 9](DRAFT-9.md) names in its section 7. It uses section 4 of Draft 9 (curvature on the set `K`, decay on `K` with a frozen boundary), which a second AI has read and found correct, and the repair of Review 144. It uses neither a stationary background nor Draft 8. The reader of Draft 9, who did not know this text, proposed the same first step: describe the environment of the small fields by the set `K`, not by angles, and freeze everything within the distance 2.

## 1. Statements

Setting and notation of Draft 9: one blocking step, SU(2), four dimensions, blocks of `3⁴` sites, a torus with at least three blocks in every direction, Wilson action `S`, a coarse field `C`, and the full measure

    μ(dW) = (1/𝒵(C)) e^{−βS(W)} Π_f κ(v_f) ΠdW_ℓ,     v_f = log(V̂_f(W)C_f⁻¹),     κ(v) = const·e^{−|v|²/2τ²} for |v| ≤ 100τ, and 0 else,

`e^{−1000000} ≤ τ ≤ 10⁻⁴β^{−1/2}`. No cut, no small-field condition. *Hypotheses for everything below:* `β ≥ 9²³` and all squares of `C` have angles at most `4·10⁻¹¹`.

**Theorem K (decay at every distance).** Let `f` and `g` be bounded measurable functions of the links in two sets of blocks `D_f`, `D_g` (links inside the blocks and between two blocks of the set), `d` the distance of the two sets in blocks, `n` the smaller number of blocks. Then, in every volume and for **every** `d`,

    |Cov_μ(f,g)| ≤ sup|f| sup|g| (110000 + n e^{−β/(4·10¹¹)}) e^{−d/25}.

(`e^{−β/(4·10¹¹)}` is below `e^{−2·10¹⁰}`, so for every `n` that one can write down the bracket is 110000.)

**Corollary L (the blocked action is local). NOT PROVED; the proof in section 6 is wrong.** Let `A(C) = −log 𝒵(C)` be the action of the coarse field after one step. For two faces `f`, `f'` whose pairs of blocks have the distance `d ≥ 3`, and unit vectors `w`, `w'`, let `∂`, `∂'` be the derivatives along `C_f → e^{sw}C_f`, `C_{f'} → e^{sw'}C_{f'}`. Then, in every volume, `|∂∂'A(C)| ≤ 3.2·10⁹ β² e^{−d/25}`.

**Against Draft 9.** There the decay stopped at the level `e^{−10¹⁰}`, and the bound began to say something only from about 1100 blocks on. Here it does not stop; the factor `√β` and the growth with the distance are gone, so it says something from 291 blocks on, for every `β`; `n` has practically no effect. The price: `β ≥ 9²³` instead of `9²²`, and `C` flatter by a factor 2.5.

**What this is not.**
* *Not the mass gap.* It is the decay of the fluctuations of the fine field when the block averages are given, in **one** step. In one step one expects it: the averages take away the long waves. The long correlations of the theory sit in `C`.
* It is not shown that the blocked action is local, nor that it has the form that a next step needs. There is no second step here.
* `β ≥ 9²³ ≈ 9·10²¹`, and `C` has to be flat **everywhere**. At this `β` a typical size is `β^{−1/2} = 1.1·10⁻¹¹`; in a large volume some squares of a typical coarse field are larger than `4·10⁻¹¹`. Nothing is said about such fields.
* The averages are smeared with `κ`, not exact.
* The length of 25 blocks is what the proof gives. Measured is a fall by a factor of 4 to 12 **per block** (Draft 9, section 6).
* `YM4-27S`, `YM4-27` and the continuum stay OPEN. The checked range in `β` does not change.

## 2. Idea

Fields that leave the small set `K` do so in rare *clusters* of blocks. Describe a field by its clusters, with the field on them, and by the small field in between. Given the clusters, the small field has decaying correlations, at every distance. What is left is the correlation that the clusters themselves have. They form a gas. Two facts are enough for it:
1. **However the other clusters are arranged, one more cluster of `k` blocks has at most the weight `q^k`.** This is the repair of Review 144, done for this cluster alone.
2. **How much the weight of a cluster depends on another cluster falls off exponentially with their distance.** This is the decay on `K` again.

A gas with weights this small cannot build up correlations. Instead of a cluster expansion the proof lets clusters be born and die at random and looks at how fast a disturbance dies out. There is no combinatorics of many clusters, and no bound for many clusters at the same time is needed: that was the step that Draft 9 thought was missing.

## 3. The gas of clusters

**Coordinates.** As in Draft 9: around the comparison field (1 inside the blocks, `C_f` between them) a *group* is the internal field `b_B` of a block (divergence 0, gauge transformation `h_B` split off, 1 at the centre) or the pair `(x_f, v_f)` of a face. `K` is the product of `|b_ℓ| ≤ 1.6·10⁻⁵`, `|x_ℓ| ≤ 6.3·10⁻⁵`, `|v_f| ≤ 100τ`. A block is *in K* if its internal links are, up to such a gauge transformation, `e^b` with `b` in this set; then `b` and `h_B` are unique.
On `K` the angles are at most `2.6·10⁻⁴`.

**Defects.** A block is a *defect* if it is not in `K`, or if it and a neighbour are in `K` but the face between them has `x_f` outside `K`; then the neighbour is a defect too. `Y(W)` is the set of defects. So: **the blocks that are no defects, and the faces between two of them, have their groups in `K`.** This is a product condition; "all squares are small" is none. (`|v_f| ≤ 100τ` holds always.)
By Review 143 (numbers of Draft 9): if all squares inside a block have angles at most `10⁻⁵`, it is in `K`; if all squares inside two neighbours and between them have, the face is in `K`. So to every defect belongs a *bent* square, above `10⁻⁵`, inside it, or inside or between the two blocks of a face with `x_f` outside `K`. One bent square is used by at most nine defects: if it lies inside `B`, by `B` and its eight neighbours; if it lies between two blocks, by these two. **So there are at least `|Y|/9` bent squares, each touching a defect.**

**Clusters.** Join two defects if their distance is at most 3000. The connected components `γ` of `Y` are the clusters. Two clusters have a distance above 3000 (*separated*). A cluster of `k` blocks has a diameter of at most `3000(k−1)`. Let `γ̄` be the set of all groups that touch a block within the distance 2 of `γ`, and `γ̂ = (γ, ω)` the cluster with the values `ω` of the field on `γ̄` (defects: the links themselves; the rest: coordinates in `K`). The measures `dω` are the finite reference measures (Haar measure; `db`, `dx`, Haar measure of `e^v`).
Every term of the action and of the density belongs to the groups around one coarse square, to a face with its two blocks, or to one group. If such a term contains a group outside `γ̄`, one of its blocks has a distance of at least 3 from `γ`, so all its blocks have a distance of at least 1. Hence: **the groups outside `γ̄` see only the part of `γ̄` that lies in `K`.** Call its values the *rim* `ξ(γ̂)`.

So for a set `Γ` of separated clusters with values the density of `μ` is

    w(Γ) = Π_{γ̂∈Γ} a(γ̂) · Z(Γ),      Z(Γ) = ∫_{K, groups outside Γ̄} e^{−V(·, rims of Γ)},                  (1)

`a(γ̂) ≥ 0` the terms that lie in `γ̄` and the condition that the defects in `γ̄` are exactly `γ`; `V` is that of Draft 9, with all terms that contain a group outside. `Z(Γ) > 0`. Given `Γ`, the other groups have the measure `m_Γ ∝ e^{−V}` on their part of `K`: exactly the situation of Draft 9, section 4, "decay on `K` with a frozen boundary". Only `Γ` with all `a > 0` occur.
Put `λ(γ̂|Γ) = w(Γ∪γ̂)/w(Γ)` if `γ` is separated from `Γ`, and 0 else.

**Lemma 1 (one more cluster).** `∫λ(γ̂|Γ) dω ≤ q^{|γ|}`, `q = e^{−β/(3·10¹¹)}`, for every `Γ`.

*Proof.* The left side is the weight of all fields with the clusters `Γ∪{γ}`, the values on `Γ̄` fixed, divided by the weight of all fields with the clusters `Γ` and the same values. Apply the repair of Review 144, sections 3 and 5, to `γ`, with the weights `u = e^{−dist/28}` cut off to 0 beyond the distance 1500. It multiplies the groups near `γ` by `1−u`, so they stay in `K`; on `γ` and its faces it puts small fields, which lie in `K`. It does not reach `Γ̄`. So the repaired field has the clusters `Γ`, with the same values.
*What changes against Review 144.* (i) The squares outside `γ` are only known to be below `2.6·10⁻⁴`, and the links to lie in `K`. Both enter the cost of the weights; it is 0.442 of the action, where 0.5 is saved. (ii) The squares that touch `γ` lose their whole action, and there are at least `|γ|/9` bent ones. (iii) The squares near the cut: each changes its action by at most `u(2.6·10⁻⁴·4λ + 8λ²)`, `λ` the largest velocity of a link, and at most `5.3·10¹³|γ|` squares are near the cut; that is less than `10⁻⁵` of the gain. (iv) The Gaussian `κ`: as in Draft 9, section 3.
Per defect, at `β = 9²³`: gain `4.21·10¹⁰`, Jacobian `7.4·10⁹`, densities and the block itself `1.5·10⁸`; left is `3.45·10¹⁰ > β/(3·10¹¹)`, and more for larger `β`. ∎

(So a given `γ` is a cluster with probability at most `q^{|γ|}`, and a given block is a defect with probability at most `2q`, in every volume.)

**Lemma 2 (two clusters).** Let `γ`, `γ'` be separated from each other and from `Γ`. Then for all values

    |log λ(γ̂'|Γ∪γ̂) − log λ(γ̂'|Γ)| ≤ 4β|γ||γ'| e^{−dist(γ,γ')/24}.

*Proof.* For rims `ξ`, `ζ` of `γ`, `γ'` in `K` let `G(ξ,ζ)` be the integral (1) over the groups outside `Γ̄∪γ̄∪γ̄'`. Then `Z(Γ∪γ̂∪γ̂') = G(ξ,ζ)`. In `Z(Γ∪γ̂')` the groups of `γ̄` are integrated over `K`: it is an average of `G(ξ̃,ζ)` over `ξ̃` with positive weights that do not depend on `ζ`. In the same way for `γ̂'`, and for both. So the quotient of the two `λ` lies between the smallest and the largest value of

    G(ξ,ζ)G(ξ̃,ζ̃) / (G(ξ̃,ζ)G(ξ,ζ̃)).

Its logarithm is the integral of `∂_s∂_t log G(ξ_s,ζ_t)` over the unit square, along straight lines, which stay in `K`. No term of `V` contains groups of both rims, so this derivative is `Cov(∂_sV, ∂_tV)` under the small-field measure with these rims. By Draft 9, section 4, `|∇∂_sV|_* ≤ 300|ξ−ξ̃|_*`, and only groups within the distance 5 of `γ` enter. (A mixed derivative in a rim group and a free group sees only terms that contain a free group; so for this estimate the defects may be replaced by 0, and then all groups lie in `K`.) Decay on `K` (formula (2) there, now with the rate 1/24, for which the floor is still 0.122β against the 0.1β used) bounds the covariance by `300²|ξ−ξ̃|_*|ζ−ζ̃|_* e^{−(dist−10)/24}`. A rim lies in the blocks within the distance 3 of its cluster, at most 129 for each block of the cluster, so `|ξ−ξ̃|²_* ≤ 4·129|γ|·4.85·10⁻⁸β`. Together `3.5β√(|γ||γ'|)`. ∎

**Lemma 3 (influence on an observable).** Let `|f| ≤ 1`, and `Φ(Γ) = E[f | Γ]`. If `γ` is separated from `Γ`,

    |Φ(Γ∪γ̂) − Φ(Γ)| ≤ 604 (β|γ|)^{1/2} e^{−dist(γ,D_f)/24}.

*Proof.* If `γ̄` contains no group of `D_f`: `Φ(Γ∪γ̂)` is the mean of `f` under the small-field measure with the rim `ξ`, and `Φ(Γ)` an average of such means over rims `ξ̃ ∈ K`. By the argument of Draft 9, (3) (the conditional expectation of `f` has a gradient of at most 300, on groups within the distance 2 of `D_f`) they differ by at most `300²|ξ−ξ̃|_*e^{−(dist−7)/24}`. Otherwise `dist ≤ 2` and the left side is at most 2. ∎

## 4. A covariance inequality for gases

Let a finite set of kinds `γ` be given, each with a finite measure space of values, a relation "separated", and a weight `w(Γ) ≥ 0` on the sets `Γ` of pairwise separated `γ̂`, with `w(Γ) > 0 ⇒ w(Γ') > 0` for `Γ' ⊂ Γ`, and `λ`, as above. Let

    ρ_γ ≥ sup_Γ ∫λ(γ̂|Γ)dω,     A_{γγ'} ≥ sup_{Γ,γ̂} ∫|λ(γ̂'|Γ∪γ̂) − λ(γ̂'|Γ)| dω',     D_γ̂Φ(Γ) = Φ(Γ∪γ̂) − Φ(Γ),   ‖D_γΦ‖ = sup.

**Lemma 4.** Let `W_γ > 0` and `c` be such that `Σ_γ' A_{γγ'}W_γ' ≤ ½W_γ` and `‖D_γΦ‖ ≤ cW_γ` for all `γ`. Then `|Cov(Φ,Ψ)| ≤ 2c Σ_γ ρ_γ W_γ ‖D_γΨ‖`.

*Proof.* Let every cluster die at the rate 1, and let `γ̂` be born at the rate `λ(γ̂|Γ)dω`:

    LF(Γ) = ∫Σ_γ λ(γ̂|Γ) D_γ̂F(Γ) dω + Σ_{γ̂∈Γ}[F(Γ∖γ̂) − F(Γ)].

All rates are bounded, so `P_t = e^{tL}` is a Markov semigroup on bounded functions. Since `w(Γ)λ(γ̂|Γ) = w(Γ∪γ̂)·1`, `L` is symmetric for the measure `w`, and `−E[Ψ LF] = E Σ_γ∫λ(γ̂|Γ) D_γ̂F D_γ̂Ψ dω`.
Let `G_t(Γ) = D_γ̂P_tΦ(Γ)`, on the `Γ` with `w(Γ∪γ̂) > 0`. Subtract `LF(Γ)` from `LF(Γ∪γ̂)` and sort:

    ∂_tG_t = L'G_t − G_t + R_t,     R_t(Γ) = Σ_γ'∫[λ(γ̂'|Γ∪γ̂) − λ(γ̂'|Γ)] D_γ̂'P_tΦ(Γ) dω'.

`L'` is again a generator of this kind, births at the rates `λ(·|Γ∪γ̂)`, deaths at the rate 1, so `e^{tL'}` does not increase the supremum. (A `γ'` that is not separated from `γ` can be born at `Γ` but not at `Γ∪γ̂`; it is in `R_t`.) Hence `u_γ(t) = ‖D_γP_tΦ‖` satisfies `u_γ(t) ≤ e^{−t}u_γ(0) + ∫₀ᵗe^{−(t−s)}Σ_γ'A_{γγ'}u_γ'(s)ds`, and therefore `u_γ(t) ≤ cW_γe^{−t/2}`. In particular `P_tΦ` tends to a constant, since `∅` is reached from every `Γ` by taking away clusters one by one. So

    Cov(Φ,Ψ) = −∫₀^∞ (d/dt)E[Ψ P_tΦ] dt = ∫₀^∞ E Σ_γ∫λ D_γ̂P_tΦ D_γ̂Ψ dω dt ≤ Σ_γ ρ_γ‖D_γΨ‖ ∫₀^∞ cW_γe^{−t/2} dt. ∎

## 5. Proof of Theorem K

Let `sup|f| = sup|g| = 1`. Then `|Cov| ≤ 1`, so for `d ≤ 290` there is nothing to prove. As in Draft 9, section 5, let `f`, `g` be invariant under the gauge transformations that are 1 at the centres. Then

    Cov_μ(f,g) = E[Cov(f,g | Γ)] + Cov(Φ,Ψ),     Φ = E[f|Γ],  Ψ = E[g|Γ].

*First term.* Given `Γ`, the free groups have the measure `m_Γ`. Let `F` be the conditional expectation of `f` given all groups on which it does not depend, `G` the same for `g`. `F` depends on groups within the distance 2 of `D_f`, so `Cov(f,g) = Cov(F,g) = Cov(F,G)`. Both gradients are at most 300 (Draft 9, proof of (3)). So this covariance is at most `300²e^{−(d−4)/24} ≤ 1.07·10⁵e^{−d/24}`, for every `Γ`.

*Second term.* Lemma 4 with `W_γ = e^{|γ|}e^{−dist(γ,D_f)/25}`, `c = 604√β` (Lemma 3), `ρ_γ = q^{|γ|}` (Lemma 1). For `A`: if `γ'` is not separated from `γ`, `A_{γγ'} ≤ q^{|γ'|}`. If it is, both `λ` have integrals of at most `q^{|γ'|}` and a quotient within `e^{±ε}`, `ε` from Lemma 2, so `A_{γγ'} ≤ q^{|γ'|}ε`.
*Counting.* A block has at most `N₀ = 6001⁴` blocks within the distance 3000, so at most `(eN₀)^{k−1}` clusters of `k` blocks contain a given block, and `Σ_{γ∋B}(qe^a)^{|γ|} ≤ 2qe^a` as long as `eN₀qe^a ≤ ½`. Also `dist(γ,D_f) ≤ dist(γ,γ') + 3000|γ'| + dist(γ',D_f)`, and `k ≤ e^k`, `k² ≤ e^k`. So

    Σ_{γ' not separated} q^{|γ'|}W_γ' ≤ W_γ · N₀ e^{120}·2qe^{121},
    Σ_{γ' separated} q^{|γ'|} ε W_γ' ≤ W_γ · 4β T₀·2qe^{122},       T₀ = Σ_{y∈Z⁴}e^{−|y|(1/24−1/25)} = coth(1/1200)⁴ < 1201⁴.

`q < e^{−2.9·10¹⁰}`, so both are far below a quarter. By Lemma 4 and Lemma 3 for `g`, and with `dist(γ,D_f) + dist(γ,D_g) ≥ d − 3000|γ|`,

    |Cov(Φ,Ψ)| ≤ 2·604²β Σ_γ q^{|γ|}e^{2|γ|} e^{−dist(γ,D_f)/25 − dist(γ,D_g)/24} ≤ 2·604²β · n_gT₀·2qe^{122} · e^{−d/25} ≤ n_g e^{−β/(4·10¹¹)} e^{−d/25}.

`f` and `g` may be exchanged, so `n_g` can be replaced by the smaller number. ∎

## 6. Withdrawn: the proof of Corollary L

> **The second sentence below is false.** A path of the average runs through the source block first: its product is `A_P W_ℓ B_P`, and `A_P e^{sw}W_ℓ B_P = e^{s·Ad(A_P)w}A_P W_ℓ B_P`. The rotation comes out conjugated by `A_P`, differently for different paths. *Counterexample:* start from links 1 and apply the gauge transformation that is the unit quaternion `i` on the 27 source sites of the face and 1 elsewhere. All squares and all averages are still 1, but for `w = j` every path now turns by `e^{−sj}` and not by `e^{sj}`. So the mistake does not need large angles. The integer programs could not see it: they check the numbers of the last sentence only.
> A replacement is proposed in part III of the reading. It extends Theorem K to a changed weight at two faces and is not verified.
> The text is kept as it was:

Multiply the 27 links of the face `f` from the left by `e^{sw}`. This keeps Haar measure and multiplies `V̂_f` by `e^{sw}`, so `κ(log(V̂_fC_f⁻¹))`, which depends only on the length, is the same for `(e^{sw}W, e^{sw}C)` and `(W, C)`. So in `𝒵(C)` the change of `C_f` can be moved into the action: `𝒵(C^s) = ∫e^{−βS(W^s)}Πκ`. The same for `f'`. No square contains links of both faces for `d ≥ 3`, so `∂∂'A = −β²Cov_μ(∂S, ∂'S)`.
`∂S` is a function of the links in the 54 corner squares and the 54 face squares at `f`; the first contain one moved link, the second two, so `|∂S| ≤ 162`. These squares lie in 14 blocks, all within the distance 1 of the two blocks of `f`. Theorem K with `d−2` gives `162²·110014·e^{2/25} ≤ 3.2·10⁹`. ∎

## 7. Programs and tests

[gas147.py](gas/gas147.py) and [own147.py](gas/own147.py). Each takes the curvature on `K` from its own program of Draft 9 and the price of a defect from its own program of Review 144, with other constants, and computes the cut, Lemmas 2 and 3 and the inequalities of section 5 with its own means (closed sums and decimal logarithms; distance by distance and binary logarithms). Eight common numbers agree to three parts in a hundred. [test_gas.py](gas/test_gas.py) tries 22 damaged copies: 20 are refused, two move a number away from the other program.
*What the second program is worth:* it checks arithmetic. That the inequalities are the right ones is a matter of sections 3 to 5 and needs a reader.
The numbers in section 5 have enormous room: the needed exponents are below 300, and `q` gives more than `10¹⁰`. All of the `β` goes into Lemma 1.

Floating point, not evidence: [toy_gas.py](gas/exploration/toy_gas.py) takes small random gases with exclusion and interactions of two and three clusters, sums them exactly and compares the covariance with the bound of Lemma 4 (with the exact `ρ`, `A` and the solution of `U = ‖DΦ‖ + AU` in place of `2cW`): 770 gases, the largest quotient is 0.84.

## 8. What a reader should try to break

1. Section 3: is `w(Γ)` really a product times `Z(Γ)`? Do the free groups see only the rims? The gauge transformations of the blocks next to a defect.
2. Defects against bent squares: the factor nine, and that the squares counted in Lemma 1 (ii) all touch `γ`.
3. Lemma 1: does the repaired field have exactly the clusters `Γ`? The cost of the weights with the squares of `K` in place of good squares.
4. Lemma 2: that the weights of `ξ̃` do not depend on `ζ`; the use of Draft 9, (2), with several frozen pieces.
5. Lemma 4: the sorting of `LF(Γ∪γ̂) − LF(Γ)`; `Γ` with `w = 0`; the limit `t → ∞`.
6. Section 5: the triangle inequalities with diameters; a torus smaller than 3000 blocks; observables that overlap clusters.
7. Corollary L: the change of variables; face squares; derivatives under the integral.
