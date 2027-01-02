# Draft 10: over a nearly flat coarse field, for β ≥ 9²³, correlations of the full measure of one blocking step decay exponentially at every distance, and far coarse links are coupled only exponentially weakly in the blocked action (second version, 2 January 2027)

**Status: written proof, read by a second AI agent of the same kind, repaired.** Written by AIs. The reader derived sections 3 to 5 before it opened the programs ([report](reader_20270102a/REPORT.md)): *Theorem K is correct as stated*.
**The first version had a wrong proof of Corollary L.** Jesse Brown's other AI found a counterexample to its first step and supplied another proof ([reading](outside_20270102/YM4-Drafts9-10-independent-reading.md), [check](outside_20270102/ym4_draft10_face_check.py)). The reader went through that proof step by step: *correct, with a much better constant*. It is now section 6; the wrong one is described in section 9.
It then read this second version again: *no remaining gap in Theorem K or in the inequality of Corollary L*; its last remarks, all about wording, are carried out. Two whole-number programs (`gas/`) agree. **No human review, no external review.**
It closes the gap that [Draft 9](DRAFT-9.md) names in its section 7. It uses section 4 of Draft 9 (curvature on the set `K`, decay on `K` with a frozen boundary), which a second AI has read and found correct, and the repair of Review 144. It uses neither a stationary background nor Draft 8. The reader of Draft 9, who did not know this text, proposed the same first step: describe the environment of the small fields by the set `K`, not by angles, and freeze everything within the distance 2.

## 1. Statements

Setting and notation of Draft 9: one blocking step, SU(2), four dimensions, blocks of `3⁴` sites, a torus with at least three blocks in every direction, Wilson action `S`, a coarse field `C`, and the full measure

    μ(dW) = (1/𝒵(C)) e^{−βS(W)} Π_f κ(v_f) ΠdW_ℓ,     v_f = log(V̂_f(W)C_f⁻¹),     κ(v) = const·e^{−|v|²/2τ²} for |v| ≤ 100τ, and 0 else,

`e^{−1000000} ≤ τ ≤ 10⁻⁴β^{−1/2}`. No cut, no small-field condition. *Hypotheses for everything below:* `β ≥ 9²³` and all squares of `C` have angles at most `4·10⁻¹¹`.

**Theorem K (decay at every distance).** Let `f` and `g` be bounded measurable functions of the links in two sets of blocks `D_f`, `D_g` (links inside the blocks and between two blocks of the set), `d` the distance of the two sets in blocks, `n` the smaller number of blocks. Then, in every volume and for **every** `d`,

    |Cov_μ(f,g)| ≤ sup|f| sup|g| (110000 + n e^{−β/(4·10¹¹)}) e^{−d/25}.

(`e^{−β/(4·10¹¹)}` is below `e^{−2·10¹⁰}`, so for every `n` that one can write down the bracket is 110000.)

**Corollary L (far coarse links are coupled weakly).** Let `A(C) = −log 𝒵(C)` be the action of the coarse field after one step. Let `f`, `f'` be two faces whose pairs of blocks are disjoint and have the distance `d`, `w`, `w'` unit vectors, and `C^{s,s'}` the field `C` with `C_f`, `C_{f'}` replaced by `e^{sw}C_f`, `e^{s'w'}C_{f'}`. If all `C^{σ,σ'}` with `σ` between 0 and `s` and `σ'` between 0 and `s'` satisfy the hypotheses, then in every volume

    |A(C^{s,s'}) − A(C^{s,0}) − A(C^{0,s'}) + A(C)| ≤ 2500 β² |s s'| e^{−d/25}.

So the mixed second derivative of the blocked action in two far coarse links, wherever it exists, is at most `2500 β² e^{−d/25}`.

**Against Draft 9.** There the decay stopped at the level `e^{−10¹⁰}`, and the bound began to say something only from about 1100 blocks on. Here it does not stop; the factor `√β` and the growth with the distance are gone, so it says something from 291 blocks on, for every `β`; `n` has practically no effect. The price: `β ≥ 9²³` instead of `9²²`, and `C` flatter by a factor 2.5.

**What this is not.**
* *Not the mass gap.* It is the decay of the fluctuations of the fine field when the block averages are given, in **one** step. In one step one expects it: the averages take away the long waves. The long correlations of the theory sit in `C`.
* Corollary L bounds the coupling of two far coarse links at a nearly flat `C`. It is not shown that the blocked action has the form that a next step needs, and there is no second step here. The bound says something only from about `25·log(2500β)` on: compared with the natural size `β` of a second derivative that is beyond 1460 blocks.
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
A face between two blocks in `K` is *in K* if its 27 links, in the gauges of the two blocks, are `e^{x+s}C_f` with `(x, v)` in this set and `s = s_f` the small shift that belongs to them (Review 144). For all other values of the links, also wild ones for which `x_f` has no meaning, the face is *not* in `K`.

**Defects.** A block is a *defect* if it is not in `K`, or if it and a neighbour are in `K` but the face between them is not; then the neighbour is a defect too. `Y(W)` is the set of defects. So: **the blocks that are no defects, and the faces between two of them, have their groups in `K`.** This is a product condition; "all squares are small" is none. (`|v_f| ≤ 100τ` holds always.)
By Review 143 (numbers of Draft 9): if all squares inside a block have angles at most `10⁻⁵`, it is in `K`; if all squares inside two neighbours and between them have, the face is in `K`. So to every defect belongs a *bent* square, above `10⁻⁵`, inside it, or inside or between the two blocks of a face that is not in `K`. One bent square is used by at most nine defects: if it lies inside `B`, by `B` and its eight neighbours; if it lies between two blocks, by these two. **So there are at least `|Y|/9` bent squares, each touching a defect.**

**Clusters.** Join two defects if their distance is at most 3000. The connected components `γ` of `Y` are the clusters. Two clusters have a distance above 3000 (*separated*). A cluster of `k` blocks has a diameter of at most `3000(k−1)`. Let `γ̄` be the set of all groups that touch a block within the distance 2 of `γ`, and `γ̂ = (γ, ω)` the cluster with the values `ω` of the field on `γ̄`. Between blocks that are no defects `ω` are coordinates in `K`. For a defect `ω` are the links themselves. For a face between a defect and another block `ω` are its links after the gauge transformation `h` of the other block, if that is no defect, has been taken off on its side. This does not change Haar measure, and all terms are invariant, so the `h` drop out. The measures `dω` are the finite reference measures (Haar measure; `db`, `dx`, Haar measure of `e^v`).
Every term of the action and of the density belongs to the groups around one coarse square, to a face with its two blocks, or to one group. If such a term contains a group outside `γ̄`, one of its blocks has a distance of at least 3 from `γ`, so all its blocks have a distance of at least 1. (The links of a face contain the shift `s_f`, which depends on both blocks. A face between the distances 2 and 3 has frozen coordinates, but its links still depend on a free block. So a term is sorted by all its groups, the blocks of its faces included, and not by its links.) Hence: **the groups outside `γ̄` see only the part of `γ̄` that lies in `K`.** Call its values the *rim* `ξ(γ̂)`.

So for a set `Γ` of separated clusters with values the density of `μ` is

    w(Γ) = Π_{γ̂∈Γ} a(γ̂) · Z(Γ),      Z(Γ) = ∫_{K, groups outside Γ̄} e^{−V(·, rims of Γ)},                  (1)

`a(γ̂) ≥ 0` the terms that lie in `γ̄` and the condition that the defects in `γ̄` are exactly `γ`, which concerns only frozen values; `V` is that of Draft 9, with all terms that contain a group outside. `Z(Γ) > 0`. Given `Γ`, the other groups have the measure `m_Γ ∝ e^{−V}` on their part of `K`: exactly the situation of Draft 9, section 4, "decay on `K` with a frozen boundary". Only `Γ` with all `a > 0` occur.
Put `λ(γ̂|Γ) = w(Γ∪γ̂)/w(Γ)` if `γ` is separated from `Γ`, and 0 else; it is 0 also where `a(γ̂) = 0`, for every `Γ`.

**Lemma 1 (one more cluster).** `∫λ(γ̂|Γ) dω ≤ q^{|γ|}`, `q = e^{−β/(3·10¹¹)}`, for every `Γ`.

*Proof.* The left side is the weight of all fields with the clusters `Γ∪{γ}`, the values on `Γ̄` fixed, divided by the weight of all fields with the clusters `Γ` and the same values. Apply the repair of Review 144, sections 3 and 5, to `γ`, with the weights `u = e^{−dist/28}` cut off to 0 beyond the distance 1500. It multiplies the groups near `γ` by `1−u`, so they stay in `K`; on `γ` and its faces it puts small fields, which lie in `K`. It does not reach `Γ̄`. So the repaired field has the clusters `Γ`, with the same values.
*What changes against Review 144.* (i) The squares outside `γ` are only known to be below `2.6·10⁻⁴`, and the links to lie in `K`. Both enter the cost of the weights; it is 0.442 of the action, where 0.5 is saved. (This uses, as Review 144 does, that in a face square the two crossing links carry the same second derivative of the shift in opposite directions, so that it cancels up to a factor of about `10⁻³`. Without this the cost would be above 0.5. The reader's own sum with it is 0.410.) (ii) The squares that touch `γ` lose their whole action, and there are at least `|γ|/9` bent ones. (iii) The squares near the cut: each changes its action by at most `u(2.6·10⁻⁴·4λ + 8λ²)`, `λ` the largest velocity of a link, and at most `1.76·10¹³|γ|` squares are near the cut (the reader's exact count is `2.9·10¹²`); that is less than `10⁻⁵` of the gain. (iv) The Gaussian `κ`: as in Draft 9, section 3.
Per defect, at `β = 9²³`: gain `4.21·10¹⁰`, Jacobian `7.4·10⁹`, densities and the block itself `1.5·10⁸`; left is `3.45·10¹⁰ > β/(3·10¹¹)`, and more for larger `β`. ∎

(So a given `γ` is a cluster with probability at most `q^{|γ|}`, and a given block is a defect with probability at most `2q`, in every volume.)

**Lemma 2 (two clusters).** Let `γ`, `γ'` be separated from each other and from `Γ`. Then for all values

    |log λ(γ̂'|Γ∪γ̂) − log λ(γ̂'|Γ)| ≤ 4β|γ||γ'| e^{−dist(γ,γ')/24}.

*Proof.* For rims `ξ`, `ζ` of `γ`, `γ'` in `K` let `G(ξ,ζ)` be the integral (1) over the groups outside `Γ̄∪γ̄∪γ̄'`. Then `Z(Γ∪γ̂∪γ̂') = G(ξ,ζ)`. In `Z(Γ∪γ̂')` the groups of `γ̄` are integrated over `K`: it is an average of `G(ξ̃,ζ)` over `ξ̃` with positive weights that do not depend on `ζ`. In the same way for `γ̂'`, and for both. So the quotient of the two `λ` lies between the smallest and the largest value of

    G(ξ,ζ)G(ξ̃,ζ̃) / (G(ξ̃,ζ)G(ξ,ζ̃)).

Its logarithm is the integral of `∂_s∂_t log G(ξ_s,ζ_t)` over the unit square, along straight lines, which stay in `K`. No term of `V` contains groups of both rims, so this derivative is `Cov(∂_sV, ∂_tV)` under the small-field measure with these rims. By Draft 9, section 4, `|∇∂_sV|_* ≤ 300|ξ−ξ̃|_*`, and only groups within the distance 5 of `γ` enter. (A mixed derivative in a rim group and a free group sees only terms that contain a free group; so for this estimate the defects may be replaced by 0, and then all groups lie in `K`.) Decay on `K` (formula (2) there, now with the rate 1/24, for which the floor is still 0.122β against the 0.1β used) bounds the covariance by `300²|ξ−ξ̃|_*|ζ−ζ̃|_* e^{−(dist−10)/24}`. A rim lies in the blocks within the distance 3 of its cluster, at most 129 for each block of the cluster, so `|ξ−ξ̃|²_* ≤ 4·129|γ|·4.85·10⁻⁸β`. Together `3.5β√(|γ||γ'|)`. ∎

**Lemma 3 (influence on an observable).** Let `|f| ≤ 1`, and `Φ(Γ) = E[f | Γ]`. If `γ` is separated from `Γ`,

    |Φ(Γ∪γ̂) − Φ(Γ)| ≤ 604 (β|γ|)^{1/2} e^{−dist(γ,D_f)/24}.

*Proof.* If `dist(γ,D_f) ≤ 7`, the left side is at most 2 and the right side is far larger. Let the distance be at least 8; then no term of `V` with a group of the rim contains a group of `D_f`. `Φ(Γ∪γ̂)` is the mean of `f` under the small-field measure with the rim `ξ`, and `Φ(Γ)` an average of such means over rims `ξ̃ ∈ K`. By the argument of Draft 9, (3) (the conditional expectation of `f` has a gradient of at most 300, on groups within the distance 2 of `D_f`) they differ by at most `300²|ξ−ξ̃|_*e^{−(dist−7)/24}`. ∎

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

*Second term.* Lemma 4 with `W_γ = e^{|γ|}e^{−dist(γ,D_f)/25}`, `c = 604√β` (Lemma 3), `ρ_γ = q^{|γ|}` (Lemma 1). For `A`: if `γ'` is not separated from `γ`, `A_{γγ'} ≤ q^{|γ'|}`. If it is, both `λ` have integrals of at most `q^{|γ'|}` and a quotient within `e^{±ε}`, `ε` from Lemma 2. For two positive numbers with such a quotient `|u−v| ≤ (u+v)tanh(ε/2) ≤ ε(u+v)/2`, for every `ε`, also a large one. So `A_{γγ'} ≤ q^{|γ'|}ε`.
*Counting.* A block has at most `N₀ = 6001⁴` blocks within the distance 3000, so at most `(eN₀)^{k−1}` clusters of `k` blocks contain a given block, and `Σ_{γ∋B}(qe^a)^{|γ|} ≤ 2qe^a` as long as `eN₀qe^a ≤ ½`. Also `dist(γ,D_f) ≤ dist(γ,γ') + 3000|γ'| + dist(γ',D_f)`, and `k ≤ e^k`, `k² ≤ e^k`. So

    Σ_{γ' not separated} q^{|γ'|}W_γ' ≤ W_γ · N₀ e^{120}·2qe^{121},
    Σ_{γ' separated} q^{|γ'|} ε W_γ' ≤ W_γ · 4β T₀·2qe^{122},       T₀ = Σ_{y∈Z⁴}e^{−|y|(1/24−1/25)} = coth(1/1200)⁴ < 1201⁴.

`q < e^{−2.9·10¹⁰}`, so both are far below a quarter. By Lemma 4 and Lemma 3 for `g`, and with `dist(γ,D_f) + dist(γ,D_g) ≥ d − 3000|γ|`,

    |Cov(Φ,Ψ)| ≤ 2·604²β Σ_γ q^{|γ|}e^{2|γ|} e^{−dist(γ,D_f)/25 − dist(γ,D_g)/24} ≤ 2·604²β · n_gT₀·2qe^{122} · e^{−d/25} ≤ n_g e^{−β/(4·10¹¹)} e^{−d/25}.

`f` and `g` may be exchanged, so `n_g` can be replaced by the smaller number. ∎

## 6. Proof of Corollary L

By Jesse Brown's other AI; the choice of the cutoff `χ` and with it the constant are the reader's. Changed here: the smoothing width `ε` stays fixed in the estimate, so that no derivative has to be taken through the jump of `κ`; and the density in step 3 is computed in closed form.

**Why not by a rotation of the crossing links.** A path of the average runs through the source block first. Its product is `A_PW_ℓB_P`, and turning `W_ℓ` turns it by `Ad(A_P)w`, differently for every path. Section 9 has the counterexample.

**1. One axial link.** Let `a` be the product of the three links on the straight line from centre to centre of the face `f`. Given all other links it is Haar distributed on `S³`. Only the three offsets without transverse part use the crossing link on this line, and all three paths are then `a`. So

    V_f = z + r a,     r = 1/27,     |z| ≤ 1 − r,     H = V_f/|V_f|,

`z` independent of `a`. The six squares at this link lie in the two blocks of `f`. No other average contains it.

**2. A velocity that turns the whole mean.** Let `h = a·V_f` (scalar product in `R⁴`). Where `h > 0`, put `X(a) = r⁻¹(wV_f − (a·wV_f/h)V_f)`. Then `X ⟂ a`, and the derivative of `H` along `X` is `wH`, because the second term is parallel to `V_f` and `wV_f ⟂ V_f`. From `h² + (a·wV_f)² ≤ |V_f|² ≤ 1` follows `|X| ≤ 27/h`.
Let `0 ≤ χ ≤ 1` be the product of a factor in `h` that rises from 0 at 0.99 to 1 at 0.995, and six factors in `s_p = 1 − Re W_p`, one for each of the six squares, that fall from 1 at `4·10⁻⁸` to 0 at `10⁻⁷`; each is `3t² − 2t³` of a linear function `t`. Put `Y = χX`.
*If `f` and both its blocks are in `K`, then `χ = 1`:* the angles are at most `2.6·10⁻⁴`, so `s_p ≤ 3.4·10⁻⁸`, and all paths are within `2.3·10⁻⁴` of `C_f`. **So `χ ≠ 1` only if a block of `f` is a defect.**
Let `k = κ(log(HC_f⁻¹))`, a decreasing function of the distance `θ` of `H` and `C_f`, and `k_ε ≤ k` its product with a continuously differentiable decreasing function of `θ` that is 1 up to `100τ−ε` and 0 from `100τ` on. Write a dot for the derivative along `C_f → e^{sw}C_f` at `s = 0`. Turning `H` and `C_f` together changes nothing, so `χk̇_ε = −Yk_ε`. Partial integration on the sphere of `a` gives

    ∫ χ k̇_ε e^{−βS} da = ∫ F k_ε e^{−βS} da,      F = div Y − βYS.

On the support of `Y` each of the six squares has `sin θ_p ≤ (2·10⁻⁷)^{1/2}`, so `|YS| ≤ 6·(27/0.99)·4.48·10⁻⁴ ≤ 0.0734`. `div Y` is a fixed number below `2·10⁶`. So `|F| ≤ 0.074β`.

**3. The edge.** `∫|k̇_ε| da ≤ 10τ⁻⁴` for every `z` and every `ε ≤ 10τ`.
*Proof.* `|k̇_ε| ≤ |k_ε'(θ)|`. Inside, `|κ'| ≤ sup κ/τ` and `sup κ ≤ 2τ⁻³`. At the edge the cutoff adds at most `κ(100τ−ε) ≤ sup κ·e^{−4000}` times the largest density of `θ` near `100τ ≤ 10⁻¹²`. This density is below 1: write `a = xC_f + (1−x²)^{1/2}ω`, `ω ∈ S²`, `y = (1−x²)^{1/2}`, `b = z∥ + rx`, `ϱ = |z_⊥|`, `u = tan θ`. `x` has the density `(2/π)y`, and the component of `ω` along `z_⊥` is uniform on `[−1,1]`. So the density in `u` is

    ∫ (ub²/πϱr) 1{b > 0, |ϱ − ry| < ub < ϱ + ry} dx.

If `ϱ ≥ r/4`, it is at most `8u/πr² < 1900u`. If `ϱ < r/4`, then `y < 0.26` on the set, `dx = y dy/|x|` with `|x| > 0.96`, `y ≤ 2max(u,ϱ)/r`, and the set of these `y` has the length at most `2.01·min(u,ϱ)/r` for each sign of `x`; so it is at most `5.4·10⁴u²`. For `ϱ = 0` the same holds in the limit. ∎

**4. Theorem K for a changed weight.** Replace `κ` at the two faces `f`, `f'` by

    π_f = k + (1−χ)|k̇_ε|,

and keep it at all other faces. Call the normalized measure `ν`. **Theorem K holds for `ν`, with the same constants.** For:
* If `f` and its blocks are in `K`, `π_f = k`. If a block of `f` is a defect, `f`, its blocks and the six squares lie in `γ̄` for its cluster `γ`. So `π_f` belongs to `a(γ̂)`; neither `V` nor another cluster sees it. Support and gauge invariance are the same.
* *Lemma 1.* From above: after the comparison of the actions nothing but the kernels depends on the links inside. Integrate the axial link of `f` first: by step 3 it gives at most `sup κ + 10τ⁻⁴` instead of `sup κ`, for all values of the other links, and no other kernel contains it. For `f'` the same with its own axial link. From below `π_f ≥ k`, and the repaired fields lie in `K`. Since `sup κ ≥ τ⁻³`, the exponent loses at most `log(1+10/τ) ≤ 10⁶ + 3` for each of the two faces, in every volume and for every `γ`. Lemma 1 leaves `3.45·10¹⁰`, and `2.96·10¹⁰` is needed.
* Lemmas 2, 3 and 4 concern the free groups and `q`. In the quotients of Lemma 2 the `a` cancel.

**5. The mixed difference.** On the support of `π_f` put `B = k_ε/π_f` and `D = (Fk_ε + (1−χ)k̇_ε)/π_f`, and the same with a dash for `f'`. Then `0 ≤ B ≤ 1`, `|D| ≤ 0.074β`, and both are functions of the links in the two blocks of their face and between them. Let `𝒵_ε` be `𝒵` with `k_ε` at `f` and `f'`. By step 2, for each face with its own axial link,

    𝒵_ε = N·E_ν[BB'],   ∂𝒵_ε = N·E_ν[DB'],   ∂'𝒵_ε = N·E_ν[BD'],   ∂∂'𝒵_ε = N·E_ν[DD'],
    −∂∂'log 𝒵_ε = −(E_ν[DD']E_ν[BB'] − E_ν[DB']E_ν[BD'])/E_ν[BB']².

If all four expectations were products, the numerator would vanish. By step 4 each differs from the product by at most the two suprema times `110002e^{−d/25}` (`n = 2`). So the numerator is at most `4·(0.074β)²·110002e^{−d/25}`. `BB' = 1` unless one of the four blocks is a defect, which has probability at most `8q` for every `ε`, or none is and `θ` lies in one of the two shells of width `ε`. In the second case `π_f = k`, so this weight is at most `ε` times a number that depends on the volume, divided by `𝒵`, and `𝒵` is continuous and positive on the closed rectangle of the fields `C^{σ,σ'}`. So for small `ε` `E_ν[BB'] ≥ 0.999` on the whole rectangle (`ν` belongs to the field at hand), and there `|∂∂'log 𝒵_ε| ≤ 2500β²e^{−d/25}`. Integrate over `s` and `s'`, then let `ε → 0`: `𝒵_ε → 𝒵`. (How small `ε` has to be may depend on the volume; the bound does not.) ∎

## 7. Programs and tests

[gas147.py](gas/gas147.py) and [own147.py](gas/own147.py). Each takes the curvature on `K` from its own program of Draft 9 and the price of a defect from its own program of Review 144, with other constants, and computes the cut, Lemmas 2 and 3, the inequalities of section 5 and the numbers of section 6 with its own means (closed sums and decimal logarithms; distance by distance and binary logarithms). Sixteen common numbers agree to three parts in a hundred. [test_gas.py](gas/test_gas.py) tries 35 damaged copies, among them the eight of the reader that the first version did not notice: 22 are refused, 13 move a number away from the other program.
*What the second program is worth:* it checks arithmetic. That the inequalities are the right ones is a matter of sections 3 to 6. In the first version both programs passed although section 6 was wrong.
The numbers in section 5 have enormous room: the needed exponents are below 300, and `q` gives more than `10¹⁰`. All of the `β` goes into Lemma 1.

Floating point, not evidence: [toy_gas.py](gas/exploration/toy_gas.py) takes small random gases with exclusion and interactions of two and three clusters, sums them exactly and compares the covariance with the bound of Lemma 4 (with the exact `ρ`, `A` and the solution of `U = ‖DΦ‖ + AU` in place of `2cW`): 770 gases, the largest quotient is 0.84.

## 8. What is left

* The reader did not check Reviews 131 to 141, Review 142 outside section 7, the densities of Review 144, and the proofs of the theorems of Brascamp–Lieb and of Bubeck, Eldan and Lehec. The statements about the SU(2) integral were not tested numerically, only their parts and a model with 8 spins.
* All of the size of `β` goes into Lemma 1, into the Jacobian of the repair.
* Coarse fields with a few larger squares. Higher derivatives of the blocked action. The second step.

## 9. The readings

| Finding | Repair |
|---|---|
| **The first proof of Corollary L was wrong** (the owner's other AI). It turned all 27 crossing links of a face by `e^{sw}` and claimed that the average turns by `e^{sw}`. *Counterexample on a flat field:* apply to the field 1 the gauge transformation that is the unit quaternion `i` on the 27 source sites of the face and 1 elsewhere. All squares and averages stay 1, but for `w = j` the average then turns by `e^{−sj}`. Confirmed by the author ([rotation.py](gas/exploration/rotation.py)) and by the reader | section 6, with the proof of the other AI |
| Section 3: when is a face outside `K`; what are the coordinates of a face next to a defect; the outer edge of the frozen zone (both readings) | written out |
| Lemma 3: the argument did not cover the distances 3 and 4 | the trivial bound up to the distance 7 |
| `A_{γγ'} ≤ q^{|γ'|}ε` was true but not for the reason given | the line with `tanh` |
| Lemma 1 uses a cancellation that the text did not name | named |
| The programs still checked the number of the false proof; the test did not see section 5 and the cut (eight of eleven damages of the reader) | numbers of the new section 6 in both programs; more common numbers; the damages are in the test |
| The constant of Corollary L: `3.2·10⁹` in the first version and in the new proof as it was supplied | `2500`, by the reader's cutoff |
| Second look of the reader: the title without hypotheses; "fields between"; uniformity in step 5; the derivative exists? | wording; the inequality is for the mixed difference and needs no derivative |
