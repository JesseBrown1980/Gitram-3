# Draft 7: every bad block costs a fixed amount of action, and the full measure has the free energy of the nearly flat fields (1 January 2027)

**Status: written, not read by anyone.** Written by an AI. Two whole-number programs (`full/`) agree. **No second reading, no human review, no external review.** Until a second reader has derived it again, treat it as a claim.
It continues Reviews 137, 140, 141, [Draft 5](DRAFT-5.md) and [Draft 6](DRAFT-6.md); notation as there. It carries out the plan of Draft 6, section 6.

## 1. Statement

One blocking step in four dimensions, SU(2), blocks of `3⁴` sites, a torus of `N` blocks with at least three in every direction, Wilson action `S(W) = Σ_p (1 − cos|W_p|)`, where `|e^X| = |X| ≤ π` is the *angle* of a group element. `C` is a coarse field (one link per face), `V_f(W)` the mean over the paths of the face, `V̂ = V/|V|`. The averages are fixed **up to a tiny `η`**:

    𝒵(A) = ∫_A Π dW_ℓ  e^{−βS(W)}  Π_f κ(V̂_f(W) C_f⁻¹),      κ = (ball of radius η) / (its Haar volume).

`κ` has integral 1, so the step does not change the partition function. `𝒩` is the set of nearly flat fields: all squares have angles at most 1/1300.

**Theorem F.** Let `β ≥ 9¹⁹`, `e^{−1000000} ≤ η ≤ 10⁻¹¹`, and let all squares of `C` have angles at most `3·10⁻⁹`. Then, with `q = exp(−β/(3·10⁷))`, which is below `e^{−4·10¹⁰}`,

    𝒵(𝒩) ≤ 𝒵(all fields) ≤ (1+q)^N 𝒵(𝒩).

So the free energy per block of the full measure and that of the nearly flat fields differ by at most `q`, in every volume.

Call a block *bad* if it owns a square (by its lowest corner) with an angle above 1/2800, and let `Y(W)` be the set of bad blocks. More precisely, `𝒵(Y(W) = Y) ≤ q^{|Y|} 𝒵(𝒩)` for every `Y`.

**Corollary.** In the full conditional measure the probability that all blocks of a set `X` are bad is at most `q^{|X|}(1+q)^N`, and the probability of any bad block is at most `(1+q)^N − 1`.

**No background is assumed.** The comparison field is explicit: 1 on every link inside a block and `C_f` on all 27 links of a face. Its averages are exactly `C`, its squares inside the blocks and along the faces are exactly flat, and those at the corners are the squares of `C`. Draft 6 uses only the angles of the background, not that it is stationary, so it applies.

**What this is not.**
* `9¹⁹ ≈ 1.4·10¹⁸` is an enormous `β`. The range checked from the strong side ends at 0.93. Nothing is said about the couplings between.
* One step only, for the Wilson action. After a step the action is no longer Wilson's, and the next step needs more than this.
* The coarse field has to be flat everywhere. At `β = 9¹⁹` the size `β^{−1/2}` is `0.9·10⁻⁹`, so `3·10⁻⁹` is not far from a typical coarse field, and in a large volume some squares of `C` will be larger. Nothing is said about these.
* The averages are fixed up to `η`, not exactly (section 7).
* The corollary for a single block has the factor `(1+q)^N`. That is at most 3 up to `e^{4·10¹⁰}` blocks, but it is not uniform in the volume.
* No decay of correlations and no mass gap follow. `YM4-27S`, `YM4-27` and the continuum stay OPEN.

## 2. Coordinates

Let `T(p)` be the set of blocks touched by a square: one (*inside*), two (*face square*) or four (*corner square*, four crossing links). A block owns 216, 216 and 54 of them. The owner belongs to `T(p)`.

**Near good blocks.** If `B` is good, all its inside squares have angles at most `δ₁ = 1/2800`. By Draft 6, section 4, steps 1 to 3, with the comparison field above, there is a gauge transformation `h`, 1 at the centre, such that the internal links are `e^{b_ℓ}` and the flat divergence of `b` vanishes inside `B`; and `|b_ℓ| ≤ 0.00054`. If both blocks of a face are good and `κ ≠ 0`, the crossing links are `e^{b_ℓ}C_f` with `|b_ℓ| ≤ 0.00225`. (Averages that differ by `η` from `C` add `η` to the first bound and `1.01η` to the mean in Lemma 1(b); at most `2η` at the end. These bounds are local: they use only squares of the blocks in question.)

**The mean.** By the identity of Draft 6, section 2, the signed mean over the paths of `b` on the internal links of one block is zero. Every crossing link has the weight 1/27. So write for a face

    b_ℓ = x_ℓ + s_f,   Σ_ℓ x_ℓ = 0,   V̂_f C_f⁻¹ = e^{v_f},   |v_f| ≤ η.

Given the internal `b`, `x_f` and `v_f`, the shift `s_f` is the solution of `Im(E_P[Π_P e^{b}] e^{−v_f}) = 0`. All lengths along a path add up to at most `K = 0.0078`, so the solution is unique and `|s_f| ≤ 1.01η + 0.56K²`. Differentiate along a path of fields with velocities `b'` (scalings of each group): an insertion at a link of a path differs from `b'_ℓ` by at most `K|b'_ℓ|`, hence

    |s_f'| ≤ e_f,  e_f = K/(1−K) · E_P[Σ_{P inside}|b'| + |x'|],        |s_f''| ≤ (1−K)⁻¹ E_P[(Σ_P|b'|)²].       (1)

The *groups* are the internal `b` of a block (408 dimensions) and the `x` of a face (78). With `h` (240 per block) and `v_f` (3 per face) they are coordinates of the fields near the comparison field, and the map to the fields is one to one there: two gauge transformations between fields in the slice differ by one that is small and is the fixed point of a contraction.

## 3. The repair

Let `W` have the bad set `Y`. `d(B)` is the distance of a block to `Y` in steps between neighbours, `r = 1/35`, and

    u_B = e^{−r d(B)},    u_f = max of its two blocks,    u_p = e^{−r(min+max of d over T(p))/2}.

The repaired field `W'` has the coordinates `(1−u_B)b`, `(1−u_f)x`, and the same `v_f`; for the blocks of `Y` and the faces that touch `Y` it has `b = 0`, `x = 0`, `v = 0`. It depends only on the coordinates of the good blocks and of the faces between them.

**Proposition.** `S(W') ≤ S(W) − (t − t')|Y|`, `t = 1 − cos δ₁ ≥ 6.377·10⁻⁸`, `t' ≤ 9.3·10⁻⁹`, and all squares of `W'` have angles at most 0.00070 < 1/1300.

*The idea.* Shrinking everything by one factor `1−u` lowers the action of a square by about the share `2u`. The factors differ from block to block, but only by `u(e^r − 1)`, so this costs about `r²u` times `|b|²`; and `|b|²` is bounded by the action, because `b` has no divergence. The gain is of first order in `u`, the cost has the small factor `r²`. It does not matter where the action of `W` is.

## 4. Three inequalities for the flat lattice

For fields without divergence inside the blocks, one component; `curl b` on a square; `n_ℓ` the number of nonzero transverse coordinates of a link:

    (a) Σ|b|² ≤ (100/199) Σ(curl b)²   on a block,
    (b) Σn|b|² ≤ (5/4) Σ(curl b)²      on a block,
    (c) Σ|x|² ≤ (27/10) Σ_between(curl b)² + (51/100) Σ_inside(curl b)²    on two neighbouring blocks with the 27 links between them, Σx = 0.

Both programs prove them for every field: 64 or 80 times the squares of the divergences (and of `Σx`) are added, and the matrix of the difference is shown to be positive, once by elimination with a bound for the rounding, once by an exact product `XAXᵀ` that is dominated by its diagonal. (For (a) there is a proof without a computer, with the constant 1/2: in the modes of the four paths with three points, eigenvalues 0, 1, 3, `curlᵀcurl` is the sum of the four eigenvalues on fields without divergence, and a field with only one nonzero eigenvalue is a gradient. So the sum is at least 2.)
A constant added to the 27 crossing links does not change a curl along the face, so (c) holds for `x = b − s_f` with the curl of the true `b`.

## 5. Proof of the proposition

For an internal link let `q_ℓ = |b_ℓ|²`, for a crossing link `q_ℓ = (21/20)|x_ℓ|² + 21e_f²`, with `b' = b`, `x' = x` in (1). So `q_ℓ ≥ (|x_ℓ|+e_f)²`, the square of the velocity when all groups are scaled at unit speed.

**Good squares, `T(p)∩Y = ∅`.** Their action depends only on the groups of `T(p)` and of the faces between these blocks.
*One factor.* Let `φ(λ)` be the action of `p` when all these groups are multiplied by `λ`, with `v` fixed. `φ(1) = s_p(W)`. At `λ = 0` only corner squares are bent, by at most `ε₀ = 3·10⁻⁹ + 4.05η`. The product around the square moves with the velocity `ξ`, and `φ'' = |ξ|²cos + ξ'·Im ≥ −sin θ̄ |ξ'| ≥ −N_p`,

    N_p = sin θ̄ [(Σ₄ velocities)² + Σ|s_f''|],

`θ̄ ≤ 0.00041` the largest angle on the way (`θ̄² ≤ 1.001(δ₁² + θ̄N/4)`). So `φ(1−u) ≤ (1−u)φ(1) + uφ(0) + ½u(1−u)N_p`.
*Different factors.* Going from the factor `1−u_p` to the true factors moves the product by at most `D = ρ_p u_p Σ₄√q_ℓ`, with `ρ_p = 0` inside, `e^{r/2}−1` on faces, `e^r−1` at corners. Since `1−cos(α+D) ≤ s + √(2s)D + ½D² ≤ (1+½u)s + (1/u+½)D²`,

    s_p(W') ≤ (1 − ½u_p) s_p(W) + u_p [¾ε₀² (corners only) + ½N_p + (3/2)ρ_p²(Σ₄√q)²].               (2)

**Squares that touch `Y`.** Here `W'` has factors `1−u ≤ r` (for the blocks at distance 2 that enter `s_f`, `2r`). So `|W'_p| ≤ ε₀ + rΣ₄(|x|+2e_f)` or the same with `|b|`, and `s_p(W') ≤ 0.55r²(Σ₄…)² + 5.5ε₀²`. The constants of (2) are large enough to cover the first term. At most 864 squares touch a block. Their old action is saved completely; each bad block owns one square with at least `t`.

**The sum.** `(Σ₄√q)² ≤ 4Σ₄q`. An internal link lies in `n` face squares and `6−n` inside squares, a crossing link in `k ≤ 3` corner squares and `6−k` face squares. By (1) and Cauchy–Schwarz `Σ_f|s_f''|` is at most `Σ_ℓ q_ℓ` times the mean of (length of the path)·(visits); a face square contains two crossing links that are moved by nearly the same `s_f''` in opposite directions. By (a), (b), (c) all costs are at most

    𝒦 Σ_p u_p (curl b)²    over the inside and face squares between good blocks,

with the factor `e^{2r}` for comparing weights inside `𝒦`. And `|curl b| ≤ |W_p| + 0.55(Σ₄|b|)²` by Lemma 2 of Draft 6, where one factor `Σ₄|b| ≤ 0.0058` is small and the other is again bounded by the curl; so `Σu(curl b)² ≤ 1.05·2.002·(1.04)²Σu_p s_p(W)` plus a term with `η²`. In total

    costs ≤ 0.424 Σ_p u_p s_p(W),    saved: 0.5 Σ_p u_p s_p(W).

What remains is `−t|Y|` and the terms with `ε₀` and `η`: `54·¾ε₀²e^r Σ_B u_B + 864·5.5ε₀²|Y| + …`, and `Σ_B u_B ≤ |Y| coth(r/2)⁴ ≤ 2.41·10⁷|Y|`. They are `t'|Y|`. The bound of the squares is (2) with the largest values. ∎

## 6. Proof of Theorem F

Fix `Y ≠ ∅`. *Inner* are the blocks of `Y` and the at most `8|Y|` faces that touch them, *outer* the others.

**From above.** Every field with bad set `Y` and `κ ≠ 0` has outer coordinates as in section 2. In them the measure is `dh Π_B J_B(b) db Π_f J_f dx dv`; `h` has Haar measure since everything is invariant. Replace `e^{−βS(W)}` by `e^{−β(t−t')|Y|}e^{−βS(W')}`. Nothing now depends on the inner links except the inner `κ ≤ 1/vol(η)`; their integral is at most `vol(η)^{−8|Y|}`.

**Change of variables** to the shrunk coordinates. The Jacobian is `Π_B(1−u_B)^{−408}Π_f(1−u_f)^{−78}` over the outer groups. With `c_k = coth(kr/2)` its logarithm is at most

    |Y| Σ_k (1/k)[408(c_k⁴−1) + 78(4c_k⁴+4c_k³−8)] ≤ 1.805·10¹⁰ |Y|.

The densities change little: `log J_B` by at most `13u_B` (the trace of `M₀⁻¹dM`, 648 dimensions, at most `√340|b|` each, or `11.74·3|b|` in the maximum norm) and `log J_f` by at most `u_f/10`; together `3.4·10⁸|Y|`.

**From below.** `𝒵(𝒩)` is at least the integral over the same shrunk outer coordinates and, for the inner groups, over `|b_ℓ|, |x_ℓ| ≤ 1/(10⁴β)`, `|v| ≤ min(η, 1/(10⁴β))`. The coordinates are one to one, these fields are in `𝒩`, and their action is that of `W'` up to `1/β`. The inner integrals cost `408(log(10⁴β)+3) + 137·3` per block (`J_B(0) ≥ (2π²)^{−136}e^{−1}`: the determinant is a power of the number of spanning trees of the block) and `78(log(10⁴β)+2) + 84 + 3log(1/min(η, …)) + …` per face; the factor `vol(η)` cancels. Together at most `2.5·10⁷|Y|`; almost all of it is the smallest allowed `η`.

**The sum.** `β(t−t') ≥ 7.36·10¹⁰` at `β = 9¹⁹`, the rest is at most `1.84·10¹⁰`. So the exponent is at least `5.52·10¹⁰ ≥ β/(3·10⁷) = 4.5·10¹⁰`. It grows faster than `β/(3·10⁷)`, since only `log β` enters the rest. Hence `𝒵(Y(W)=Y) ≤ q^{|Y|}𝒵(𝒩)`; for `Y = ∅` this is trivial. Sum over all sets `Y`. ∎

## 7. Where the numbers come from, and what could be better

* *The coupling.* A bad block has to pay for shrinking about `(2/r)⁴` blocks with 408 + 4·78 dimensions each. With `r = 1/35` this gives `β t ≥ 1.8·10¹⁰`.
* *The rate is far from the truth.* In the linear problem, all fields of a torus with two blocks per direction (floating point, [worst.py](full/exploration/worst.py)): up to the rate 0.4 no field saves less than the full share, at 0.7 at least 0.60 is saved, at 1.0 the repair fails. A proof with the rate 0.4 would need about `10⁴` times less `β`.
* *Why `η`.* For wild fields the density of `V̂_f` is not bounded; a smeared average has density at most `1/vol(η)`. The limit `η → 0` is not proved.
* The tests with SU(2) fields ([repair_test.py](full/exploration/repair_test.py), floating point, torus with 3 blocks per direction, a coarse field in a random gauge, one to three bad blocks, random and smooth fields): averages kept to `10⁻¹⁵`, (2) holds for every square, the change is about −1.07 times `Σu_p s_p`, where the proof needs −0.076. The shift and its derivatives stay below 2 per cent of the bounds (1), the density of a block changes by less than 10⁻⁴ per unit of the weight where 13 is allowed ([shift_test.py](full/exploration/shift_test.py)).

## 8. Programs

[full144.py](full/full144.py): the inequalities by elimination; the single links by running `coverage/cover143.py`; the estimates; closed formulas for the sums. [own144.py](full/own144.py): the inequalities by exact products; its own iteration for the links; kinds of squares found by looking at every square of a piece of the lattice; blocks and faces counted by distance. The nine common numbers agree to one part in a hundred. [test_full.py](full/test_full.py) compares them and tries 28 damaged copies: all are refused or move a number away from the other program.
*What the second program is worth:* sections 2 (numbers), 4 and the Jacobian are independent. The estimates of section 5 are the same formulas written twice, by the same author. They need a reader.

## 9. What a reader should try to break

1. Section 2: are `(h, b, x, v)` coordinates for **every** field with bad set `Y`, near the good blocks that touch `Y`?
2. Formula (1) and the use of the identity when the blocks have different factors.
3. Formula (2), in particular that `φ` contains only groups near `p`, and the squares that touch `Y`.
4. The weights: is `e^{2r}` enough everywhere?
5. Section 6: the integral over the inner links, and the lower bound.
6. Small tori, and squares counted twice.
