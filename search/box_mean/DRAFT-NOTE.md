# YM4-BOX-R136: the box number of 2×4³ for 93/100 ≤ β ≤ 95/100, in integers (DRAFT)

30 December 2026. **Draft. Written by an AI, read by nobody else yet. Not registered.** It extends [Review 132](NOTE-YM4-BOX-R132-20261228.md) by one lemma. The checked range stays 0 < β ≤ 93/100.

## 1. Statement

SU(2), four dimensions, weight exp(β·½Tr U) per plaquette, periodic cubic slices of even side ≥ 4, all gauge-invariant functions, winding sectors included.

| Range | Box number | Result |
|---|---|---|
| 93/100 ≤ β ≤ 95/100 | e(2) ≤ 425/10000 | **λ₁ ≤ (95/100)·λ₀** |

Everything is as in Review 132, except the three points of section 2. Fixed lattice spacing. Nothing about β > 95/100 or the continuum.

## 2. What changes against Review 132

1. **States of energy 4 and 6.** Their loss is bounded with the mean of `ϱ = Σ|s|²` under the weight `W²` (Lemma M below) in place of the supremum. The program takes the smaller of the two bounds. The states of energy 8 and more keep the suprema.
2. **A constant in the rounding bound.** `w(1)⁴ ≤ 27` becomes `w(1)⁴ ≤ 30`, in `overlap.c` and in the test of `final.py`. The value is 28.71 at β = 95/100.
3. **Couplings.** 930, 935, 940, 945, 950 (in 1/1000).

## 3. Lemma M

**Lemma M.** Let `r_J = I_{2J+1}(8β)/I_1(8β)`. Take a label set of the slice `2³` and a set `A` of links, no two of them in a common plaquette, such that every link of `A` has label 1 or lies on a closed chain. Reduce the label set as in Lemma P: strands, chains, pairings. Then, for every twist,

    ∫W²ϱ ≤ ∫W² · Π_(closed chains, label n) (1 + Σ_{J=1..n} (2J+1) r_J^k) · Π(n+1)/2ⁿ · Π_sites C_k/(2k−1)!! · Σ_pairings average over permutations of Π_loops (1 + 3 r_1^k),

where `k` counts the links of `A` on the chain or loop. With `A` empty this is Lemma P.

*Proof.* The bound of Lemma P holds point by point with `Π|χ₁(loop)|²` in place of `4^loops` and `|χ_n|²` for a closed chain. Fix all links outside `A`. The weight `W²` is a product of `exp(±2β·½Tr U_p)` over plaquettes. No plaquette contains two links of `A`, so under `W²` the links of `A` are independent, and `U_ℓ` has the density
`∝ exp(2β·½Tr(U_ℓS_ℓ))`, `S_ℓ` a signed sum of four unit quaternions. With `S_ℓ = |S_ℓ|V_ℓ` the variable `U_ℓV_ℓ` has a class function as density, so the mean of `D^J(U_ℓ)` is `I_{2J+1}(κ)/I_1(κ)·D^J(V_ℓ)^{-1}`, `κ = 2β|S_ℓ| ≤ 8β`. The ratio increases with `κ`.
A link of label 1 lies on exactly one loop and is passed once. `|χ₁|² = 1 + χ₂`, `|χ_n|² = 1 + Σ_J χ_{2J}`. The mean of `χ_{2J}` over the links of `A` on the loop is the trace of a product of orthogonal matrices of size `2J+1` with factors at most `r_J`, so at most `(2J+1)r_J^k`. Different loops use different links of `A`, so the mean of the product is the product of the means, and every factor is nonnegative. Integrate over the other links. ∎

**The cut weight.** Review 132 uses `W′` with labels up to 9. `W′² ≤ (1+x)^48 W²` and back, so the lemma holds for `W′` with one more factor `(1+x)^96`, `x < 10⁻⁸`.

**Where it is used.** For a set `H` of states, all states `t`, and any twist,

    Σ_{s∈H, t} K_sK_t|W_st|² ≤ Σ_{s∈H} K_s² Σ_t |W_st|²      (H against H, by 2K_sK_t ≤ K_s² + K_t²)
    Σ_{s∈L, t: E ≥ 8} K_sK_t|W_st|² ≤ u⁸ Σ_{s∈L} K_s Σ_t |W_st|²,

and `Σ_t |W_st|² ≤ ∫W²|s|²`. Summed over the states of one label set this is `∫W²ϱ`. Lemma E of Review 93 and section 5 of Review 132 used `∫W²·sup ϱ` at this point.

**The choice of `A`** is free. `means.py` takes for each of the 8 and 37 orbits of label sets the set with the least bound at fixed trial ratios.

## 4. Result

| β | log Z(2;4,4,4) ≤ | log Z(4;4,4,4) ≥ | e(2) ≤ | Review 132 |
|---|---|---|---|---|
| 930/1000 | 0.2813746 | 0.5318456 | 0.0309034 | 0.0405023 |
| 935/1000 | 0.2904596 | 0.5479674 | 0.0329517 | – |
| 940/1000 | 0.2998329 | 0.5644505 | 0.0352152 | – |
| 945/1000 | 0.3095131 | 0.5812956 | 0.0377305 | – |
| 950/1000 | 0.3195234 | 0.5985030 | 0.0405436 | – |

Between the couplings: 21 cells, no gap, e(2) ≤ 0.0424730 in every cell, limit 425/10000, single rounds up to n = 97.

## 5. What limits the range now

At β = 955/1000 the bound is 0.0437095, at 960/1000 it is 0.0472970. The rounds fail near 0.0445. So this version ends near 0.955. The sampled loss of the energy-6 states is about 1/8 of the worst case, Lemma M gives about 1/3, so some room is left.
