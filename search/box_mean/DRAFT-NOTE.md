# YM4-BOX-R136: the box number of 2×4³ for 93/100 ≤ β ≤ 95/100, in integers (DRAFT)

30 December 2026. **Draft. Written by an AI, awaiting a full second reading. Not registered.** It extends [Review 132](https://github.com/JesseBrown1980/yang-mills-4-dimensional-continum-proof/blob/a7fe433c8767cd33abaaf6e7ff08a0a569cea796/docs/certificate-atlas/NOTE-YM4-BOX-R132-20261228.md) by one lemma. The checked range stays 0 < β ≤ 93/100.

## 1. Statement

SU(2), four dimensions, weight exp(β·½Tr U) per plaquette, periodic cubic slices of even side ≥ 4, all gauge-invariant functions, winding sectors included.

| Range | Box number | Result |
|---|---|---|
| 93/100 ≤ β ≤ 95/100 | e(2) ≤ 425/10000 | **λ₁ ≤ (95/100)·λ₀** |

Everything is as in Review 132, except the three points of section 2. Fixed lattice spacing. Nothing about β > 95/100 or the continuum.

## 2. What changes against Review 132

1. **States of energy 4 and 6.** Their loss is bounded with the mean of `ϱ = Σ|s|²` under the weight `W²` (Lemma M below) in place of the supremum. The program takes the smaller of the two bounds. The states of energy 8 and more keep the suprema.
2. **A constant in the rounding bound.** `w(1)⁴ ≤ 27` becomes `w(1)⁴ ≤ 30`, in `overlap.c` and in the test of `final.py`. The value is at most 28.71 at β = 95/100.
3. **Couplings.** 930, 935, 940, 945, 950 (in 1/1000).

## 3. Lemma M

**Lemma M.** Let `r_J = I_{2J+1}(8β)/I_1(8β)`. Take a label set of the slice `2³` and a set `A` of links, no two of them in a common plaquette, such that every link of `A` has label 1 or lies on a closed chain. Reduce the label set as in Lemma P: strands, chains, pairings. Then, for every twist,

    ∫W²ϱ ≤ ∫W² · Π_(closed chains, label n) (1 + Σ_{J=1..n} (2J+1) r_J^k) · Π(n+1)/2ⁿ · Π_sites C_k/(2k−1)!! · Σ_pairings average over permutations of Π_loops (1 + 3 r_1^k),

where `k` counts the links of `A` on the chain or loop. With `A` empty this is Lemma P.

*Proof.* The bound of Lemma P holds point by point with `Π|χ₁(loop)|²` in place of `4^loops` and `|χ_n|²` for a closed chain. Fix all links outside `A`. The weight `W²` is proportional to the product of `exp(±2β·½Tr U_p)` over plaquettes. No plaquette contains two links of `A`, so conditional on the other links under `W²`, the links of `A` are independent, and `U_ℓ` has the density
`∝ exp(2β·½Tr(U_ℓS_ℓ))`, `S_ℓ` a signed sum of four unit quaternions. With `S_ℓ = |S_ℓ|V_ℓ` the variable `U_ℓV_ℓ` has a class function as density, so the mean of `D^J(U_ℓ)` is `I_{2J+1}(κ)/I_1(κ)·D^J(V_ℓ)^{-1}`, `κ = 2β|S_ℓ| ≤ 8β`. For a zero staple the conditional law is Haar and all nontrivial means vanish. For positive κ the ratio increases with κ. Indeed, `I_{m+1}(κ)/I_m(κ)` is the mean of t on [−1,1] with density proportional to `exp(κt)(1−t²)^{m−1/2}`, by differentiating the integral for `κ^{-m}I_m(κ)`. Its derivative is the variance of t. The ratio used here is the product for m from 1 to 2J. For the reversed orientation the representation matrix is replaced by its adjoint, with the same scalar bound.

A link of label 1 lies on exactly one loop and is passed once. `|χ₁|² = 1 + χ₂`, `|χ_n|² = 1 + Σ_J χ_{2J}`. The mean of `χ_{2J}` over the links of `A` on the loop is the trace of a product of orthogonal matrices of size `2J+1` with factors at most `r_J`, so at most `(2J+1)r_J^k`. Different loops use different links of `A`, so the mean of the product is the product of the means, and every factor is nonnegative. For the colour bound of Lemma D, first separate the closed chains. The remaining component has a pointwise colour bound independent of the closed chains. Multiplying by the same averaged closed-chain factors therefore bounds the whole expression as well. This permits the smaller of the pairing and colour estimates in `means.py`. Integrate over the other links. ∎

**The cut weight.** Review 132 uses `W′` with labels up to 9. `W′² ≤ (1+x)^48 W²` and back, so the lemma holds for `W′` with one more factor `(1+x)^96`, `x < 10⁻⁸`.

**Where it is used.** Work in one flux sector. Write `H` for its states of energy at least 6 and `L` for those of energy 4. For every twist, the matrix of the real multiplication operator is Hermitian. Thus

    Σ_{s,t∈H} K_sK_t|W_st|² ≤ ½ Σ_{s,t∈H} (K_s²+K_t²)|W_st|²
                              = Σ_{s∈H} K_s² Σ_{t∈H} |W_st|²
                              ≤ Σ_{s∈H} K_s² Σ_{t} |W_st|².

The symmetry step uses both indices in H. Only the last inequality extends the inner sum to all states. For the mixed terms use `K_t ≤ u⁸` when `E(t) ≥ 8`. The transpose contributes the same amount and the pairs of energies 4 and 6 are evaluated separately, as in Review 132.

    Σ_{s∈L, E(t) ≥ 8} K_sK_t|W_st|² ≤ u⁸ Σ_{s∈L} K_s Σ_t |W_st|².

Bessel’s inequality gives `Σ_t |W_st|² ≤ ∫W²|s|²`. Summed over the states of one label set this is `∫W²ϱ`. Lemma E of Review 93 and section 5 of Review 132 used `∫W²·sup ϱ` at this point.

**The choice of `A`** is free. `means.py` takes for each of the 8 and 37 orbits of label sets the set with the least bound at fixed trial ratios.

## 4. Result

| β | log Z(2;4,4,4) ≤ | log Z(4;4,4,4) ≥ | e(2) ≤ | Review 132 |
|---|---|---|---|---|
| 930/1000 | 0.2813746 | 0.5318456 | 0.0309034 | 0.0405023 |
| 935/1000 | 0.2904596 | 0.5479674 | 0.0329517 | – |
| 940/1000 | 0.2998329 | 0.5644505 | 0.0352152 | – |
| 945/1000 | 0.3095131 | 0.5812956 | 0.0377305 | – |
| 950/1000 | 0.3195234 | 0.5985030 | 0.0405436 | – |

Running `python3 cov.py` with the five rounded upper bounds in `nodes_930_950.txt` covers the interval without gaps in 21 cells. The maximum upper bound, rounded up to seven decimal places, is 0.0424721. This is within the earlier ceiling 0.0424730 and the required limit 425/10000. The single rounds reach n = 97. This replay checks the cover and rounds given those inputs. Regenerate the five inputs with `python3 programs/cover.py programs work 950 945 940 935 930` from this directory.

The same rounded inputs with a finer subdivision (`python3 cov.py --finer`) give 46 cells with an upper bound of 0.041177. This optional check keeps the theorem and its limit unchanged.

## 5. What limits the range now

At β = 955/1000 the bound is 0.0437095, at 960/1000 it is 0.0472970. The rounds fail near 0.0445. So this version ends near 0.955. The sampled loss of the energy-6 states is about 1/8 of the worst case, Lemma M gives about 1/3, so some room is left.
