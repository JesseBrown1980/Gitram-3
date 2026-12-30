# Lemma M: averages in place of worst cases for the states of energy 4 and 6

30 December 2026. Written by an AI, read on 30 December by a second AI agent of the same kind (`reader_20261230/REPORT.md`): **correct after repairs in the text of the note**. Exploration for the step from β = 0.93 to 0.95. Notation of Review 132, sections 4 and 5.

**What it replaces.** The remainder bound of Review 132 uses, for the block with both indices in the same set `H` of states,

    Σ_{s,t∈H} K_sK_t|W_st|² ≤ Σ_{s∈H} K_s² Σ_{t∈H} |W_st|²
                            ≤ Σ_{s∈H} K_s² ∫W²|s|²
                            ≤ ∫W² · Σ_{a} K_a² sup ϱ_a.

Here H is a union of complete label sets a, with K_s constant on each set and ϱ_a the sum of |s|² over its basis. The first inequality uses symmetry under exchanging s and t. Only after that step can the inner sum be extended to all states. Mixed energy blocks have separate estimates.

The second step takes the largest value of `ϱ = Σ|s|²` over all fields. Only the mean of `ϱ` with the weight `W²` is needed.

**Lemma M.** Let `r_J = I_{2J+1}(8β)/I_1(8β)`. Take a label set of the slice `2³` and a set `A` of links, no two of them in a common plaquette, such that every link of `A` has label 1 or lies on a closed chain. Reduce the label set as in Lemma P: strands, chains, pairings. Then, for every twist,

    ∫W²ϱ ≤ ∫W² · Π_(closed chains, label n) (1 + Σ_{J=1..n} (2J+1) r_J^k) · Π(n+1)/2ⁿ · Π_sites C_k/(2k−1)!! · Σ_pairings average over permutations of Π_loops (1 + 3 r_1^k),

where `k` counts the links of `A` on the chain or loop. With `A` empty this is Lemma P.

*Proof.* The bound of Lemma P holds point by point with `Π|χ₁(loop)|²` in place of `4^loops` and `|χ_n|²` for a closed chain. Fix all links outside `A`. The weight `W²` is proportional to the product of `exp(±2β·½Tr U_p)` over plaquettes. No plaquette contains two links of `A`, so conditional on the other links under `W²`, the links of `A` are independent, and `U_ℓ` has the density
`∝ exp(2β·½Tr(U_ℓS_ℓ))`, `S_ℓ` a signed sum of four unit quaternions. With `S_ℓ = |S_ℓ|V_ℓ` the variable `U_ℓV_ℓ` has a class function as density, so the mean of `D^J(U_ℓ)` is `I_{2J+1}(κ)/I_1(κ)·D^J(V_ℓ)^{-1}`, `κ = 2β|S_ℓ| ≤ 8β`. For a zero staple the conditional law is Haar and all nontrivial means vanish. For positive κ the ratio increases with κ. Indeed, `I_{m+1}(κ)/I_m(κ)` is the mean of t on [−1,1] with density proportional to `exp(κt)(1−t²)^{m−1/2}`, by differentiating the integral for `κ^{-m}I_m(κ)`. Its derivative is the variance of t. The ratio used here is the product for m from 1 to 2J. For the reversed orientation the representation matrix is replaced by its adjoint, with the same scalar bound.

A link of label 1 lies on exactly one loop and is passed once. `|χ₁|² = 1 + χ₂`, `|χ_n|² = 1 + Σ_J χ_{2J}`. The mean of `χ_{2J}` over the links of `A` on the loop is the trace of a product of orthogonal matrices of size `2J+1` with factors at most `r_J`, so at most `(2J+1)r_J^k`. Different loops use different links of `A`, so the mean of the product is the product of the means, and every factor is nonnegative. For the colour bound of Lemma D, first separate the closed chains. The remaining component has a pointwise colour bound independent of the closed chains. Multiplying by the same averaged closed-chain factors therefore bounds the whole expression as well. This permits the smaller of the pairing and colour estimates in `means.py`. Integrate over the other links. ∎

**The cut weight.** Review 132 uses `W′` with labels up to 9. `W′² ≤ (1+x)^48 W²` and back, so the lemma holds for `W′` with one more factor `(1+x)^96`, `x < 10⁻⁸`.

## Tests and effect (floating point, exploration only)

* **Same starting point.** `mean.py` lists the label sets with its own code: 174 sets at energy 4, 2,636 at energy 6, and with `A` empty it gives the same sums of suprema as `states.c` of Review 132 in every flux sector.
* **No violation.** For all 45 classes (energy 4 and 6) the mean of `ϱ` under `W²` was sampled at β = 0.95 (`clsmc.c`). It is below the bound in every class; the largest quotient is 0.66. Untwisted weight only.
* **Room left.** The sampled loss of the energy-6 states is about 1/8 of the worst case. Lemma M gives 0.45, 0.32, 0.35 and 0.30 of it in the four flux sectors.

| β | e(2) ≤, as in Review 132 | e(2) ≤, energy 4 and 6 with Lemma M | needed, about |
|---|---|---|---|
| 0.94 | 0.0505 | 0.0357 | 0.0445 |
| 0.95 | 0.0639 | 0.0410 | 0.0445 |
| 0.96 | 0.0832 | 0.0478 | 0.0445 |
| 0.97 | 0.1115 | 0.0566 | 0.0445 |

So 0.95 looks reachable with the present programs and one more inequality. These numbers use the older version of the integer sums (28 December) and floating-point factors. A certificate needs: the lemma read by somebody else, the factors in exact fractions, the current programs at new couplings from 0.93 to 0.95, and the cover between them.

## Update, 30 December: in integers

The lemma is in `programs/means.py` with exact fractions, and `programs/final.py` takes the smaller of it and the supremum. The current programs of Review 132 with this change give e(2) <= 0.0405436 at 0.950 and 0.0437095 at 0.955 (`nodes_*.txt`).
Between 0.930 and 0.950 there are 21 cells and no gap, e(2) <= 0.0424730, limit 0.0425 (`cov.py`). That gives lambda_1 <= 0.95 lambda_0 there . The lemma has a second AI reader since 30 December. Nothing is registered yet; the package is prepared as Review 136.
