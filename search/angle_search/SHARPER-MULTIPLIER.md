# A sharper bound for the multiplier

29 December 2026. Written by an AI. Read on 30 December by a second AI agent of the same kind (`reader_20261230/REPORT.md`, item C): correct. Notation of Review 131: window frame, `|h_ℓ| ≤ d_ℓΔ`, `Δ = (101/100)δ`, `δ ≤ 1/30`.

**Statement.** At a constrained stationary background with fine angles at most `δ` every multiplier satisfies

    |μ_f| ≤ (54δ + 99δΔ + 24δΔ²) / (1 − Λ),    Λ = 2e + (1 − x + e)q + q²/2,

`e = (1057/54)Δ²`, `x = 1 − e`, `q = 2e/(2x − e)`. At 1/33 this is 0.958 of the bound used in Review 131, at 1/30 it is 0.947.

*Proof.* Let `f` be the middle face of the window, crossed by 27 links. For a path `P` of the mean let `p` be the product of its links up to the midpoint of the crossing link and `s` the product from there on, both in the window frame, so `P = ps`.
`E` is the mean over the paths, `V = E ps`, `C = V/|V|`. `E|p−1|²` and `E|s−1|²` are at most `ED²Δ²`, `D` the sum of the deviations of the letters with one half for the crossing link; the exact value of `ED²` is `1057/54` for both.

1. *Test variation.* Take `a` supported on the 27 links with one common midpoint velocity `κYκ⁻¹` in the window frame, `Y` the unit vector along `μ_f`, `κ = E s/|E s|`. The paths of other faces do not use these links. So stationarity gives
   `DS[a] = |μ_f| ⟨CY, A⟩`, `A = E αYβ`, `α = pκ`, `β = κ⁻¹s`, with the inner product of quaternions.
2. *The constraint from below.* `⟨CY, αYβ⟩ = 1 − ½|αYβ − CY|²`. Put `ᾱ = Eα`, `b = Eβ = |E s| > 0`, `a₀ = ᾱ/|ᾱ|`. Since `a₀` and `1` are the unit quaternions closest in the mean to `α` and `β`, `E|α−a₀|² ≤ E|p−1|² ≤ e` and `E|β−1|² ≤ e`,
   and `1 − |ᾱ| ≤ e/2`, `1 − b ≤ e/2`. Hence `E|αYβ − a₀Y|² ≤ (2√e)² = 4e`. Next `V = ᾱb + ε₁` and `E αYβ = ᾱYb + ε₂` with `|ε₁|, |ε₂| ≤ (E|α−ᾱ|²·E|β−b|²)^½ ≤ e`. So `|C − a₀| ≤ 2e/(2x − e) = q`, because `|ᾱ|b ≥ 1 − e = x`,
   and `|E αYβ − a₀Y| ≤ 1 − x + e`. Expanding the square around `a₀Y`, `½E|αYβ − CY|² ≤ 2e + (1 − x + e)q + ½q²`.
3. *The action from above.* 54 squares contain one of the 27 links and give at most `δ` each. The 54 squares inside the face contain two, `A` and `C`, and two side links `B`, `B'`. Let `ρ` and `λ` be the vector parts of the two products from the
   midpoint of `A` to the midpoint of `C`, along `B'` and along `B`. The derivative of such a square along `Y'` is `2|Y'·(ρ×λ)| = |Y'·((ρ−λ)×(ρ+λ))|`. The two products differ by the holonomy, so `|ρ−λ| ≤ δ`. And `|ρ+λ| ≤ (d_B + d_B')Δ + ½d_Ad_CΔ²`: with
   `X = e^{h_A/2}`, `Z = e^{h_C/2}` the sum of the products is `XZ̄ + X̄Z + X(B'−1)Z̄ + X̄(B−1)Z`, and the vector part of `XZ̄ + X̄Z` is `−2x×z`. Over the 54 squares `Σ(d_B + d_B') = 99` and `Σd_Ad_C = 48`. ∎

The sums 1057/54, 99 and 48 are exact and were computed from the lattice. In floating point the left side of step 2 was at least 0.990 at `δ = 1/30` on the fields that were tried (0.9937 for random and aligned ones); that is no lower bound. The proved bound is 0.9544; the identity of step 3 holds to 10⁻¹⁶. So there is more room here.
