# The nonlinear remainder of the single step: a first estimate (DRAFT)

> 30 December 2026, later: [DRAFT-2.md](DRAFT-2.md) replaces the radius `1/(4·10⁹)` below by `1/1100`. This file is kept as the first version.

30 December 2026. **Draft. Written by an AI, read by nobody else yet, not registered.** The owner put the nonlinear remainder next, after the milestone of [Review 134](https://github.com/JesseBrown1980/yang-mills-4-dimensional-continum-proof/pull/359). Notation of Reviews 128 and 131.

## 1. What is needed

Review 134 bounds the second variation **at** a constrained stationary background `U`. A blocking step integrates over fields **near** `U`. So the lower bound has to survive a finite distance from `U`, uniformly in the volume.

**Coordinates.** `W_ℓ = U_ℓ exp(a_ℓ)`, `Φ(a) = S(U exp a)`, `G_f(a) = Im(C_f⁻¹V_f)` with `C_f` fixed at `U`. Points `z = (u, v)` with `G_U*u = 0`, `E*v = 0`, and `a(z) = (u, v + Ey)`, where `y` solves `G(u, v + Ey) = 0`. Every path crosses the middle of its face exactly once,
so the equation for `y_f ∈ R³` involves only the links of the two blocks of `f`: the chart is local. Put `F(z) = Φ(a(z))`, `|·|_∞` the largest link norm, `‖w‖₈² = 64‖u'‖² + ‖v'‖²`.

## 2. Statement

**Theorem N1.** Let `U` be a constrained stationary background with fine plaquette angles at most `1/36`, on an even coarse side of at least four, and `ε = 1/(4·10⁹)`. On the convex set `Ω = {z: |u|_∞ ≤ ε, |v|_∞ ≤ ε}` the chart exists and is analytic, and for all `z ∈ Ω` and all `w`

    D²F(z)[w,w] ≥ (1/2)·(1/10)·⟨w, H_ref w⟩ ≥ (1/4000)‖w‖₈².

So `F` is strictly convex on `Ω`, `z = 0` is its only stationary point there, and for every `β > 0` the measure `∝ exp(−βF)dz` on `Ω` has covariance at most `(4000/β)·diag(1/64, 1)` (Brascamp–Lieb). `ε` does not depend on the volume.

**What it is not.** The radius is far too small to be of use: typical fluctuations fit into `Ω` only for `β` beyond about `10²²`. (One fluctuation; eight need about `4·10²⁴`.) It shows that the remainder is controlled uniformly in the volume. It does not contain the gauge-fixing and chart determinants, large fields, or a second step.

## 3. The identity

Let `a' = Da(z)[w]`, `a'' = D²a(z)[w,w] = Ey''`. Differentiating `G(a(z)) = 0` twice gives `DG[a'] = 0` and `DG[Ey''] = −D²G[a',a']`. Let `μ(z)` be the multipliers with `DΦ(a)[Ey] = μ·DG(a)[Ey]` for all `y`; they exist and are unique because `DG·E` is invertible, face by face. Then

    D²F(z)[w,w] = D²Φ(a)[a',a'] + DΦ(a)[Ey''] = (D²Φ − μ(z)·D²G)(a)[a',a'].                (1)

**The point `a(z)` need not be stationary, and no residual term appears.** At `z = 0` this is `⟨w, H_aug w⟩`.

## 4. Proof

`exp(a + sx)` has `k`-th derivative at most `|x|^k` in norm (write it as an integral over a simplex of products of unit quaternions). So the `k`-th derivatives of a plaquette or a path are at most the product of the sums `Σ|x_i|` over its links.
Let `x = ∂_t a(tz)`, `X = sup_t|x|_∞`, and `q_f = mean over the paths of (Σ|a'_i|)²`. Paths have at most 11 links and no link has more than `1992/1944` mean occurrences (Review 128, section 8), so `Σ_f q_f ≤ 11.28‖a'‖²`.

*Chart.* `A(a) = √27·DG(a)E`, `|A(0)⁻¹| ≤ 8/7` (D3M). Along the segment `|A(a) − A(0)| ≤ 11X`, so for `X ≤ 1/1000` `|A⁻¹| ≤ κ = 1/(7/8 − 11/1000)`. From `Aẏ = −√27 DG[(u,v)]` the lift is at most `11κε` per link, so `X ≤ (1 + 11κ)ε ≤ 14ε`, and the solution continues to `t = 1`.
As in Review 128, section 5, `‖a'‖² ≤ ‖u'‖² + ‖v'‖² + κ²(‖v'‖ + √75‖u'‖)² ≤ 4‖w‖₈²`.

*Multipliers.* Plaquette angles in the ball are at most `δ + 4X`. Testing with `Ey` gives `|μ_f| ≤ κ·27·6(δ + 4X) ≤ 6`. Differentiating `μ·DG[E·] = DΦ[E·]` gives `|∂_tμ_f| ≤ κ(27·6·4 + 6·11)X ≤ 830X`.

*Change of (1) along the segment.*

| Term | Bound, times `X‖a'‖²` |
|---|---|
| `D³Φ[x,a',a']` | 96 |
| `∂_tμ·D²G[a',a']` | 9315 |
| `μ·D³G[x,a',a']` | 744 |
| `2(D²Φ − μD²G)[∂_ta', a']`, with `∂_ta' = E∂y'`, `DG[∂_ta'] = −D²G[x,a']`, `‖∂_ta'‖ ≤ 111X‖a'‖` | 5758 |

The sum is below `16000`. So `|D²F(z)[w,w] − D²F(0)[w,w]| ≤ 16000·14ε·4‖w‖₈² = 896000ε‖w‖₈²`. By Review 134 `D²F(0) ⪰ (1/10)H_ref`, and by Review 128, section 7, `H_ref ⪰ ‖·‖₈²/200`. With `ε = 1/(4·10⁹)` the change is at most half of the floor. ∎

All numbers are checked in exact fractions by `check_constants.py`. It has not been tested against real fields.

## 5. How to make the radius useful (plan, not proved)

The loss comes from the floor `1/200` of `H_ref` (sampled value about 1/2), the triangle inequality for `∂μ` and `∂a'`, and comparing with `‖w‖₈` in place of the curl. Identity (1) shows a better way:

1. At `W = U exp a(z)` the form is again a Wilson form minus multipliers. The window inequality of Review 131, formula (1) there, is algebraic: it needs plaquette angles at most `1/36` at `W` and a bound of `|μ_f|`, **not** stationarity.
2. Stationarity enters only when the slice is changed. So build the chart on the slice of Review 131 (`B*b = 0`, also block-local) and not on the Coulomb slice. Then no change of slice is needed at `W`, up to terms of second order in `X`.
3. What remains to be charged: the multiplier grows by `|∂μ|X`, with `|∂μ|` near 250 after the counting of Review 129 (54 squares at the rim of a face, each with a curl of at most `4X`), and the background has to start at an angle `1/36 − 4X`.
4. The tables at 1/36 have room for about 0.1 more in the bound of the multiplier. That suggests `X` near `5·10⁻⁴`. This is an estimate from floating-point margins; no table has been computed for it.
5. Then the determinants: the gauge-fixing and chart Jacobians are products of local factors without a `β`. Their second derivatives have to be bounded once.
