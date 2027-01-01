# Draft 5: all links at once, and correlations that decay with the distance, for cut-off measures (1 January 2027)

**Status: read and repaired.** Written by an AI. A second AI agent of the same kind read the first version on 1 January, derived every section and recomputed the main numbers ([report](reader_20270101b/REPORT.md)): *Theorems A to D are correct as stated; no false estimate; eleven repairs*. They are carried out (section 11) and were not read again. Two whole-number programs without shared code (`joint/`). **No human review and no external review.**
It continues [Review 140](https://github.com/JesseBrown1980/yang-mills-4-dimensional-continum-proof/blob/main/docs/certificate-atlas/NOTE-YM4-LINKS-AND-SQUARES-R140-20261231.md) and [Review 141](https://github.com/JesseBrown1980/yang-mills-4-dimensional-continum-proof/blob/main/docs/certificate-atlas/NOTE-YM4-AVERAGE-FIELD-R141-20270101.md) of the main repository. Notation as there: `U`, `Z`, `a(z) = z + τy(z)`, `F`, `𝒥`, `Ω`, `R = 1/173`, `r = 1/205`, `Φ_p`, `T`, `c_ℓ`, `c_p`, `f_i`, `f_c`.

## 1. Statements

The coarse torus has even side, at least four. `U` is a constrained stationary background; **its existence is assumed**. `ν` is the probability measure on `Ω = {z ∈ Z : |z_ℓ| ≤ R, |Φ_p(z)| ≤ r}` with density proportional to `e^{−βF}𝒥`. All bounds are uniform in the volume.
"Member" means one link or one square; its *length* is `|z_ℓ|` or `|Φ_p(z)|`, its *bound* `R` or `r`. Each block has 324 links and 486 squares.

**Theorem A (moved walls).** Let `β ≥ 9⁷` and let the angles of `U` be at most 1/3000. Choose for every member a number between 4/5 and 1, and let `Ω_s` be the set where each member has at most this share of its bound. Under `ν` restricted to `Ω_s`, still `|E z_ℓ| ≤ R/15` and `|E Φ_p(z)| ≤ r/20`. More exactly, for the kinds of links and squares of Review 141, in shares of `R` and `r`:

| `i0` | `i1` | `i2` | `i3` | `c0` | `c1` | `c2` | `c3` | `s0` | `s1` | `s2` | `f0` | `f1` | `f2` | `k0` | `k1` | `k2` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| .0142 | .0128 | .0148 | .0184 | .0245 | .0368 | .0510 | .0653 | .0267 | .0238 | .0253 | .0349 | .0359 | .0383 | .0434 | .0449 | .0473 |


**Theorem B (all at once).** Same assumptions. For a share `κ` let `e_ℓ`, `e_p`, `e_□` be the numbers of this table.

| `κ` | `e_ℓ`, one link | `e_p`, one square | `e_□`, all members of one block |
|---|---|---|---|
| 4/5 | 1.1·10⁻⁶ | 4·10⁻⁷ | 7·10⁻⁵ |
| 17/20 | 9·10⁻⁸ | 3·10⁻⁸ | 6·10⁻⁶ |
| 9/10 | 6·10⁻⁹ | 2·10⁻⁹ | 4·10⁻⁷ |
| 19/20 | 4·10⁻¹⁰ | 10⁻¹⁰ | 2·10⁻⁸ |

1. *Good regions.* For **every** set `Λ` of members, of any size, `ν(all members of Λ have at most the share κ of their bound) ≥ Π_{Λ}(1 − e)`. For the whole torus with `N` blocks: at least `e^{−e_□N}`.
2. *Free energy.* So for every measurable `Ω'` with `κΩ ⊂ Ω' ⊂ Ω` the integrals of `e^{−βF}𝒥` satisfy `e^{−e_□N} ≤ 𝒵(Ω')/𝒵(Ω) ≤ 1`: where exactly the cut is made changes the free energy per block by at most `e_□`.
3. *Bad regions.* Call a set `S` of members *separated* if the blocks touched by two different members are never equal or neighbours. Then `ν(every member of S has more than the share κ of its bound) ≤ Π_{S} e`.

In 1 and 3 the members behave at least as well as independent ones would. Both also hold under `ν` restricted to any `Ω_s` of Theorem A.

**Theorem C (decay).** Let `β ≥ 9⁷` and the angles of `U` be at most 1/360. Split the fluctuation into groups, one for every block and one for every face between two blocks (section 6). Let `K` be a product of convex sets, one in each group, each closed, bounded and with 0 in its interior, such that all links are at most 1/820 on `K`, and let `ν_K` be the probability measure on `K` with density proportional to `e^{−βF}𝒥`. Then for functions `f`, `g` with continuous second derivatives

    |Cov_{ν_K}(f,g)| ≤ (2/β) ‖f‖ ‖g‖ e^{−d/100},

`d` the distance, in blocks, between the **groups** on which `f` and `g` depend, `‖f‖² = sup_K Σ_g |∂_g f|²/φ_g`, `φ_g = 0.38` for blocks and `0.02298` for faces. For one component of one link `‖f‖² ≤ 2.64` inside a block and `≤ 44.5` between two blocks. (Such a component depends on three groups, its face and both blocks, so `d` is smaller than the distance of the links. `f` and `g` are functions of the coordinates `z` of one background.)

**Theorem D (such a set holds almost everything).** Let `β ≥ 9¹⁰` and the angles of `U` be at most 1/3000. The set `K` of section 8 is a product set as in Theorem C, lies in `Ω`, and `ν(K) ≥ e^{−10⁻²⁷N}` for `N` blocks.

So for `β ≥ 9¹⁰`, around a background as assumed with angles at most 1/3000, there is a small-field measure with the free energy of `ν` up to `10⁻²⁷` per block, whose correlations decay exponentially, uniformly in the volume.

**What this is not.**
* All measures are **cut off** at `Ω` or `K`. Nothing is said about the fields outside, or about the mass that the full conditional measure gives to them. This is the next gap.
* **Between `9⁷` and `9¹⁰` nothing says that the sets of Theorem C carry much of the mass.** At `9⁷` the wall 1/820 is at 1.8 of the proved standard deviations of a crossing link and the wall 1/1700 of section 8 at about one half. One has to expect that `K` cuts off a fixed share in every block there. In `β`, Theorem D is a factor 729 above the target `9⁷`.
* Theorem C is about product sets `K`. Decay is **not** shown for `ν` on `Ω` itself, whose walls `|Φ_p| ≤ r` join different groups.
* It is the decay of fluctuations around one background in **one** blocking step. It is not the mass gap: no second step, no continuum, nothing about the blocked action as a whole.
* The length 100 blocks is what the proof gives, not what is true. At the flat field the covariance falls by a factor of five or more per block (section 9). At short distance the bound is worse than the trivial one: it says something only beyond about 400 blocks.
* `YM4-27S` asks for a floor at the angle 1/30 and stays OPEN; so do `YM4-27` and the continuum. The checked range in `β` does not change.

## 2. Ideas

*A and B.* Cutting a convex set with more symmetric walls keeps everything that Review 141 uses. So its bound of the averages holds for all positions of the walls. Then one can move the walls in one after the other: each step costs the probability that **one** member is large under a measure of the same family. This is why no independence is needed.
For bad regions one needs the opposite: the curvature `T` has room for many members **at the same time**, because Review 140 estimates each of them with the curvature near it only.

*C.* Run two copies of the random walk that has `ν_K` as its law, with the same noise, one of them slightly tilted by `g`. Convexity pulls them together; measured with a weight that decreases away from `f`, it still does, if the weight changes slowly. The cut at the walls must not push the copies apart in the weighted distance. This is true when every wall belongs to one group, and it is why `K` is a product.

## 3. Proof of Theorem A

Review 141, sections 3 to 6, uses of `Ω`: it is convex, symmetric and contains 0 (so `tz ∈ Ω`, and the averages vanish at `t = 0`); the lower bound of `βT` on it; the bounds `|z_ℓ| ≤ R`, `X`; and the density of a member at its wall. All but the last pass to the subset `Ω_s`. The moments are bounded with the constants `c` of Review 140, which are the same on every convex subset (Brascamp–Lieb and Prékopa).

*Density at a wall.* Let a member have its wall at the share `s ≥ 4/5`, let the bounds of the averages be at most `m = 1/15` (links) or `1/20` (squares) of `R`, `r`, and let `σ ≤ R/8` be the standard deviation allowed by Review 140. `G(u) = P(length ≤ u)` is log-concave, so the density at the wall is at most `−log G(s₀)/(s − s₀)` for every `s₀ < s`. With `s₀ = 0.776 R` and the tail

    P(|ζ| ≥ tσ) ≤ (t²/3)^{3/2} e^{3/2−t²/2},  t² ≥ 3,                                                 (1)

this gives at most 0.12 for links and 0.07 for squares, instead of `34·10⁻⁴` and `40·10⁻⁴` in Review 141. The closing programs of Review 141, run again with these two numbers, still find all averages below `R/15` and `r/20`: the largest are 0.0653 for the link `c3` and 0.0473 for the square `k2`; the larger result of the two programs for every kind is the table of Theorem A. The continuity argument in `t` is unchanged; its hypothesis is now "at most these bounds", and the densities above use no more. ∎

## 4. Proof of Theorem B, 1 and 2

Number the members of `Λ`: `1, …, n`, and let `G_i` be the event that member `i` has at most the share `κ`. Then `ν(G_1 ∩ … ∩ G_n) = Π_i ν(G_i | G_1 ∩ … ∩ G_{i−1})`. The `i`-th measure is `ν` restricted to some `Ω_s`: the walls of the first `i−1` members are at `κ ≥ 4/5`, all others at 1. By Theorem A the average of member `i` is at most the share `m_k` of its bound, where `m_k` is the number in the table of Theorem A **for its kind**; its constant `c_k` is that of its kind in Review 140. So if it has more than the share `κ`, it is away from its average by at least `κ − m_k` of its bound, and (1) with `t = (κ − m_k)·bound·√(β/c_k)` bounds the probability. (With 1/15 and 1/20 for all kinds the numbers would be up to 1.8 times larger.) The table of Theorem B collects the worst kind: `c3` for links, `f2` for squares; `e_□` is the sum over the 810 members of a block, multiplied by 1.001 for `−log(1−e) ≤ 1.001e`.
2 follows, because `𝒵(κΩ)/𝒵(Ω) = ν(κΩ)`. ∎

## 5. Proof of Theorem B, 3

**The curvature near one member.** Review 140, sections 3 and 4, proves more than it states. Before one member is singled out, its inequality reads, for all `w ∈ Z` at once,

    T[w,w] ≥ Σ_W ⟨ã,(G−D)ã⟩_W + Σ_{corners} F_p(ξ̂)² + f_i‖w_int‖² + f_c‖w_cr‖²,                       (2)

the first sum over all windows (pairs of neighbouring blocks), every term nonnegative. Let `N(p)` be: all windows that contain a block touched by the member `p`; the corner square `p` itself, if it is one; the internal links of the blocks that `p` touches and the crossing links between these blocks. Let `T_p[w]` be the part of the right side of (2) that belongs to `N(p)`.
Sections 5 and 6 of Review 140 estimate `n·w_ℓ` and `n·Φ_p(w)` with these terms only:
* a crossing link: its window, the internal links of its two blocks (generator and lift), the crossing links of its face (lift);
* an internal link: the eight windows of its block, the internal links of this block;
* a square inside a block or at one face: the windows of its block or blocks, and the same links;
* a corner: `F_p²`, the windows of its four crossing links, the internal links of its four blocks, the crossing links of its four faces.

So `|w_ℓ|² ≤ c_ℓT_ℓ[w]` and `|Φ_p(w)|² ≤ c_pT_p[w]` with **the same constants**. (`c` bounds every component `n·`, hence the length.)
If `S` is separated, no window (a pair of neighbouring blocks; the coarse side is at least four) and no link lies in two of the `N(p)`. By (2)

    Σ_{p∈S} |f_p(w)|²/c_p ≤ Σ_{p∈S} T_p[w] ≤ T[w,w],      f_p(w) = w_ℓ or Φ_p(w).                       (3)

**Many exponential moments.** For vectors `s_p ∈ R³` let `L = Σ_S s_p·f_p(z)`. By (3) `L(w)² ≤ (Σ|s_p|²c_p)·T[w,w]`. As in Review 140, (c), the second derivative of `t ↦ log E e^{tL}` is a variance under a tilted measure with the same curvature, so `E e^{L−EL} ≤ exp(Σ|s_p|²c_p/2β)`. Put `ζ_p = f_p(z) − E f_p(z)` and `σ_p² = c_p/β`. For `0 < λ_p < σ_p^{−2}` average over independent Gaussian `s_p` with variance `λ_p`:

    E Π_S e^{λ_p|ζ_p|²/2} ≤ Π_S (1 − λ_pσ_p²)^{−3/2},

and by Chebyshev with `λ_pσ_p² = 1 − 3/t_p²`: `P(|ζ_p| ≥ t_pσ_p for all p ∈ S) ≤ Π_S (t_p²/3)^{3/2}e^{3/2−t_p²/2}`. With `t_p` as in section 4 this is the product of the same numbers `e`. Under `ν` restricted to `Ω_s` nothing changes. ∎

*Use.* An arbitrary set of members contains a separated one with a fixed share of its members. So for every set the probability that all its members are bad falls exponentially with their number, with a much smaller rate.

## 6. Groups and coordinates

For a block `B` let `Z_B` be the space of its internal velocities that satisfy the block condition. For a face `f` let `X_f` be the space of velocities `x` of its 27 crossing links with `Dg_f(U)[x] = 0`. `E = ⊕_B Z_B ⊕_f X_f`.
Given `η = (η_B, x_f) ∈ E` put

    w = η_B inside the blocks,    w = x_f + τ_fc_f on the face f,    c_f = −A_f(0)⁻¹Dg_f(U)[w_int].     (4)

This is a linear bijection `E → Z`: the face condition determines `c_f`, because `A_f(0)` is invertible. Here `c_f = c_{f,B} + c_{f,B'}`, one part from each of the two blocks. With `1/(1−Λ) < 1.00031` and the means `m_ℓ` over the paths of the face

    |c_f| ≤ (1−Λ)⁻¹ Σ_{internal ℓ} m_ℓ|w_ℓ|,       |w_ℓ| ≤ |x_ℓ| + |c_f|.

**Floor in these coordinates.** On the 27 links of a face let `P = τ_fA_f(0)⁻¹Dg_f(U)`. Since `Dg_f(U)[τ_fy] = A_f(0)y`, `P² = P`. Since `Dg_f(U)[w_cr] = −Dg_f(U)[w_int]`, `Pw_cr = τ_fc_f` and `(1−P)w_cr = x_f`. `P` is not orthogonal, but for a projection in a Hilbert space that is neither 0 nor 1, `‖1−P‖ = ‖P‖` (Kato 1960; Szyld 2006 gives several proofs). `|Dg_f(U)[x]| ≤ (1/27)Σ|x_ℓ| ≤ ‖x‖/√27` and `‖τ_fv‖ = √27|v|`, so `‖P‖ ≤ 1/(1−Λ)` and `‖x_f‖ ≤ ‖w_cr‖/(1−Λ)`. Hence, wherever `T` has the floors `f_i, f_c`,

    T[w,w] ≥ |η|²_* := Σ_B φ_B‖η_B‖² + Σ_f φ_f‖x_f‖²,     φ_B = f_i,  φ_f = (1−Λ)²f_c.                  (5)

**Floors where links are small.** If all links are at most `1/820`, all squares are at most `4/820 = 1/205 = r`. The proof of Review 140 with `R = 1/820` in place of `1/173` gives, for `β ≥ 9⁷` and angles up to 1/360, the floors `f_i = 0.38`, `f_c = 0.023` (the losses fall at least in proportion to the size of the links; the program computes them). On this set `X ≤ 0.00127`, `α ≥ 0.9897`, the angles are at most `θ_c = 0.00786` at corners and `θ_f = 0.00767` elsewhere.

## 7. Proof of Theorem C

`V(η) = βF − log 𝒥`, as a function on `K`. `D²V = βT ≥ β|·|²_*`.

**Local pieces.** `F = Σ_pS_p(U exp a(z))`. Every piece of `V` depends on few groups:
* an internal square, `det J` of an internal link, and the determinant of a block: **one** group;
* a square at one face `f = (B,B')`, `det J` of a crossing link, `|V_f|³ det A_f(a)⁻¹`: the groups `f, B, B'`;
* a corner square: four faces and four blocks around one coarse square.

For a piece `q` let `B_q` be a symmetric bilinear form with nonnegative coefficients such that `|D²q[η,η']| ≤ B_q(|η|,|η'|)`, `|η|` the list of the lengths `|η_ℓ|`. For a square: `a'_w = w + τy'_w`, and with `y''` the mixed second variation of the lift

    |D²S_p[η,η']| ≤ (Σ_4|a'_w|)(Σ_4|a'_{w'}|) + sin θ_p Σ_{crossing ℓ∈p}|y''_{f(ℓ)}|,     |y''_f| ≤ α⁻¹E_P(Σ_P|a'_w|)(Σ_P|a'_{w'}|),
    |y'_f| ≤ (X/α)Σ n_ℓ|w_ℓ|.

The first: derivatives of a product of exponentials are at most the products of the sums of the lengths, and the velocity `τy''` is paired with the imaginary part of the square. The second: differentiate `g_f(U exp a(z)) = 0` twice. For the density of a face, with `r₀ ≤ |V_f|` the bound of Review 140,

    |D² log(|V_f|³ det A_f⁻¹)| ≤ 3[α⁻¹(1+α⁻¹) + (1+α⁻¹)/r₀] E_P(Σ_P|a'_w|)(Σ_P|a'_{w'}|) + 3[α⁻² + r₀⁻²] (E_PΣ_P|a'_w|)(E_PΣ_P|a'_{w'}|).

This is a bilinear form with nonnegative coefficients. Its quadratic form is at most `{3[α⁻¹(1+α⁻¹) + α⁻²] + 3[(1+α⁻¹)/r₀ + r₀⁻²]} E_P(Σ_P|a'_w|)²`, and only this is used below, after the step with `cosh` and `sinh`. Also `|D² log det J(a_ℓ)| ≤ |a'||a'| + X|y''|`.

**Weights.** Put a block at its point of the coarse lattice and a face at the middle between its blocks; distances are sums of the coordinate distances, in blocks. Let `φ` be a function on the groups that changes by at most `μ = 1/100` times the distance. `e^φη` multiplies every group by its number; this stays in `E`. For a piece `q` let `φ_q` be the middle of the range of `φ` on its groups, `σ_q` half of this range: `σ_q = 0` for one group, `≤ μ/2` for a face, `≤ μ` for a corner. With `ψ = φ − φ_q`, `u = (cosh ψ)η`, `v = (sinh ψ)η`

    D²q[e^φη, e^{−φ}η] = D²q[e^ψη, e^{−ψ}η] = D²q[u,u] − D²q[v,v],

so it differs from `D²q[η,η]` by at most `{2(cosh σ_q−1) + (cosh σ_q−1)² + sinh²σ_q}B_q(|η|,|η|) = 2 sinh²σ_q · B_q(|η|,|η|)`. Sum over all pieces:

    D²V[e^φη, e^{−φ}η] ≥ β|η|²_* − β·Q(|η|),
    Q = 2sinh²(μ) Σ_{corners}B_p + 2sinh²(μ/2)(Σ_{squares at faces}B_p + β⁻¹Σ(densities of faces and crossing links)).

`Q` is a quadratic form with nonnegative coefficients, invariant under translations of the coarse lattice. So its norm relative to `|·|²_*` is at most `λ` if `Qv ≤ λv` for one positive vector `v` on the 324 links of a block, continued periodically. The program finds `λ = 0.4833 < 1/2`. So

    D²V[e^φη, e^{−φ}η] ≥ (β/2)|η|²_*.                                                                  (6)

**Two copies.** Use on `E` the inner product of `|·|_*`; `∇` is the gradient for it, `|∇f|² = Σ|∂_gf|²/φ_g`. `P_K` is the nearest point projection; as `K` and the inner product are products, `P_K` acts group by group, and in each group it does not increase distances. For small `|s|` the function `V − sg` is convex on `K`. Let

    Y_{n+1} = P_K(Y_n − h∇V(Y_n) + √(2h)ξ_n),      Y'_{n+1} = P_K(Y'_n − h∇V(Y'_n) + hs∇g(Y'_n) + √(2h)ξ_n),

with the same standard Gaussian vectors `ξ_n` and `Y_0 = Y'_0 = 0`. By Bubeck, Eldan and Lehec (Discrete Comput. Geom. 59 (2018), Theorem 1), for potentials that are convex and have Lipschitz derivatives on a convex body, the laws converge in total variation to `ν_K` and to `ν_s ∝ e^{sg}ν_K` for a suitable `h → 0`, `n → ∞`. Their hypotheses: `K` is convex, contains 0 and a ball (they take radius 1, so rescale) and is bounded; the chain starts at 0; the gradient is bounded and Lipschitz. The step and the number of steps depend only on upper bounds of these constants and on the dimension. For `|s| ≤ s₀` both potentials have common bounds, so the same step and number of steps serve both.
Let `δ_n = Y'_n − Y_n` and `η_n = e^φδ_n`. Since `P_K` contracts in every group,

    |η_{n+1}|_* ≤ |e^φ(δ_n − h(∇V(Y'_n) − ∇V(Y_n)))|_* + h|s|γ,     γ = sup_K|e^φ∇g|_*.

`∇V(Y') − ∇V(Y)` is the mean of `∇²V` over the segment, which lies in `K`, applied to `δ_n`. By (6) with `⟨e^φ∇²Vδ, e^φδ⟩_* = D²V[e^φη, e^{−φ}η]`, the square of the first term is at most `(1 − hβ + h²C)|η_n|²_*`, `C` independent of `h`. So `|η_n|_* ≤ |s|γ/(β/2 − hC)` for all `n`, and

    |E f(Y'_n) − E f(Y_n)| ≤ sup_K|e^{−φ}∇f|_* · |s|γ/(β/2 − hC).

`C` may depend on the volume and on `φ`; it disappears because `h → 0` comes first, for fixed `s`. Then divide by `s` and let `s → 0`: the left side becomes `|Cov_{ν_K}(f,g)|`, so it is at most `(2/β) sup|e^{−φ}∇f|_* sup|e^φ∇g|_*`. Take `φ = −μ·(distance to the groups of f)`: 0 on the groups of `f`, at most `−μd` on those of `g`. ∎

*One component of a link.* `(n·w_ℓ)²/|η|²_*` is at most `1/φ_B` inside a block and `1/φ_f + (1−Λ)⁻²Σm_ℓ²/φ_B` across, by `|w_ℓ| ≤ |x_ℓ| + |c_f|`.

## 8. Proof of Theorem D

    K = { |z_ℓ| ≤ 1/820 inside the blocks,  |c_{f,B}| ≤ 1/3200 for every face f of every block B,  |x_ℓ| ≤ 1/1700 for every crossing link }.

The first two conditions concern one block, the third one face: `K` is a product. On `K` crossing links are at most `1/1700 + 2/3200 < 1/820`. So `K` is a set as in Theorem C, and `K ⊂ Ω`.
*Constants.* With those of Review 140 on `Ω`: `|x_ℓ| ≤ (√c_ℓ + (1−Λ)⁻¹·mean of √c over the face)√T ≤ 2.75√T`, since `c_f = A_f(0)⁻¹Dg_f(U)[w_cr]`; `|c_{f,B}| ≤ (1−Λ)⁻¹(Σ_Bm_ℓ²/f_i)^{1/2}√T ≤ 1.40√T`, `f_i = 0.09`. At `β = 9¹⁰` the walls are twelve or more standard deviations away.
*Averages.* Restrict `ν` to the set where some of the conditions of `K` hold. It is convex, symmetric and contains 0, so section 3 applies with these walls added. Their boundary terms are at most `Σ_ℓ|x_ℓ(w)|q + Σ|c_{f,B}(w)|q'`, and `Σ|x_ℓ(w)| ≤ (1 + (1−Λ)⁻¹)Σ|w_ℓ|`, `Σ|c_{f,B}(w)| ≤ (1−Λ)⁻¹·8Σ|w_ℓ|`; the densities `q, q'` are far below `10⁻⁴`. The closing programs at `β = 9¹⁰` give averages below `10⁻⁴R` for links, hence small ones for `x_ℓ` and `c_{f,B}`. All terms fall with `β`, so larger `β` are covered.
*Chain.* Impose the conditions of `K` one after the other as in section 4. The sum of the probabilities (1) over the 216 + 8 + 108 conditions of one block is below `10⁻²⁷`. ∎

*Remark.* For `N ≤ 10²⁰` blocks `ν` itself gives the outside of `K` at most `10⁻⁷`, so covariances under `ν` and `ν_K` differ by at most `6·10⁻⁷·sup|f|sup|g|`. This is a statement about finite volumes, not decay for `ν`.

## 9. The programs and what was tested

| | first program | second program, without shared code |
|---|---|---|
| sections 3, 4, 8 | [joint142.py](joint/joint142.py): the first closing program of Review 141 with other walls; tail (1) | [own142.py](joint/own142.py): the second closing program of Review 141; tail from the exponential moment with the best of 63 parameters |
| sections 6, 7 | [decay142.py](joint/decay142.py): `set140.py` at 1/820; positive test vector | [owndecay142.py](joint/owndecay142.py): `own140.py` at 1/820; the whole `324 × 324` matrix, `1/2 − Q = LLᵀ` + remainder |

Both chains use the frozen outputs of Reviews 140 and 141 and test their digests. No floating point. [test_joint.py](joint/test_joint.py) compares the outputs with the stored ones and the two chains with each other: 31 averages, probabilities and densities within five per cent, the loss of `decay142.py` with the bracket proved by `owndecay142.py`, the gradients and `1/(1−Λ)` exactly. It tries 29 damaged copies, among them four of the reader: 20 are refused, nine change a number that is compared.

| Number | first | second |
|---|---|---|
| largest averages, walls at 4/5: link `c3`, square `k2` | 0.0649, 0.0470 | 0.0653, 0.0473 |
| one link beyond 4/5; one square; one block | 1.01·10⁻⁶, 3.3·10⁻⁷, 6.7·10⁻⁵ | 1.03·10⁻⁶, 3.4·10⁻⁷, 6.8·10⁻⁵ |
| `λ` at the rate 1/100 | 0.4833 | between 0.4830 and 0.4834 |
| one block outside `K` | 3.4·10⁻²⁸ (limit of its resolution) | 1.4·10⁻³⁰ |

In floating point, at the flat field (exploration, not evidence; `joint/exploration/`):
* the covariance of two links falls by a factor of five or more per block: largest entries 0.27, 0.052, 0.0017, 0.00034, 0.000066 at the distances 0 to 4 along one axis;
* inequality (6): with the weight `e^{μx₁}` the largest loss at `μ = 1/100` is 0.0022, with the weight `e^{μ(x₁+x₂+x₃+x₄)}`, which is also allowed, 0.0087 (found by the reader); the bound allows 0.4833. The weighted form stays above 4.9 times the floor. At `μ = 1` it is still above the floor for the first weight, but not for the second.
* by the reader, on random curved SU(2) fields with angles 1/360: the bounds of section 7 for single pieces are never exceeded; for a corner square 0.999 of the bound is reached. Inequality (2) with the window matrix of Review 140 at the flat field: 0.132 to spare.

So the proved length of 100 blocks is too long by more than a factor of 100. It comes from the floor `f_c = 0.023` of the window certificate (the lowest eigenvalue at the flat field is 0.586) and from adding four links without signs in every corner square.

## 10. What is not checked

* The repairs of section 11 were not read again.
* Everything rests on Reviews 140 and 141, and through them on Reviews 131, 135, 137 and 139. None of these has a human or external review, and the reader did not check them again as a whole.
* The curved background enters section 7 only through absolute values. The single pieces were tested on curved fields, (2) and (6) as a whole at the flat field only.
* Both chains follow the same text. An error in `2 sinh²`, in the multiplicities 54 and 108 or in the factor `β/2` would be in both; the reader derived these separately.

## 11. The second reading

| Finding | Repair |
|---|---|
| Section 4 used 1/15 and 1/20 for all kinds; this does not give the table of Theorem B. The programs use the kinds | averages by kind in Theorem A, used in section 4 |
| Not stated: between `9⁷` and `9¹⁰` nothing says that `K` carries mass | stated |
| The test did not compare the loss `λ` of the two programs; none of 22 damages by the reader was noticed by its criterion | bracket 0.4830 to 0.4834 proved by the second program and compared; averages, probabilities and densities compared too; the reader's four examples are in the test |
| `own142.py` did not test the densities at the walls of `Ω` at `9¹⁰` | tested |
| "The losses are quadratic": false | corrected; no number changes |
| `10⁻⁶` in the remark of section 8 | `10⁻⁷` |
| (6) was tested with a favourable weight only | both weights given |
| "About five per block": the second step is 30 | "five or more" |
| Coupling: common constants, rescaling, order of the limits | said; the hypotheses of the cited theorem were looked up |
| The bound for the density of a face held for quadratic forms only, not for bilinear ones | bilinear bound given, compared at the end |
| Title; distance between groups; typed value of `1/(1−Λ)` | changed; stated; compared in the test |
