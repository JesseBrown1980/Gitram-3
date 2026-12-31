# The single step away from the background: every small field, and a radius of 1/1100 (DRAFT 2)

30 December 2026, second version. **Draft, not registered. Written by an AI, read by a second AI of the same kind ([report](reader_20261230/REPORT.md)): *correct after listed repairs*, carried out here (section 8). One of them was an error: the density of Theorem 3 lacked a factor.** No human review. Sections 9 and 10 are newer than that reading. A second AI agent of the same kind read them on 31 December ([report](reader_20261231/REPORT.md)): correct after listed repairs, carried out here. It also derived the sharper estimate of section 11 on its own. No human and no external review. It replaces the statement of [DRAFT.md](DRAFT.md) (radius `1/(4·10⁹)`), whose identity it uses in better coordinates.
Notation of Reviews 128, 131 and [134](https://github.com/JesseBrown1980/yang-mills-4-dimensional-continum-proof/blob/main/docs/certificate-atlas/NOTE-YM4-ANGLE-ONE-THIRTY-SIXTH-R134-20261230.md). `δ = 1/36`, `Δ = (101/100)δ`, coarse side even and at least four. Norms of link vectors are Euclidean; `|·|_∞` is the largest link norm.
"Internal" links lie inside a block, "crossing" links between two blocks.

## 1. Statements

**The multiplier of any field.** Let `W` be a field with fine angles at most `δ`, `C_f = V_f/|V_f|`, `g_f = Im(C_f⁻¹V_f(·))` with `C_f` held fixed at its value at `W`. For `y ∈ R³` and a face `f` let `τ_W y` be the variation of the 27 crossing links of `f` with one common midpoint velocity `y` in the window frame.
Paths of other faces do not use these links. Put `A_f y = Dg_f[τ_W y]`. Step 2 of the [sharper multiplier bound](../angle_search/SHARPER-MULTIPLIER.md), which does not use stationarity, gives a unit quaternion `κ_f` with

    ⟨Y, A_f(κ_f Y κ_f⁻¹)⟩ ≥ (1−Λ)|Y|²,   Λ < 0.031425,

so `A_f` is invertible and `‖A_f⁻¹‖ ≤ 1/(1−Λ)`. (`Y` and the values of `g_f` are read at the source centre.) So `μ_f(W)` is **defined** by

    DS(W)[τ_W y] = ⟨μ_f(W), A_f y⟩   for all y.

At a constrained stationary field it is the usual multiplier.

**Theorem 1 (every small field).** Let `W` have fine angles at most `1/36`; **stationary or not**. Let `μ = (μ_f)` be any vectors with `|μ_f| ≤ μ̄ = (54δ+72δ²)/(1−7225δ²/72) = 1.6861…`. For every `a` with `Dg(W)[a] = 0` and `B*b = 0` in the block frames of `W` (the slice of Review 131),

    D²(S − μ·g)(W)[a,a] ≥ (1/8) F_W(a)² + s₁‖a_int‖² + s₂‖a_cr‖²,   s₁ = 12769/1080000 + 8/400 > 0.0318,   s₂ = 1/400.

The multipliers `μ(W)` defined above satisfy `|μ_f(W)| ≤ 1.6289`. For them the left side is the second derivative of the Wilson action along a curve that keeps all block averages and has velocity `a`, whose acceleration lies in the directions `τ_W y`.

**Theorem 2 (radius).** Let `U` be a constrained stationary background with fine angles at most `1/43`. In the coordinates `z ∈ Z` of section 3 put `Ω = {z ∈ Z : |z|_∞ ≤ 1/1100}` and let `F(z)` be the Wilson action. For all `z ∈ Ω` and all `w ∈ Z`

    D²F(z)[w,w] ≥ (1/100)‖w_int‖² + (1/1000)‖w_cr‖².

So `F` is strictly convex on the convex set `Ω`, with `z = 0` as its only stationary point there, uniformly in the volume.

**Theorem 3 (measure).** `Ω` is mapped injectively, with nonzero Jacobian, onto a set of fields with the block averages `V_f/|V_f|` of `U`, modulo gauge transformations equal to 1 at the block centres. The Haar measure with these averages fixed has a density `𝒥` there that is a product of local factors, and `D² log 𝒥(z)[w,w] ≤ 239‖w‖²` (an upper bound only; that is what log-concavity needs).
For `β ≥ 10⁶` the density of `e^{−βS}` on `Ω` is log-concave with constant at least `(3/4)β/1000` on crossing and `(9/10)β/100` on internal links. By Brascamp–Lieb the covariance on `Ω` is at most `(4000/3β)` and `(1000/9β)` on them.

**What this is not.** It is not shown that every field of some given size lies in the image of `Ω`. Fields outside are not treated, so there is no statement about the full measure, about a second step, or about the continuum. `YM4-27S` (angle 1/30) and `YM4-27` stay OPEN. For `Ω` to hold eight typical fluctuations `β` has to be of order `10¹¹` with the proved covariance, or of order `10⁸` with the measured lowest curvature 0.58. With DRAFT.md the same rule gives about `4·10²⁴`. The target coupling `9⁷ ≈ 4.8·10⁶` is not reached.

## 2. Proof of Theorem 1

Review 131, sections 3 to 5, proves its inequality (1) from: angles at most `δ`; the mean condition `Dg[a] = 0`; the block condition; `C_f` the direction of the path mean; and `|μ_f| ≤ μ̄ = (54δ+72δ²)/(1−7225δ²/72)`. Stationarity enters there only through the bound of `μ_f`, and in section 2 (change of slice), which is not used here. The reader went through every input and lists them.
With the definition above, take `Y = μ_f/|μ_f|` and `y = κ_f Y κ_f⁻¹`: `(1−Λ)|μ_f| ≤ DS(W)[τ_W y] ≤ 54δ + 99δΔ + 24δΔ²`, step 3 of the sharper bound, again without stationarity. So `|μ_f(W)| ≤ 1.6289 < μ̄`. The integer certificate of Review 134 (reference share `1/8`, charge `m = 12769/1080000`, `1/400` to spare on every window link) covers every vector `μ_f` of length at most `μ̄`.
An internal link lies in eight windows, a crossing link in one. ∎

The last sentence of the theorem: along a curve `c` with velocity `a` and acceleration `ν`, `(S∘c)'' = D²S[a,a] + DS[ν]` and `0 = (g∘c)'' = D²g[a,a] + Dg[ν]`; for `ν = τ_W y`, `DS[ν] = μ·Dg[ν] = −μ·D²g[a,a]`.

## 3. Coordinates and the identity

At `U` let `Z = {a : B*T_U a_int = 0, Dg(U)[a] = 0}`, `T_U` the block frames, and `τ = τ_U`. Put `a(z) = z + τy(z)` and `W = U exp a(z)`, with `y(z)` the solution of `g(U exp(z+τy)) = 0`. Internal components of `a(z)` are those of `z`.
Let `J(a) = (1−e^{−ad a})/ad a`, link by link: `U exp a` moves with right velocity `J(a)a'`. Define `μ(W)` in this section by `D(S∘exp_U)(a)[τy] = ⟨μ, A(a)y⟩`, `A(a)y = D(g∘exp_U)(a)[τy]`, that is, with the directions `J(a)τ_U y` in place of `τ_W y`. This is another multiplier than that of section 1; Theorem 1 covers it by step 2 of section 4. For `a' = w + τy'`, `ξ = J(a)a'`, `𝓛 = S − μ(W)·g` with `μ(W)` held fixed,

    D²F(z)[w,w] = D²𝓛(W)[ξ,ξ] + D𝓛(W)[R],   R = (∂J(a)[a'])a'.                                   (1)

*Proof.* The acceleration is `ξ' = J(a)τy'' + R`, and `D𝓛(W)` vanishes on `J(a)τy''` by the choice of `μ`. ∎ In the series of `J` the first-order term of `R` is `−½[a',a'] = 0`, so `|R_ℓ| ≤ (7/10)|a_ℓ||a'_ℓ|²`.

## 4. Estimates, `X = sup|a|_∞ ≤ 1/1000`

Mixed `k`-th derivatives of a product of exponentials are at most the product of the sums over its letters. `m_ℓ`, `n_ℓ` are the means over the paths `P` of all faces of `1[ℓ∈P]` and `|P|·1[ℓ∈P]`; `E|P| = 635/81`. `α = 1 − Λ − (635/81)X`.

1. *Lift.* `|A(a)−A(0)| ≤ E|P|·X`, so `⟨Y, A(a)κYκ⁻¹⟩ ≥ α|Y|²` with the `κ_f` of `U`, and `‖A(a)⁻¹‖ ≤ 1/α`. For the same reason `Y ↦ g_f(U exp(z+τκYκ⁻¹))` is strongly monotone, so the solution `y(z)` is unique. Along `tz`, `|ẏ| ≤ α⁻¹E|P|²·X|z|_∞`, `E|P|² < 65.7`. So `|z|_∞ ≤ 1/1100` keeps `X ≤ 1/1000`, and the angles of `W` are at most `1/43 + 4X ≤ 1/36`. Also `|y'_f| ≤ α⁻¹X Σ_ℓ n^f_ℓ|w_ℓ|`.
2. *Multiplier.* 54 squares contain one crossing link of the face: change at most `4X` each. 54 contain two, `A` and `C`: `DS_p[τy] = Φ·D` with `Φ` the loop and `D` the difference of the two velocities at one corner, `|D(0)| ≤ (d_A+d_C+2min(d_B,d_B'))Δ`; the change is at most `4X|D(0)| + δ·4X`.
   Since `Σ(d_A+d_C) = Σ(d_B+d_B') = 99`, the sum is `D₁X`, `D₁ = 4(198Δ+54δ)`. Hence `|μ(W)| ≤ (54δ+99δΔ+24δΔ²+D₁X)/α < 1.6716 < μ̄`, and `|μ(W)−μ(U)| ≤ M₁X`, `M₁ = (216+D₁+1.6289·E|P|)/α < 268`.
   So **the certificate of Review 134 applies at `W` as it stands**, and no larger allowance for the multiplier is needed.
3. *Gradient.* `D𝓛(U) = 0`. Each of the six squares of a link changes by at most `4X`, so in the coordinate `a_ℓ` the gradient of `𝓛` at `W` is at most `G_ℓX`, `G_ℓ = 24 + 1.6289 n_ℓ + M₁m_ℓ`; in the velocity, `γ_ℓ = G_ℓX(1+X²)`.
4. *Back to the slice of `W`.* `ξ` satisfies the mean condition at `W` but not the block condition. Let `ξ̂ = ξ + D_Wω` satisfy it, `ω = 0` at the centres. With `K = (B*B)⁻¹B*`, `ω = −K(T_Wξ − T_Uw) − K(G_W − B)ω`.
   The frame of a link is the normalised sum of `Q_xW` and `Q_y`, so `|T_Wξ − T_Uw|_e ≤ C_eX|w_e|`, `C_e = 2((250/249)(2j−1)+1)/√3.998 + 1`, `j` the shell of the far end; and `|G_W − B|_e ≤ (250/249)δ(j−1)/2` on each end (Reading of 28 December, section 2).
   Entry by entry `|ω| ≤ XΩ|w|` with one explicit nonnegative `80 × 216` matrix, `‖Ω‖ < 24.3`.
5. *Cost of the change.* `D_Wω` generates a symmetry of `𝓛` for every field. Differentiating `D𝓛[D_Wω] = 0` in a direction `b` gives `D²𝓛(W)[b,D_Wω] = ½D𝓛(W)[[b, Ad(W⁻¹)ω_x + ω_y]]`. So

       |D²𝓛[ξ,ξ] − D²𝓛[ξ̂,ξ̂]| ≤ Σ_ℓ γ_ℓ(2|ξ_ℓ|σ_ℓ + 3σ_ℓ²),   σ_ℓ = |ω_x| + |ω_y|.

   **Both factors are of order `X`, so this loss is of order `X²`.** This is why the radius is no longer tiny.
6. *Sum.* Theorem 1 at `W` for `ξ̂`, without its `F²`, and `|ξ̂_ℓ|² ≥ |ξ_ℓ|² − 2|ξ_ℓ|σ_ℓ`; this last loss is of first order in `X`, and it is small because it carries the factor `s₁` or `s₂`. The losses on internal links form a nonnegative symmetric `216 × 216` matrix per block, with norm below `0.0133` against `s₁ > 0.0318`. Crossing links are joined to the blocks by Cauchy–Schwarz. The remaining `2 × 2` form is positive after subtracting the right side of Theorem 2. ∎

Every number is computed from the lattice by [check_radius.py](check_radius.py) in exact fractions, 17 seconds; [test_radius.py](test_radius.py) replays it. Norms of nonnegative matrices are bounded with a positive test vector.

## 5. Proof of Theorem 3

*Injective.* If `U exp ã` is the gauge transform of `U exp a` by `h`, then `|h_y − 1| ≤ |h_x − 1| + 2X` along a path from the centre, so `h = e^η`, `|η| ≤ 8.1X`. Along `e^{sη}` the coordinate moves by `J⁻¹D_Wη`, and `B*T_U(ã − a) = 0`. The mean over `s` of the operator differs from `B*B` by the frame error above plus at most `18X` per link; the contraction, computed for the sum of the two errors, is below `0.350`, so `η = 0`.

*Density.* `𝒥 = Π_ℓ det J(a_ℓ) · Π_blocks det(B*T_U J(a)⁻¹D_W) · Π_f |V_f|³ det A_f(a)⁻¹`: Haar measure, gauge orbit, and the averages. The averages are `V_f/|V_f|`; on the fibre `V_f = |V_f|C_f`, so their variation is `Dg_f/|V_f|`, which gives `|V_f|³`. Each factor sees one link, one block or two blocks. `−log det J` is convex in `a`. For the determinants `|D² log det M| ≤ ‖M⁻¹M'‖²_HS + |tr M⁻¹M''|`; inside a block `a' = w` and `a'' = 0`. For `r = |V_f| = ⟨C_f,V_f⟩ ≥ 1 − 2e`, `D² log r ≤ r''/r` and `|r''| ≤ (1+1/α)E(Σ_P|a'|)²`. The bounds are `95` for the blocks, `87` for `det A_f`, `57` for `|V_f|³` and `1` for the links, together below `239`. (Measured, the two terms of a face nearly cancel.) ∎

## 6. What was tested

Floating point, not evidence ([lab](lab)). Side-6 torus, that is coarse side **two**, where the algebra is the same but the theorem is not claimed. Two constrained stationary backgrounds with largest angle 1/43.1, residual below `10⁻¹¹`.

| Item | Outcome |
|---|---|
| Identity (1) against a numerical second derivative of `F` | equal to 9 digits at eight points |
| Largest quotients found against the bounds, with fields pushed by the reader | gradient 0.94, change of the multiplier 0.82, `ω` 0.34, change of slice (step 5) 0.09, `R` 0.95 |
| Density, full Jacobian in dimensions 2 and 3 (reader) | agrees to all printed digits |
| Theorem 1 at fields that are not stationary, angle 1/36, pushed (reader) | lowest eigenvalue after subtracting `F²/8`: 0.400; smallest quotient against the right side 41.8 |
| Theorem 2 at `\|z\|_∞ = 1/1100`, pushed (reader) | smallest quotient against the right side 177 |
| Lowest eigenvalue of `D²F` at the background | 0.582 and 0.582 |
| The same at `\|z\|_∞ = 1/1000`, worst direction found | 0.580 and 0.579 |
| at `1/100` | 0.561 and 0.551 |
| at `1/20` (first field) | 0.471 |

So the proved floor and radius are far from the measured ones: by a factor of more than 100 in the floor, and by more than 50 in the radius at the points tried.
The gradient bound on crossing links and the bound for the change of the multiplier are nearly sharp, so little can be gained there.

## 7. What limits the radius now

| Limit | Allows |
|---|---|
| multiplier allowance `1.6861` | `X` to about 1/750 |
| losses on internal links against `s₁` | `X` to about 1/700 |

The searches with a larger allowance pass the integer check at 1/36 with 5 and 10 per cent (reference share 1/10), 20 per cent (1/20) and 25 per cent (1/50), one program each ([RESULTS](../angle_search/RESULTS.md)). Tables made for a large surplus come next (section 9). They raise the floor much. The radius rises by 2.7 at the settings of sections 9 and 10, and by 3.5 with section 11. There the angle test `1/bg + 4X ≤ δ` is the limit. A clearly larger radius needs a better estimate of the change of slice.

## 8. The second reading, 30 December 2026

A separate AI agent of the same kind read this draft ([report](reader_20261230/REPORT.md)); its programs are in the same folder. What it found, and what was done:

| Finding | Repair |
|---|---|
| The density of Theorem 3 lacked `Π_f \|V_f\|³`: **false as written** | factor added, 182 became 239; `β ≥ 10⁶`, 3/4, 9/10 and both covariance bounds stay |
| Injectivity: two spectral radii were added, which is not allowed | computed for the sum, 0.3494 |
| `⟨y,A_f y⟩ ≥ (1−Λ)\|y\|²` is not what the sharper bound proves | stated with `κ_f`; no number changes |
| Theorem 1 was used for a multiplier it did not cover | stated for every `\|μ_f\| ≤ μ̄`, which the certificate covers |
| `check_radius.py` accepted 16 of 23 damaged copies | expected output fixed; [test_radius.py](test_radius.py) notices all 24 of its damaged copies |
| quotients, factors and the comparison with DRAFT.md | corrected in sections 1, 4, 6 and 7 |

Not checked by it: the second-order allowances of Review 131 as a whole, the second program of Review 134, VOL14-C, D3M and Review 128 beyond reading. Its searches are on coarse side two, with one run on side four.

## 9. A second table: radius 1/410 at smaller angles (added after the reading)

The method of sections 2 to 5 does not change. The certificate, the settings and the numbers printed there do: the contraction in the injectivity proof is 0.51 to 0.52 instead of 0.350, the losses 0.21 to 0.35 instead of 0.0133. The room in the multiplier is needed here, since `|μ(W)|` exceeds `μ̄♯`. The side conditions that stand only in the text (7/10, 1+X², 1−2X², 3.998, 249/250, 8.1, 18, 11/10) were tested again at these settings by the reader, in exact fractions, and hold. Settings: `δ = 1/72`, any `|μ_f| ≤ (112/100)·μ̄♯`, `μ̄♯ = (54δ+99δΔ+24δΔ²)/(1−Λ)`, reference share 1/50, and `925/10000` to spare on every window link in place of `1/400`. The charge `m` is not used, so `s₁ = 8·925/10000`, `s₂ = 925/10000`.

**Theorem 2′.** Let `U` be a constrained stationary background with fine angles at most `1/480`. For all `z ∈ Z` with `|z|_∞ ≤ 1/410` and all `w ∈ Z`

    D²F(z)[w,w] ≥ (1/8)‖w_int‖² + (1/15)‖w_cr‖².

With the density as in Theorem 3, `D² log 𝒥 ≤ 270‖w‖²`, and for `β ≥ 10⁵` the covariance is at most `20/β` on crossing links and `(80/9)/β` on internal links.

| | Theorem 2 | Theorem 2′ |
|---|---|---|
| background angles | 1/43 | 1/480 |
| radius | 1/1100 | 1/410 |
| floor, internal and crossing | 1/100, 1/1000 | 1/8, 1/15 |
| eight typical fluctuations fit, proved covariance | `β ≈ 1.0·10¹¹` | `β ≈ 2.2·10⁸` |
| the same with the measured lowest curvature 0.58 | `β ≈ 1.3·10⁸` | `β ≈ 1.9·10⁷` |

The target coupling `9⁷ ≈ 4.8·10⁶` is still not reached: a factor of about 45 with the proved covariance, 4 with the measured one. The rule of eight fluctuations is a yardstick, not a theorem about large fields.

**Checks.** The [table](../angle_search/passed/table_s72_room1120.txt.gz) (sha256 of the text `ebe8e150…03e1`) is accepted in integers by both programs (GitHub run 52842280109): `window133.py` through `make_window.py 72 1 10000 97` with `MU=sharp MUX=1120`, and `recon135.py` through `make_recon.py 72 1120 9250000000`. The constants: `check_radius.py T72`, replayed by `test_radius.py`.
At 1/48 the finished table leaves 0.062 without room for the multiplier; scaling it to make room breaks it. The search with the room built in is finished: section 10.

## 10. Two more tables: larger background angles with almost the same radius (31 December 2026)

The method of sections 2 to 5 does not change. The certificate, the settings and the numbers printed there do: the contraction in the injectivity proof is 0.51 to 0.52 instead of 0.350, the losses 0.21 to 0.35 instead of 0.0133. The room in the multiplier is needed here, since `|μ(W)|` exceeds `μ̄♯`. The side conditions that stand only in the text (7/10, 1+X², 1−2X², 3.998, 249/250, 8.1, 18, 11/10) were tested again at these settings by the reader, in exact fractions, and hold. Theorem 1 holds at these angles with reference share `1/50`, `s₁ = 8s`, `s₂ = s`, for every `|μ_f| ≤ (110/100)·μ̄♯`. For `β ≥ 10⁵` the covariance of the measure restricted to `Ω` is at most `(160/3)/β` and `(200/9)/β` for T48, `(80/3)/β` and `(100/9)/β` for T60, on crossing and internal links. Reference share 1/50, room `|μ_f| ≤ (110/100)·μ̄♯`, the charge `m` is not used.

| Setting | Table angle δ | Surplus on every window link | Background angles | Radius on every link | Floor, internal and crossing | `D² log 𝒥 ≤` | `β` with `8√(c/β)` = radius, `c/β` the proved covariance of one component on a crossing link | the same with `c = 1/0.58`, the measured lowest curvature |
|---|---|---|---|---|---|---|---|---|
| R134 (Theorem 2) | 1/36 | 1/400 and the charge | 1/43 | 1/1100 | 1/100, 1/1000 | 239 | `1.0·10¹¹` | `1.3·10⁸` |
| **T48** | 1/48 | 588/10000 | **1/93** | **1/480** | 1/20, 1/40 | 270 | `7.9·10⁸` | `2.5·10⁷` |
| **T60** | 1/60 | 813/10000 | **1/180** | **1/435** | 1/10, 1/20 | 270 | `3.2·10⁸` | `2.1·10⁷` |
| T72 (Theorem 2′) | 1/72 | 925/10000 | 1/480 | 1/410 | 1/8, 1/15 | 270 | `2.2·10⁸` | `1.9·10⁷` |

**Checks.** Run 52844060546 on GitHub; both programs accept each table in integers. They share no code, but both take the second-order allowances and `μ̄♯` from the same text: `make_window.py` with `MU=sharp MUX=1100` and `make_recon.py`.

| Table | sha256 of the text | Surplus written in the table and confirmed by both programs |
|---|---|---|
| [`table_s48_room1100`](../angle_search/passed/table_s48_room1100.txt.gz) | `3a82fe48f083ea3dd84fc572bcd88debf9e68199f14fe4dee7427ff268265e67` | 5886774509/10¹¹ |
| [`table_s60_room1100`](../angle_search/passed/table_s60_room1100.txt.gz) | `1d08deca43ddcd95921dfe2f96ee425b2e67d7a2c237fb2de449042d79710a57` | 8136652953/10¹¹ |
| [`table_s60_room1100_second_start`](../angle_search/passed/table_s60_room1100_second_start.txt.gz) | `0a7361daaf0857aa10ae2c8cc6f55ba97e2b7b26eec50ed0c3e583b9fbe49176` | 8152152014/10¹¹ |

The constants: `check_radius.py T60` and `T48`, replayed by `test_radius.py`. The target coupling `9⁷` is still not reached.

**A gap in the second program, found by the reader.** `recon135.py` and its sister programs did not test that the free parameters `t` in `2|x||y| ≤ t|x|² + |y|²/t` are positive. A forged table with negative values passed the whole second program with a false surplus. The first program always refused it, and all stored tables (131, 133 to 135, 1/48, 1/60, 1/72) have positive values, so no result falls. The test is added here; the frozen programs of Reviews 131 and 133 to 135 in the main repository still lack it.

## 11. A sharper lift: larger radii from the same tables (31 December 2026)

**Origin.** The estimate was found by another AI system that the owner runs ([its note](reader_20261231/NOTE-OF-THE-OTHER-AI-sharper-lift.md)). The second reader of sections 9 and 10 derived it again on its own and found it right ([report](reader_20261231/REPORT.md), section 8). It is proved in writing by AI; no human has read it.

**Lemma.** Let `U` be a background as in Theorem 2, `X = |z|_∞`, `X_a` the cap on `|a|_∞`, `α = 1 − Λ − (635/81)X_a` and `ν₂ = E|P|² = 5321/81`. If `B(X) = X + ν₂X²/(2α) < X_a`, the constraints have exactly one solution with `|a|_∞ ≤ X_a`, it depends smoothly on `z`, and `|a(z)|_∞ ≤ B(X)`.

*Proof.* Let `h_f(a) = Im(C_f⁻¹V_f(U exp a))`. Then `h_f(0) = 0`, and `Dh_f(0)z = Dg_f(U)[z] = 0` because `Z` is defined by this. In a reduced word with `m` letters no link appears twice, and the second derivative of the product along `tz` is at most `m²X²`. So `|h_f(z)| ≤ ν₂X²/2` by Taylor's formula. Write the correction on the crossing links of the face as `τ R_f v`. The derivative of `G(v) = h_f(z + τR_f v)` satisfies `⟨u, DG(v)u⟩ ≥ α|u|²` whenever the argument stays below `X_a`: at `U` this is step 2 of the sharper multiplier bound, and the change costs at most `(635/81)|a|_∞`, since each word has one crossing letter. Nothing about the plaquettes of the trial field is used. On `|v| = X_a − X` therefore `⟨v,G(v)⟩ ≥ |v|(α|v| − ν₂X²/2) > 0`. By Brouwer's theorem `G` has a zero inside, by monotonicity only one, and `|v| ≤ ν₂X²/(2α)`. `DG` is invertible there, so the solution is smooth. Paths of a face use no crossing link of another face, so the faces are solved one by one. ∎

Section 4 used `X + ν₂X_aX/α` instead. Every other estimate uses `z` only through `|a|_∞ ≤ X_a` and the angle at `W`, so nothing else changes.

| Setting | Table | Background angles | `X_a` | **Radius on every link** | Floor, internal and crossing | `D² log 𝒥 ≤` | `β` with `8√(c/β)` = radius, proved covariance | with `c = 1/0.58` |
|---|---|---|---|---|---|---|---|---|
| L36 | 1/36 | 1/43 | 1/1000 | 1/1034 | 1/100, 1/1000 | 239 | `9.1·10¹⁰` | `1.2·10⁸` |
| L48 | 1/48 | 1/93 | 1/400 | 1/432 | 1/20, 1/40 | 270 | `6.4·10⁸` | `2.1·10⁷` |
| **W48** | 1/48 | **1/150** | 1/283 | **1/315** | 1/20, 1/40 | 290 | `3.4·10⁸` | `1.1·10⁷` |
| L60 | 1/60 | 1/180 | 1/360 | 1/392 | 1/10, 1/20 | 270 | `2.6·10⁸` | `1.7·10⁷` |
| L72 | 1/72 | 1/480 | 1/340 | 1/372 | 1/8, 1/15 | 270 | `1.8·10⁸` | `1.5·10⁷` |
| **W60** | 1/60 | **1/480** | 1/276 | **1/307** | 1/10, 1/20 | 290 | `1.6·10⁸` | `1.0·10⁷` |

The caps of W48 and W60 were found by the reader (with 1/155 for W48; 1/150 passes as well). If the radius is kept, the background may be wider instead: with `4B(X)` in place of `4X_a` in the angle test, 1/42, 1/84, 1/149 and 1/301 at the radii of Theorem 2, T48, T60 and T72. Both gains together fail the angle test.

The target coupling `9⁷ ≈ 4.8·10⁶` is still not reached: a factor of about 34 with the proved covariance, 2.2 with the measured curvature. Fields outside the set are not treated.

**Checks.** `check_radius.py L36 | L48 | L60 | L72 | W48 | W60`, replayed by `test_radius.py`, which now also compares angle, room and surplus of each setting with its table and tries eight damages of the new settings.
