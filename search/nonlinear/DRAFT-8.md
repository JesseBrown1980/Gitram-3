# Draft 8: the background exists over every coarse field with angles up to 1/2500, and the full measure of Review 144 is close to a mixture of the cut-off measures (1 January 2027)

**Status: written proof, read by a second AI agent of the same kind, repaired.** Written by an AI. The reader derived every section again, built its own programs and its own true backgrounds ([report](reader_20270101e/REPORT.md)): *existence and the angles 1/680, 1/3000, 1/20000 are correct after one repair of the proof; Theorems G' and H are correct as stated*. The repair (section 10, first row) changed five numbers of the first row of the table. All repairs are carried out; they were not read again. Two chains of whole-number programs (`background/`) agree. **No human review, no external review.**
It continues Reviews [137, 140 to 144](https://github.com/JesseBrown1980/yang-mills-4-dimensional-continum-proof) (Drafts 6 and 7 are Reviews 143 and 144); notation as there. Reviews 131 to 143 **assume** that a constrained stationary background exists. Here this is proved for nearly flat coarse fields.

## 1. Statements

SU(2), four dimensions, blocks of `3⁴` sites, a torus with at least three blocks in every direction, `S(W) = Σ_p (1 − cos|W_p|)`. `C` is a coarse field (one link per face). `V_f(W)` is the mean over the paths of the face, `V̂ = V/|V|`. A *background over `C`* is a field `U` with `V̂_f(U) = C_f` for all faces that is stationary for `S` among the fields with these averages. "Angle of a square" is `|log|`, as before.

**Theorem G (existence).** Let all squares of `C` have angles at most `δ ≤ 1/2500`. Then there is a background `U` over `C`, and all its squares have angles at most **3.66 δ**. In detail, as multiples of `δ` (upper bounds; the first row holds for every smaller `δ` too):

| `δ` at most | squares inside blocks | across one face | at corners | links inside | between blocks | so the angles of `U` are at most |
|---|---|---|---|---|---|---|
| 1/2500 | 1.01 | 1.67 | 3.66 | 0.87 | 3.27 | 1/680 |
| 1/10000 | 0.63 | 1.13 | 2.98 | 0.60 | 2.43 | 1/3000 |
| 1/60000 | 0.58 | 1.06 | 2.89 | 0.56 | 2.32 | 1/20000 |
| 1/64000 | 0.58 | 1.06 | 2.89 | 0.56 | 2.32 | 1/22000 |

(Links in the gauge of section 2, where `C` is the comparison field.)

**So the assumption "a background exists" is now a theorem** in these cases:

| Needed by | angles of `U` | enough: coarse angles |
|---|---|---|
| Reviews 137, 140, 142 (decay) | 1/43, 1/360, 1/360 | 1/2500 |
| Reviews 141, 142 | 1/3000 | 1/10000 |
| Review 143, Theorem E | 1/20000 | 1/60000 |
| Review 143, last sentence of Theorem E (the set `K`) | 1/22000 | 1/64000 |

Two limits of this table. Reviews 137 to 142 also ask for even coarse sides, at least four; Theorem G does not need this. And those reviews speak of **every** background with small angles; Theorem G gives one over every coarse field up to the stated angle, which may be a smaller class.

**Theorem G' (uniqueness, minimum).** Let the coarse sides be even and at least four.
(a) `δ ≤ 1/2500`: in the set `Ω` of Review 140 around `U` there is no other background over `C`.
(b) `δ ≤ 1/60000`: up to gauge transformations equal to 1 at the block centres, `U` is the only background over `C` with angles up to 1/1300, and it has the smallest action of all fields with averages `C` and angles up to 1/1300.
(c) `δ ≤ 3·10⁻⁹`: `U` has the smallest action of **all** fields with averages `C`, and every field that attains it is a gauge transform of `U`.

**Theorem H (the two kinds of measure meet).** Let `β`, `η`, `C`, `q` be as in Theorem F of Review 144 (`β ≥ 9¹⁹`, `δ ≤ 3·10⁻⁹`), coarse sides even and at least four. For `v = (v_f)` with `|v_f| ≤ η` let `C^v_f = e^{v_f}C_f`, `U^v` the background over `C^v`, and `𝒵_Ω(C^v)` the integral of `e^{−βS}` over the fields with averages exactly `C^v` in the set `Ω` of Review 140 around `U^v`, modulo gauge. Then

    M ≤ 𝒵(all fields) ≤ (1+q)^N M,       M = ∫ Π_f κ(e^{v_f}) dv_f  𝒵_Ω(C^v)     (dv Haar measure).

So on `N` blocks the full measure of Theorem F differs in total variation by at most `(1+q)^N − 1` from a mixture of the measures `ν` of Reviews 140 to 142, over coarse fields that differ from `C` by at most `η`. This closes the gap that Review 144 names ("nothing connects this theorem with the cut-off measures"), as long as `qN` is small. The bound `(1+q)^N − 1` is **not** uniform in the volume: it says nothing once `N` is of the order `1/q`, which is more than `e^{4·10¹⁰}`. Uniform in the volume is only the free energy per block: `M` and `𝒵(all fields)` differ there by at most `q`.

**What this is not.**
* Coarse fields with a square above 1/2500 are not treated. For rough coarse fields a background need not exist, or not be unique.
* (c) needs a far flatter `C` than (b). For `C` between `3·10⁻⁹` and `1/60000` it is not excluded that some field with a strongly bent square has the same averages and less action.
* Theorem H holds only for `β ≥ 9¹⁹`. The decay of Review 142 holds on a smaller product set, for one fixed coarse field; for the mixture and for the whole of `ν` no decay is claimed here.
* One step, Wilson action. `YM4-27S` (a floor at the angle 1/30), `YM4-27` and the continuum stay OPEN.

## 2. Coordinates

The *comparison field* of Review 144 has 1 on every link inside a block and `C_f` on the 27 links of a face. Its averages are exactly `C`, its squares inside blocks and along faces are flat, and each of the nine corner squares that belong to one coarse square `P` is equal to the coarse square `C_P = e^{F_P}`, `|F_P| ≤ δ`.
Fields near it are `W_ℓ = e^{b_ℓ}` inside the blocks and `W_ℓ = e^{x_ℓ+s_f}C_f` between them. `𝒵₀` is the linear space of all `(b, x)` such that the flat divergence of `b` vanishes inside each block and `Σ_{27}x_ℓ = 0` on each face. The shift `s_f(b,x)` is determined by `V̂_f(W) = C_f`. By Review 144, section 2, `𝒵₀` and the gauge transformations equal to 1 at the centres are coordinates of the fields with averages `C` near the comparison field. **So `W` is a background exactly if `(b,x)` is a stationary point of `S̃(b,x) = S(W)` on `𝒵₀`.**

*Covariant curl.* For a square with lowest corner `y` and axes `a < c` let `b₁, b₂, b₃, b₄` be the variables of the links `(y,a), (y+e_a,c), (y+e_c,a), (y,c)`, and

    D b = b₁ + Ad(C₁)b₂ − Ad(C₄)b₃ − b₄,

`C₁`, `C₄` the coarse links on the first and the fourth link (1 inside a block). Then `W_p = e^{b₁}·Ad(C₁)(e^{b₂})·e^{F}·Ad(C₄)(e^{−b₃})·e^{−b₄}`, with `F = F_P` at corners and 0 else. By Lemma 2 of Review 143,

    |log W_p − Db − F| ≤ (11/10)[Σ_{i<j}|b_i||b_j| + |F|Σ|b_i|]   (+ 4 max|s| at corners, if `D` is applied to (b,x)).        (1)

On a face square the two shifts cancel exactly.
`D` reads every square from its lowest corner. This choice is arbitrary but it is **not** invariant under reflections: read from another corner, a link is carried around the other side of the square, past the defect, and the value changes by up to `2|F||b|`. Section 5 has to take this into account.
`ℋ(c,b) = Σ_p ⟨Dc, Db⟩` is positive definite on `𝒵₀`, by Lemma 1 of Review 143.

## 3. The flat response, once and for all

For each of the 9 kinds of squares and 8 kinds of links let `e` be the curl of this square, or the value of this link. Review 141 found whole numbers `w` on the links of a box of blocks and `λ` on faces with

    curlᵀcurl w = e − d(flow) + Gᵀλ + rest,                                                              (2)

`G` the mean conditions, the flow inside the blocks. Apply (2) to a scalar field `β` without divergence inside the blocks and with sum 0 on every face. Flow and `G` drop out (the second by the identity of Review 143, section 2), so

    e(β) = Σ_p (curl w)_p (curl β)_p − Σ rest·β.                                                          (3)

Only whole numbers `w, λ` enter, and the remainder is computed exactly. Everything is done on `Z⁴`, with the torus lifted to its cover; a finite `w` summed over the periods is an allowed test field on the torus. So **one finite box serves all volumes**.

*The source cancels.* The nine corner squares of one coarse square carry the same `F_P`. So a source `|F_P| ≤ δ` contributes at most `δΣ_P|Σ_{9}curl w|`, not `δΣ_p|curl w|`. For the worst square this is 2.90 instead of 3.42, and 2.83 for the square together with its own defect.

*Frames.* The lemma on frames of Review 141, section 4, on the coarse lattice: there are unit vectors `n_B`, one for each block of the cover, `n` at the block of the observed square, with `|Ad(C_f)n_{B'} − n_B| ≤ (1005/1000)Σ|d_j|δ`, `d_j` the distances of the block across the direction of the face. For neighbours on an axis there is no error.

## 4. The fixed point

Write the derivative of `S̃` in a direction `c ∈ 𝒵₀` as

    dS̃(b)[c] = Σ_p ⟨Dc, Db + F⟩ + N_b(c).                                                               (4)

For `b` in a set `K` let `𝒯(b) = b̂ ∈ 𝒵₀` be the solution of the linear problem `ℋ(c,b̂) = −Σ_p⟨Dc,F⟩ − N_b(c)` for all `c ∈ 𝒵₀`. A fixed point of `𝒯` is a stationary point. Let

    K = { |Db| ≤ ρ_κ on squares of kind κ,  |Db+F| ≤ φ_κ at corners,  |b_ℓ| ≤ σ_k on links of kind k }

(20 numbers). `K` is convex and compact. Section 5 shows `𝒯(K) ⊂ K`. `𝒯` is continuous, so Brouwer's theorem gives the fixed point. ∎

*`K` is not empty:* the solution with `N = 0` lies in it, by the same estimates.

## 5. The estimates

Let `θ_κ` bound `|log W_p|` for `b ∈ K`, from (1); `b̄_k` the links including the shifts, `s = max|s_f|`.
**The shift.** From `Im E_P[Π e^{b}] = 0` and Lemma 2: `s ≤ E_P[(11/10)Σ_{i<j}|b_i||b_j| + K_P³/6]`, `K_P = Σ_P|b|`; the linear part is `s_f` itself, since the mean over the internal links vanishes. Along `c`: `|s_f'| ≤ (1−max K_P)⁻¹E_P[Σ_{i∈P}|c_i|K_P]`.

*Which corner.* `𝒯(K) ⊂ K` must hold for every square and every link of the lattice with the one fixed `D`. A symmetry of the blocked lattice brings a square to the place for which the witness was computed. An exchange of two axes keeps lowest corners lowest and exchanges the roles of the links 1 and 4, 2 and 3, which changes none of the sums below. A reflection does not: afterwards all squares are read from another corner, and the variable of a link sits at its other end. For each axis there are two cases, so there are **16 ways to read**, the same for all squares of the lattice. Parts 2 and 6 below depend on it, all others do not. The programs compute all 16 sums and use the largest.

Take as test field `c = n_B w_ℓ`, put into `𝒵₀` (the corrections are below `10⁻³` in sum and cost at most `30·max θ` times this: a correction of one link changes the force on it, which comes from the 6 squares around it and from the shift; the reader finds 13 for 30). Then (3) for `β = n_B·b̂` and the equation for `b̂` give

    n·(Db̂)(p₀) = −Σ_P (Σ_9 curl w) n_B·F_P − N_b(c) + (errors of the frames) + Σ rest·β,

and the same with `1 − curl w` at the defect itself for `Db̂ + F`. The parts:

1. *Source:* `GROUP·δ` or `DEFECT·δ`.
2. *Way around the square.* `dS_p = ξ·Im W_p`, `ξ` the sum of the four velocities, each carried to the base corner. The velocity of link `i` is turned by at most twice the way from the base corner to its middle; links 1, 2 are read from the left, links 3, 4 from the right, which changes nothing because `Ad(W_p)` fixes `Im W_p`. (Links counted from the reading corner.) So `|ξ − Dc|` is at most `|b₁||c₁| + (2|b₁|+|b₂|)|c₂| + (2|b₄|+|b₃|)|c₃| + |b₄||c₄|`, times `θ`. The defect is never crossed.
3. *Sine against angle:* `θ³/6` times `|curl w|`.
4. *The logarithm of the square:* (1) times `|curl w|`.
5. *The shift moves with the test field:* `Σ_f|s_f'|` times the force on a face, at most `54θ_corner + 108(b̄_cross + b̄_in)θ_face`: 54 corner squares contain one link of the face, 54 face squares two links that are moved in opposite directions.
6. *Frames:* `(1005/1000)δ` times `Σ_pΣ_i(Σ|d|)((1001/1000)θ|w_i| + |curl w||b̂_i|)`, over the links 2 and 3 that are turned by `C₁`, `C₄`, counted from the reading corner; `d` from the block of that corner to the block where the observed square is read. Here `θ`, the bound of `|log W_p|`, stands in place of `|Db̂+F|`: `Dc` is `n·curl w` plus the error of the frames, and this error is multiplied with the parts 3 and 4 too, not only with `Db̂+F`. `θ` contains the error of (1), and 1001/1000 covers sine against angle.
7. *Remainder of the witness:* `Σ|rest|σ`.

Parts 2 to 5 depend on `b ∈ K`, parts 6 and 7 on `b̂`. Let all twenty sums be at most the twenty numbers of `K` when the bounds of `K` are also used for `b̂`. Then `b̂ ∈ K`: if `m > 1` were the smallest factor with `b̂ ∈ mK`, each sum would be at most (1 to 5) + `m`·(6 and 7) `< m`·(bound).
Source, remainder and slice are linear in `δ`, if the bounds of `K` are multiples of `δ`; all other parts have at least one more factor `δ`. So each part divided by `δ` does not increase when `δ` decreases, and a solution for one `δ` serves every smaller one, with the same multiples.

*Sizes.* For the worst square at 1/2500, in units of `δ`: source 2.90, way 0.14, logarithm 0.29, shift 0.26, frames 0.02, remainder 0.02, slice 0.03. The set closes up to `δ = 1/2500`; at 1/2400 the bound used for the frames is not good enough, and in an exploration the estimates themselves stop closing between 1/2500 and 1/2000.

## 6. Uniqueness and minimum

(a) is Review 140, Theorem (a): `F` is strictly convex on `Ω`, with `z = 0` as its only stationary point; the angles of `U` are at most 1/680 < 1/360.
(b) Let `W` have averages `C` and angles at most 1/1300. Since `U` has angles at most 1/20000, Theorem E of Review 143 gives `W = U exp a(z)`, `z ∈ Ω`, up to gauge. Now use (a).
(c) The set of all fields with `V_f(W) = r_fC_f`, `r_f ≥ 0`, is compact (fields with some `V_f = 0` are in it, whatever one calls their average), so `S` has a minimum `W` on it. Suppose `W` has a bad block in the sense of Review 144. Use its Proposition with any `η` allowed there and `v_f = 0` on all faces: it gives a field `W'` that keeps `v_f = 0`, so has averages exactly `C`, and has less action. (The Proposition asks for `V_f ≠ 0`. Where `V_f(W) = 0`, at least one block of the face is bad, because two good blocks own all squares in and between them; and the construction uses the averages and coordinates of `W` only at good blocks and at faces between them.) So there is no bad block, all angles are at most 1/2800, and (b) applies. ∎

## 7. Proof of Theorem H

`C^v` has angles at most `3·10⁻⁹ + 4η ≤ 3.04·10⁻⁹`, so `U^v` exists with angles below 1/20000. By (b) it is unique up to gauge, so `Ω(U^v)` up to gauge and `𝒵_Ω(C^v)` do not depend on a choice; by uniqueness and compactness the class of `U^v` is continuous in `v`. So the set

    T = { W : V̂_f(W) = e^{v_f}C_f with |v_f| ≤ η for all f,  W ∈ gauge · Ω(U^v) }

is measurable. On `T` modulo gauge, `(v, z)` are coordinates with the density `𝒥` of Review 137, Theorem 3 (the map from `Ω` is one to one modulo gauge, Review 140). Hence `M = ∫_T e^{−βS}Π_fκ`. No conditional measure for single values of the averages is needed for fields far from `C`.
Let `𝒩` be the fields with angles at most 1/1300. If `W ∈ 𝒩` and `Πκ ≠ 0`, the averages of `W` are some `C^v`, and Theorem E of Review 143 gives `W ∈ gauge·Ω(U^v)`; so `W ∈ T`. Hence `𝒵(𝒩) ≤ M ≤ 𝒵(all fields)`, and Theorem F says `𝒵(all) ≤ (1+q)^N𝒵(𝒩)`. The two measures have the same density where both live, so their distance in total variation is `1 − M/𝒵(all) ≤ 1 − (1+q)^{−N} ≤ (1+q)^N − 1`. ∎

## 8. Programs and tests

| | chain 1 | chain 2 |
|---|---|---|
| witnesses | [witness145.c](background/witness145.c), from Review 141 | the same numbers |
| sums | [sums145.c](background/sums145.c), sums over the array | [own145.c](background/own145.c), link by link, all orders of all paths, exact elimination for the flow |
| the twenty inequalities | [close145.py](background/close145.py) | [own145.py](background/own145.py), everything as multiples of `δ` |

How a witness is found does not matter: both chains compute its remainder from the whole numbers. The sums of the two chains are **equal**, except for the remainder, where they round the flow differently. The 90 closing numbers agree to the last printed digit (0.001). All sums are given for the 16 ways to read; the 2992 rows that depend on it are equal, number by number, to those of the reader's own program. [test_background.py](background/test_background.py) makes everything from the sources and tries 34 damaged copies, four of them with the mirror images left out; all are noticed.
*What the second chain is worth:* the sums are checked independently. The estimates of section 5 are the same formulas written twice by the same author. This is how the mirror images could be missing in both; only the reader saw it. The mirror images were added to both chains after the reader's program was known.

Floating point, not evidence:
* True backgrounds over SU(2) coarse fields. [stationary.py](background/exploration/stationary.py), 3 blocks per direction: largest squares inside, across faces and at corners 0.15, 0.28 and 0.47 times the coarse angle. **The reader chose worse coarse fields** and found 0.37, 0.68 and 0.81 on the same torus, and with 5 blocks per direction 1.13 at a corner and **2.11 for a link between blocks**. The theorem allows 1.01, 1.67, 3.66 and 3.27. So for links the bound is within a factor 1.6 of the truth. None of the reader's 22 fields, at coarse angles between 1/2950 and 1/23, violates any bound, the old or the repaired one.
* [periodic.py](background/exploration/periodic.py): the response on a periodic lattice, by unrelated code: the sums of the tables to within the effect of the finite size (at most about 5 per cent, always smaller).

## 9. What a reader should try to break

1. Section 2: is every stationary point on `𝒵₀` a background, and is the corner formula with the defect in the middle right?
2. Section 3: does (3) hold on a torus with a coarse field that is not trivial around the torus?
3. Section 4: is `K` with the bound of `Db + F` allowed in Brouwer's theorem; is `𝒯` defined and continuous?
4. Section 5: parts 2, 5 and 6, and the argument with the factor `m`.
5. (c): is the Proposition of Review 144 used correctly where `V_f = 0`?
6. Theorem H: the splitting by averages, and the use of Theorem E for every `v`.

(All six were followed by the reader; the answers are in its report.)

## 10. The second reading

| Finding | Repair |
|---|---|
| **The sums were computed for one way to read the squares.** `D` reads from the lowest corner, which is not invariant under reflections; for mirror images parts 2 and 6 are larger (part 6 by up to 32 per cent). Missing in the text and in both chains. A gap in the proof of the printed numbers; no counterexample | 16 ways to read, in the text, in both C programs and in both closing programs. First row: 1.00, 1.64, **3.64**, 0.86, 3.24 became 1.01, 1.67, **3.66**, 0.87, 3.27. The last column and the other rows stay |
| Part 6 did not mention the product of the error of the frames with the second-order terms; both programs had it | stated |
| The title said "is a mixture"; the bound is not uniform in the volume | title; the limit is stated under Theorem H |
| (c) used the Proposition of Review 144 with `η = 0`, outside its hypotheses; `V_f = 0` not discussed | any allowed `η` with `v_f = 0`; reason added |
| Theorem H: what "split by the averages" means for fields far from `C`; choice of `U^v`; measurability | proof written again with the set `T` |
| "All parts except the source have one more factor `δ`" is false for the remainder and the slice | corrected; the conclusion stands |
| "0.47" was presented as the largest value | the reader's larger values |
| Table "needed by": even sides; the clause at 1/22000 of Review 143; every background against one background | stated; new row 1/64000, computed by both chains |
| `sums145.c` rounded the flow after taking differences, so its remainder was off by less than `2⁻³²` per link | rounded before |

*Were earlier reviews hit by the first finding?* Looked up by the author: no. Review 141 works in frames at the middle of the links, says that a symmetry may move the reading corner, and bounds all four corners; its constants from Review 140 allow a change of the corner; the forms that Review 142 adds up depend only on the lengths of the four links.
