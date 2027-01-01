# Second reading of Draft 8 (existence of the background), 1 January 2027

This is a reading by an AI of the same kind as the author. It is not a human review and not an external review.
"Proved" = derived by me on paper. "Checked by program" = whole-number program. "Measured" = floating point, not evidence. "Believed" = neither.

## Verdict

| Item | Verdict |
|---|---|
| **Theorem G** | **Existence and the last column (1/680, 1/3000, 1/20000): correct after a repair of the proof (finding 1).** The first row of the table, and "at most 3.64 δ" in the text of the theorem, are **not proved as printed**: after the repair they read 1.01, 1.67, **3.66**, 0.87, 3.27. Rows 2 and 3 survive unchanged. |
| **G' (a), (b)** | Correct as stated. They use only 1/680 and 1/20000. |
| **G' (c)** | Correct as stated. One sentence of the proof should be changed (finding 4). |
| **Theorem H** | Correct as stated. The splitting needs two more sentences (finding 5). The draft's title says more than the theorem (finding 3). |
| Section 2 (coordinates, formula (1)) | Correct as stated. |
| Section 3 (identity (3), cancellation, frames) | Identity, cancellation and frames correct, also for coarse fields that are not trivial around the torus. **Missing:** that one witness per kind is enough. It is not (finding 1). |
| Section 4 (Brouwer) | Correct as stated. |
| Section 5 | Each of the parts 1 to 7 is correct for a square in the position of the program. Not proved for its mirror images. Correct after repair (finding 1); two smaller repairs of the text (findings 2, 6). |
| Section 6 | Correct, see finding 4. |
| Section 7 | Correct after two added sentences (finding 5). |

I tried to break every step. Finding 1 is the only gap that touches a number.

## Findings, most serious first

**1. The estimates are computed for one position of the observed square or link only. Mirror images give larger sums. Missing in the text and in both programs.** (Sections 3, 5; `OWN`/`WAY`, `TURNW`, `TURNB` in `sums145.c` and `own145.c`.)

*What is wrong.* `D`, and with it `ℋ`, `𝒯` and `K`, is defined by reading every square from its **lowest** corner. This is not invariant under reflections.
Read from `y+e_a` instead of `y`, the link `b₃` is carried over the other side of the square, past the defect, and the two values of `Db` differ by up to `2|F||b₃|` (proved; measured: the quotient 1.000 is reached).
So a reflection of the lattice maps the problem for `C` to a problem for the reflected field with **another** `D` and another `𝒯`. One may not say "by symmetry it is enough to look at one square of each kind".
`𝒯(K) ⊂ K` must be shown for **every** square and link with the one fixed `D`. Carry such a square to the representative: the witness is carried along, but the corner from which squares are read becomes any of 16 (one sign per axis). Exchanges of axes do no harm: they exchange the roles 1↔4, 2↔3.

*What changes.* Source, sine, logarithm, shift, remainder and slice are invariant. Two parts are not:
* Part 2. The weights 1, 3, 3, 1 of the four links depend on the corner. The sum over all kinds is invariant, its distribution over the kinds is not. For `k2`: 0.126 becomes 0.135.
* Part 6. Links 2 and 3 change places with 1 and 4. `TURNW` grows by up to about 32 per cent (`s2`: 5.83 to 7.72; `f2`: 8.85 to 11.26; `c3`: 17.37 to 19.72).

Part 2 is sharp for one square (measured: quotient 1.0000), so there is no hidden room in the estimate itself that would make this harmless.

*Repair, carried out.* Take the largest of the 16 sums. `orient.c` computes them in whole numbers from the draft's own witnesses; orientation 0 gives the draft's table exactly. `orient_close.py` runs `close145.step` for all 16 and demands the bound for each:

| | inside | face | corner | links inside | between | angle |
|---|---|---|---|---|---|---|
| draft, 1/2500 | 0.997 | 1.635 | 3.634 | 0.856 | 3.238 | 1/687 |
| **repaired, 1/2500** | **1.009** | **1.667** | **3.657** | **0.869** | **3.269** | **1/683** |
| draft's table says | 1.00 | 1.64 | 3.64 | 0.86 | 3.24 | 1/680 |
| repaired, 1/10000 | 0.623 | 1.128 | 2.973 | 0.591 | 2.429 | 1/3364 |
| repaired, 1/60000 | 0.578 | 1.056 | 2.883 | 0.554 | 2.316 | 1/20817 |

So existence up to 1/2500, the angles 1/680, 1/3000, 1/20000, the table "needed by", G' and H all survive. **Five numbers of the first row and the bold 3.64 have to be changed.** Three of them move by more than one unit of the last digit.
This repair is one chain of whole-number programs (checked by program), not two. My own floating-point closing, with its own witnesses, shows the same effect (`close.py`: 3.461 to 3.479).
*For the programs:* let both C programs print the 16 orientations, and add a damaged copy with one orientation left out. None of the 29 damages and no comparison of the two chains could have shown this, because both make the same silent choice.

**2. Section 5, part 6: a term is missing in the text. It is in both programs.**
`Dc` is `n·curl w` plus the error of the frames. Parts 3 and 4 multiply `θ³/6` and (1) with `|curl w|` only. The product of the frame error with them is not mentioned.
Both programs include it: `bent = 1.001·angle`, and `angle` contains the error of the logarithm. So no number changes.
*Repair:* in part 6 write `|w_i|·(1001/1000)·θ` in place of `|w_i||Db̂+F|` (`θ` the bound of section 5, which contains the error of (1)), with the reason.

**3. The title, and a limit of Theorem H.**
* "The full measure of Review 144 **is** a mixture of the cut-off measures" is false as a sentence. Theorem H says it is close to one in total variation.
* The bound `(1+q)^N − 1` is not uniform in the volume: it says nothing once `N` is of the order `1/q > e^{4·10¹⁰}`. Only the free energy per block is uniform. Review 144 says this for its corollary; section 1 of the draft should say it here.

**4. (c): "with `η = 0`" is outside the hypotheses of the Proposition of Review 144.**
It says "`C` and `η` as in Theorem F", and there `η ≥ e^{−1000000}`. It also asks for `κ ≠ 0` on all faces, which has no meaning where `V_f = 0`.
*Repair:* take any allowed `η`, and `v_f = 0`. Then `W'` keeps `v_f = 0`, so its averages are exactly `C`.
Where `V_f = 0` at least one block of the face is bad: two good blocks own all squares of both blocks and between them, so there `V_f ≠ 0`. I went through section 5 of Review 144: it uses the averages and coordinates of `W` only at good blocks and at faces between them, and `W'` has `v = 0` at all other faces. So the use is right.
Say also that fields with `V_f = 0`, whose average VOL14-C defines by the straight product, lie in the compact set too. Then "all fields" in (c) is covered under either convention.

**5. Theorem H: what "split by the value of the averages" means.**
For wild fields a conditional measure for **each** value of the averages is not defined by the text, and it is not needed. Enough: the set `T = {W : V̂_f(W) = e^{v_f}C_f, |v_f| ≤ η, W ∈ gauge·Ω(U^v)}`, and on `T` the coordinates `(v, z, h)` with the density `𝒥` of Review 137, Theorem 3.
Then `M = ∫_T e^{−βS}Πκ`, and `𝒩 ∩ {κ ≠ 0} ⊂ T` up to measure zero gives `𝒵(𝒩) ≤ M ≤ 𝒵(all)`.
To be added: (i) `U^v` is unique up to gauge by (b), so `𝒵_Ω(C^v)` does not depend on a choice; (ii) by this uniqueness and compactness the class of `U^v` is continuous in `v`, so `T` is measurable.
Constants are right: angles of `C^v` at most `3·10⁻⁹ + 4η ≤ 3.04·10⁻⁹`; the distance in total variation is `1 − M/𝒵(all) ≤ 1 − (1+q)^{−N}`. Hypotheses are consistent (even sides, at least four, are also enough for Theorem F).

**6. "All parts except the source have at least one more factor `δ`" is false for two parts.**
Remainder and slice are linear in `δ`, like the source: at 1/60000 they are still 0.015 and 0.024. The conclusion is right: each part divided by `δ` does not increase when `δ` decreases, and that is all one needs.

**7. Section 8: "0.47 times the coarse angle" is not the largest value.**
On the same torus (three blocks per direction) I find true backgrounds with **0.81** at a corner (`k0`), 0.68 at a face, 0.37 inside. With five blocks per direction 1.13 at a corner, and a link `c3` of **2.11**, where the theorem allows 3.24.
So for the links the bound is much closer to the truth than the text suggests.

**8. Table "needed by": right for what it lists, with two omissions.**
* Reviews 137 to 142 also ask for even coarse sides, at least four. Theorem G has "at least three".
* The last sentence of Theorem E of Review 143 (the set `K`) needs backgrounds at 1/22000. The row 1/60000 gives 1/20817, so that clause is not covered; a coarse angle of about 1/64000 is needed.
* It is existence over every `C` up to the stated angle. The reviews speak of every `U` with small angles, which is a larger class. The draft does not claim otherwise, but one sentence would help.

**9. Trifles.**
* `sums145.c` rounds the flow **after** taking differences (`(fl[s]-fl[s+..])/4096`), so for links it is not exactly a gradient and "the remainder is exact" is not literally true there. The error is below 2⁻³² per link, about 10⁻⁷ in all. `own145.c` does it exactly.
* Section 4: "parts 6 and 7 on `b̂`". The slice part depends on `b̂` too. The argument with `m` still works, since that part is linear in the bounds with positive coefficients.
* Section 5: that the sums over links are at most 30·max θ times the correction should have one line of reason. I get at most about 13.

## What I derived myself (before opening the programs)

* **Section 2.** `W_p = e^{b₁}Ad(C₁)(e^{b₂})·C₁C₂C₃⁻¹C₄⁻¹·Ad(C₄)(e^{−b₃})e^{−b₄}`. The defect sits between links 2 and 3. Face squares: defect 1, and the two shifts cancel in both cases (the crossing links are 1 and 3, or 2 and 4). Right.
  Stationary on `𝒵₀` means constrained stationary: 720 + 240 = 960 dimensions, the dimension of the fields with averages `C`. The tangent map is one to one: on internal links `η = −K(error)`, with a contraction of about `5.4·2·|b|`, and `|b| ≤ 0.00035` is below the 0.00054 of Review 144. Crossing links 0.0013 are below 0.00225.
  `Dg` is onto, so "stationary among fields with these averages" is `D(S − μ·g) = 0`, the sense of Reviews 131 and 137.
* **Section 3.** Flow and `Gᵀλ` drop out. Checked in fractions: the mean row on internal links is a gradient in both blocks, and crossing links have weight 1/27.
  *Torus:* everything is done on the cover, where `C` is periodic and `n_B` is not. `c = Σ_k n_{B+k}w_{ℓ+k}` is in `𝒵₀` because each condition belongs to one block or one face in the frame of one block. `N_b(c)` is linear in `c`. So holonomies around the torus play no role.
  The nine corner squares have their base corner in one block, whose frame is 1, and run over the same four coarse links. They carry the same `F_P` with the same `n_B`. So the signed sum is right.
  Frames: `2·½Σ|d_j|δ·1.001/(1 − A²δ²/2)`, `A ≤ 216`, gives 1.005 at 1/2500 and fails at 1/2400, as the draft says.
* **Section 4.** `Db = 0` forces `b = 0` inside by Lemma 1, then `x` constant on each face, then 0. This also holds for the covariant curl, because on two blocks it is the flat one after one rotation. `K` is convex and compact (`|Db+F| ≤ φ` is an affine condition), and not empty (the solution with `N = 0`, same estimates, again for all 16 orientations). `𝒯` is continuous, since the small shift is unique and smooth in `b`. The argument with `m` is right, with `mK` read as "all twenty bounds times `m`".
* **Section 5.** `N_b(c) = Σ_p[⟨ξ−Dc, Im W⟩ + ⟨Dc, Im W − log W⟩ + ⟨Dc, log W − Db − F⟩] + Σ_f⟨force_f, s_f'⟩`. Nothing else occurs, apart from finding 2.
  The force of `s_f'` contains its own way around the square: at a face `(2b̄_in + 2b̄_cross)θ` for each of 54 squares. 54 and 54 counted by program.

| Quantity | draft | mine |
|---|---|---|
| source of `k2`, with signs, without, with own defect | 2.90, 3.42, 2.83 | 2.898, 3.416, 2.823 (9 blocks, periodic) |
| all sums over the witnesses, 17 kinds | tables | equal to 0.7 per cent (orientation 0) |
| `E|P|`, `E|P|²`, longest path | 635/81, 5321/81, 11 | the same |
| corrections of the slice, largest row | 6 | 5.3655 |
| cost of the slice per unit | 30 max θ | 13 max θ |
| closing at 1/2500, orientation 0: corner, link `c3` | 3.634, 3.238 | 3.461, 3.005 (exact response, no remainder or slice) |
| the same, all 16 orientations | – | 3.479, 3.028 |
| estimates stop closing (guard of the frames removed) | between 1/2500 and 1/2000 | repaired sums: 1/2200 closes, 1/2100 does not |

## Programs

I read `witness145.c`, `sums145.c`, `own145.c`, `close145.py`, `own145.py` and `test_background.py` completely, and ran the test in a private copy: everything as stored, 29 of 29 damages noticed, 5 min 44 s (`test_background.log`).
Apart from finding 1, every formula in them is what sections 3 to 5 need, and upper bounds are rounded up (exception: the trifle about the flow). `sums145.c` and `own145.c` compute the sums the text defines, for one orientation.
**Missing in both: the orientations (finding 1).** I found no other step missing in both.

## Numerical tests (floating point, not evidence)

Own code: `su2.py` (fields, averages over all 10473 paths, shift, implicit derivative), `resp.c`, `t_*.py`. Torus with 3 blocks per direction unless stated. The worst coarse field for each of the 17 kinds was found by linear programming over coarse fields of one colour.

| Test | Outcome |
|---|---|
| 20 stationary fields: worst `k2, k0, c3, f2, s2, i3`; two colours; random with random gauge; toron of angle 0.3 to 1.2 in the same and in another colour; coarse angles 1/2950 to 1/23 | always found by the iteration of section 4. Gradient of `S − μ·g` on **all** links, also in gauge directions: below 3·10⁻¹⁴ (16 fields). Averages to 10⁻¹⁵ |
| largest quotients to the coarse angle, 3 blocks | inside 0.37, face 0.68, corner 0.81; links 0.42 and 1.83 |
| the same, 5 blocks, worst `k0` and `c3` | corner 1.13, link 2.11 |
| the same two-colour field at 1/2950 and at 1/35 | quotients change by less than 1 per cent: second order is far smaller than estimated |
| one square, parts 2 + 3 + 4, ascent, 4000 starts | 0.999 of the bound, never above |
| part 2 alone | 1.0000, never above |
| shift and its derivative, links as large as `K` allows | below 0.005 of the bounds (random fields only) |
| `N_b(c)` for `k2` and `c3`, `b` pushed to the edge of `K`, 40 steps of ascent | at most 0.0021 δ, allowed about 0.66 δ |
| other starting points up to 0.004 from the solution | the same solution to 10⁻¹⁶ |
| action around the solution | grows like its quadratic form |

**No field violates Theorem G, the repaired or the printed row.** So finding 1 is a gap in the proof of the printed numbers, not a counterexample to them.
The ascent for `N_b(c)` is short; its maxima are lower bounds.

## What I did not check

* Reviews 131 to 142 beyond what is used here. Theorem (a) of Review 140 and the density of Review 137 were taken as stated.
* Theorem E of Review 143 and the Proposition and Theorem F of Review 144 were read, and their hypotheses compared with their use here. I did not derive their constants again.
* `exploration/stationary.py` and `periodic.py` were not opened or run.
* The repaired closing is the draft's first closing program with more sums. The second chain was not repaired. The 17 witnesses (700 MB) were deleted; `copy/test_background.py --witnesses DIRECTORY` makes them again, then run `orient` for each name.
* G' (b), (c) and Theorem H as statements about all fields or about integrals were not tested numerically.
