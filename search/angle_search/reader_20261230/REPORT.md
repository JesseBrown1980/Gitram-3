# Second reading of Review 134 (U36), Review 133 (U34) and the sharper multiplier bound

30 December 2026. **I am an AI, the same kind of model as the author. This is not an external review and not a human review.**
I got the files as they are in `repo` and `bound`. I did not look at the author's working folders. I changed nothing in `repo` or `bound`.

Nothing here is a statement about the mass gap. YM4-27S (angle 1/30) stays open.

## 1. Verdicts

| Item | Verdict |
|---|---|
| **A. Review 134, Theorem U36** (1/36, floor 1/10) | **Correct after listed repairs.** The theorem, its proof, the table and the two receipts are right. **The replay test is not: it fails as shipped** (finding 1). The second program has a wrong guard (finding 2). Findings 3 and 4 are text. |
| **B. Review 133, Theorem U34** (1/34, floor 1/100) | **Correct after listed repairs.** The repairs are findings 3 and 6, text only. |
| **C. Sharper multiplier bound** | **Correct.** Every step derived again. The table at 1/33 may be used once the bound is accepted. Findings 5 and 7 are text only. |

All three stand on the same assumptions as Review 131: VOL14-C as described in the notes, and for A and B the D3M face estimate.
I found no false estimate and no wrong number in the three proofs.

## 2. Coverage

"Derived" = I did the derivation myself. "Tested" = floating point, evidence and not proof.

| Item | Status |
|---|---|
| **A1** reduction to `L t² − 8Rδt + C0 ≥ 0`, and from it to `‖w‖ ≤ κ‖b‖` | derived |
| A1 `‖E(fu)‖ ≤ 3.06δ‖u‖` | **derived**, constants in exact fractions; tested |
| A1 `0.0849`, `‖E‖ ≤ 4δ`, `r0 = 249/250`, eigenvalue bracket, second eigenvalue ≥ 1 | derived, exact fractions; tested |
| A1 concavity, the two ends, the integers in `return_constant()` | derived, recomputed, run |
| A1 best κ on real SU(2) fields | tested, adversarial |
| **A2** frame radius, `E_ℓ` off the face **and across the face** | derived; tested |
| A2 corner bound, curl, pair term, opposite links | derived; tested |
| A2 multiplier: `μ̄`, D3M short argument, 54 + 54 squares, `Σ2k = 72`, both second moments | derived, sums recomputed |
| A2 multiplier: replacing the scalar, first-order map, all second-order errors | derived; tested |
| A2 mean condition, block condition, rotation between frames, list in `ε_e` | derived; tested |
| A2 "word minus base word" strips `θ_v` and their cost | derived, rebuilt with own code; tested |
| **A3** return charge `m`, and `m/8` per window link | derived; checked in both programs |
| **A4** two-face charge `δ + 2δ²`, at most three such squares per link | derived, tested, counted on the torus of side four |
| **A5** `window134.py` | read in full, compared with Reviews 131, 133 |
| A5 `recon134.py` | read in full, compared with Reviews 131, 133 |
| A5 "verified matrix inequality ⇒ theorem": facts 1 to 3, gluing, (3) ⇒ (2) ⇒ (1) | derived; gluing tested on the torus with the new tables |
| A5 final matrix `G`, all splittings | **rebuilt with own code from the note**, compared entry by entry |
| **A6** replays | done, byte for byte |
| **A7** own tests | done, section 4 |
| **B** ranges, numbers, κ at all δ ≤ 1/34, N = 4000, programs | derived / recomputed / replayed / `G` rebuilt |
| **C** all three steps, `1057/54`, `99`, `48`, counts 27 / 54 / 54, final formula in both programs | derived, recomputed exactly with own code; tested |
| Review 128 Result B: the chain `400`, `ρ/200 − 400/N²` | read and followed; arithmetic recomputed. Its Sections 3 to 6 only read |
| VOL14-C, D3M sections 3 and 4, D3D | only read |

## 3. Findings, by weight

### Finding 1. The replay test of Review 134 fails: one damaged program is accepted (test, and a false sentence in the note)

* **Place.** `tests/test_ym4_review134.py`, sixth entry of `MUTATIONS`: `kappa = rat(97, 100)` replaced by `kappa = rat(3, 2)`, expected error "window". Note 134, section 7: "rejects thirteen damaged programs and two damaged tables".
* **What happens.** I ran the test's own function on it. The damaged program ends with exit code 0 and prints "WINDOW positive with surplus 250000000/100000000000". The other twelve programs and both tables are rejected as expected.
  By the code of the test, `need(code != 0 …)` then raises, so the test stops there and never prints its theorem line. (I ran its parts, not the whole test as one command.) The sentence in section 7 is false: it is 12 of 13.
* **Why.** κ enters the certificate only through `m/8` on the internal links. At `r = 1/8` going from 0.97 to 1.5 costs 0.0015 per link. The smallest eigenvalue of `G` is 0.00466, so 0.00314 is left, still above 1/400. By my matrix the table passes 1/400 up to κ ≈ 1.68, and `G` stays positive up to κ ≈ 2.24.
* **Effect on the theorem: none.**
* **Repair.** Use `rat(2, 1)` in place of `rat(3, 2)`. I checked: it is rejected with "window". New receipt of the test.
* **Consequence worth using: the sharp constant 97/100 is not needed.** The same table passes with `κ = 113/100`, which the reading of 28 December already gives through 1/30. I ran complete copies of both programs with 113/100: both accept (`replay/window134_k113.out`, `replay/recon134_k113.out`).
  Then `m = 12·δ²·(113/100)² = 12769/1080000 ≈ 0.01182`. The delicate margin 0.0002 in section 3 disappears: at 1/36 the constant 3.06 could then be as large as 3.75, against 3.071 at κ = 97/100.
  **I recommend this change.** It needs a new receipt for each program (only the return charge line changes) and it makes section 3 of the note unnecessary.

### Finding 2. `recon134.py`: the guard on the reference share is the one of the 1/100 program (code)

* **Place.** `tests/review134/recon134.py`, line 565: `sure(100 * s.r1 > s.r2, "reference share")`.
* **Claim it should test.** `r > ρ = 1/10`. It tests `r > 1/100`. The line is left over from Review 133. `recon131.py` has `10 * s.r1 > s.r2`.
* **Why it matters.** `m = ρr/(r − ρ)·24δ²κ²` is only a charge for `r > ρ`. For `1/100 < r < 1/10` the program computes a **negative** charge, that is, a gain, and goes on. I ran its class with a changed table:
  `r = 95/1000` gives `m = −0.03311`, `r = 50/1000` gives `m = −0.00174`, and the guard is silent. `window134.py` stops at `r = 95/1000` with "reference share".
* **Effect on the theorem: none.** The table has `r = 1/8`. The charge is right there, 9409/1080000. The receipt is right.
* **Repair.** `sure(10 * s.r1 > s.r2, "reference share")`. New digest of `recon134.py` in the test. The receipt does not change. Add a control: the table with `reference|95 1000` must be rejected by `recon134.py` with "reference share".

### Finding 3. "No other line contains another" is false (text, both notes)

* **Place.** Note 134, section 1, last sentence. Note 133, section 1: "No line contains another."
* **Fact.** The line of Review 130 (1/90, 2/5) contains the line of Review 129 (1/100, 2/5): same floor, larger angle. Theorem U90 even has an extra positive term.
* **Effect.** None on any theorem.
* **Repair.** Note 134: "Theorem U36 contains Theorem U40 of Review 131, and Review 130 contains the line of Review 129. No other line contains another." Note 133: "Review 130 contains the line of Review 129. No other line contains another."

### Finding 4. Note 134, section 6: "defect threshold 1/700" is wrong by a factor 4 (text)

* **Fact.** D3D has the tolerance `ε = 1/700`. The plaquette defect threshold is `ε/4 = 1/2800` (VOL14-C, section 4A, and the inequality `1 − cos(1/36) > 1/2800` in D3D).
* **Why the sentence is false as written.** `1 − cos(1/36) ≈ 1/2592 < 1/700`. A plaquette below the threshold 1/700 can have an angle well above 1/36.
* **Repair.** "with tolerance ε = 1/700, that is, plaquette defect threshold ε/4 = 1/2800".

### Finding 5. SHARPER-MULTIPLIER.md, last paragraph: "at least 0.9937" is not the smallest value (text)

* My adversarial fields at `δ = 1/30` bring the left side of step 2 down to **0.9905**. The proved bound is 0.9544, so nothing is violated.
* **Repair.** Give the kind of fields and say it is no lower bound, or write "0.990 on fields pushed towards the worst case".

### Finding 6. Note 133, "The decay is ten thousand blocks slow" (text)

* The bound is `40000 t^(−dist)`, `t = 4001/4000`. It falls by `e` every 4000 blocks and is below 1 only after about 42 400 blocks.
* **Repair.** "The bound falls by a factor e in 4000 blocks and gets below 1 after about 42 400."

### Finding 7. Trial at 1/33: stale header and two different claims of surplus (text)

* `bound/recon33s.py` says "Review 133, second program … at angle 1/34" but runs `A0 = 33` with the new multiplier. `window33s.py` names the right angle.
* `window33s.py` verifies `G ⪰ 0` (table line `surplus|0`, plus its internal reserve 10⁻⁵). `recon33s.py` verifies `G ⪰ 1/1000`. Either is enough for (1). A note must not say that both programs verify 1/1000.
* **Repair.** Correct the header. Put `surplus|100000000` in the table if 1/1000 is to be claimed by both. My smallest eigenvalue is 0.00192, so that will pass.
* If the 1/33 table is registered, the sentence "`σ_v ≤ 0.075`" of note 133 must become `σ_v ≤ 0.077`. The bound in the programs is 0.0765 there. The inequality it serves holds up to 0.38.

### Finding 8. Registration (observation)

* The test prints `node=YM4-THIRTY-SIXTH-R134`. In this copy no other file knows that node, and there is no workflow, no TARGETS file and no EXPECTED file for the test itself, as Review 133 has. Repair: add them, or drop the node name.
* `κ = 113/100` has no integer test in the test of Review 133. The value is right (section 4, test 1). The function `return_constant()` of Review 134 with `k = 113`, `y = 23` would do.

### What I tried to break and could not

* **3.06.** Orient each edge towards the farther site `z` of shell `j`. `H_i − M_z = Σ_{l≠i}c_il`, `c_il = (1/j!)Σ(|X|+1)[P(X l i Y) − P(X i l Y)]`, so `c_li = −c_il` and `|c_il| ≤ δ/2`.
  An antisymmetric `c` on the complete graph has `Σ_i|Σ_l c_il|² ≤ jΣ_{i<l}|c_il|² ≤ j²(j−1)δ²/8`. The half-link rotation has `‖Ad(q^{1/2}) − 1‖ = |q − 1| ≤ |H_i − M_z|/r0`. The shell ratio is at most **9.27135** by exact interval substitution (note: < 9.28), so `‖E(fu)‖ ≤ 3.0572δ‖u‖`.
* **How much 3.06 may be wrong.** At `κ = 97/100` and 1/36 the condition still holds with 3.071 and fails with 3.072. With 3.06 the smallest κ of the method is 0.96727. So 97/100 is right and 96/100 is impossible for every real `p`, not only for hundredths.
* **Crossing links.** With `r_x e^{h/2} − r_y e^{−h/2}` the coefficient of `h` is `½(r_x + r_y) sinc(θ/2)`, so `j = 24` and `k = (k_x + k_y)/2` are right. From `b₁` a swap gives `−E₁`, from `b₂` it gives `−E₂` with the same sign and weight. The extra half links cost at most `g_pΔδ`, since `g_p ≥ 1/4` and `d²Δ ≤ 1`.
* **Hidden 1/40.** Every constant in the two programs is a function of `INV` or `A0`, or a constant proved up to 1/30: `101/100`, `250/249`, `250/998`, `10/79`, `13/50`, `1/7`, `33787/1200`. The only left-over is finding 2. All roundings are in the safe direction or far below the eigenvalue reserves (my entry by entry difference is at most 3·10⁻⁹, times 459 rows is 1.4·10⁻⁶, against a reserve of 10⁻⁵).
* **Return charge.** `(F' + γ‖b‖)² ≤ (1/r + γ²/m)(rF'² + m‖b‖²)` gives `m = ρr/(r − ρ)·γ²`. At `r = 1/8`, `ρ = 1/10` the factor is 1/2 and `m = 12·δ²κ² = 9409/1080000`.
* **Step 1 of item C.** The variation lives on the 27 crossing links, any tangent vector is allowed in `DS = Σμ_f·Dg_f`, and paths of other faces do not use these links. Every word crosses the face exactly once, forwards, also after shortening (checked on all 10473 words). So `DS[a] = |μ_f|⟨CY, EαYβ⟩`.
* **Step 2.** `V = ᾱb + ε₁` holds because `αβ = ps`. `|C − a₀| ≤ 2|ε₁|/(|V| + |ᾱ|b)` with `|V| ≥ x − e` gives `q`. `1 − x + e = 2e`.
* **Step 3.** The derivative of an inner square is `∓2Y'·(ρ×λ)`. The formula in both programs is exactly the statement, checked symbol by symbol.
* **A gain of item C not mentioned in its text.** It does not use the D3M face estimate. A table at 1/33 with this bound depends on D3M only through Review 128, not through the window.

## 4. My own tests

All floating point unless "exact" is written. Programs are next to this report. They share no code with the repository.

**Test 1. Return constant** (`kappa_exact.py`, `kappa_field.py`).
Exact fractions for every input. Then the true `sup‖w‖/‖b‖` on one 3⁴ block for SU(2) fields with largest angle exactly δ, from noise, constant curvature and Abelian starts, pushed by conditional gradient.

| | 1/36 | 1/34 | bound |
|---|---:|---:|---:|
| largest κ found | **0.7226** (53 starts) | 0.7635 (29 starts) | 0.97 / 1.13 |
| largest `‖E‖/δ` | 3.12 | 3.15 | 4 |
| largest `‖E f‖/δ`, pushed separately | 2.864 | 2.759 | 3.06 |
| smallest squared projection | 0.08521 | 0.08521 | 0.0849 |

It would have failed with one field above the last column.
The condition at `κ = 113/100`, `p = 23/100` (exact): positive at `u = 0`, margin 0.00620 at 1/34, 0.00487 at 1/33, 0.000057 at 1/30. It is concave in `u`. So 113/100 holds for all `δ ≤ 1/30`, small ones included.

**Test 2. Window matrix from the note** (`win.py`, `form.py`, `t_G.py`, `cmpG.py`).
Own geometry, words, strips, allowances, table reader, symmetry action and assembly of `G`.

| Table | smallest eigenvalue of my `G` | program's `G` | largest entry difference | claimed |
|---|---:|---:|---:|---:|
| 1/36 | 0.0046578 | 0.0046578 | 3.0e−9 | 1/400 |
| 1/34 | 0.0033914 | 0.0033914 | 3.0e−9 | 1/400 |
| 1/33 (new multiplier) | 0.0019223 | 0.0019223 | 3.0e−9 | 0 / 1/1000 |

A wrong sign, a wrong constant or an allowance that differs from the note would have shown as a difference.
Mine also gives max `E_ℓ` = 0.00518941 and max `ε_e` = 0.02350920 at 1/36, the numbers `recon134.py` prints.

**Test 3. Splittings with own first-order forms** (`t_split.py`), all three tables (1/36, 1/34, 1/33).
`A^p` from my own formulas; the map `Z^p` by differentiating exact words. All 15 `S^p ± iA^p`, all 15 `T^p` in the two spin sectors, and `S^M ± iμ̄M` are positive. The derivative of the exact window form at the trivial field agrees with `ΣF_pA^p`; the difference 2.8·10⁻⁴ (of 1.9) is the term `δ²/2` in `f`.

**Test 4. Exact fields against every allowance** (`t_exact.py`, `t_allow.py`, `adv.py`).
The exact form was first tested against finite differences of group elements (agreement 10⁻⁸ or better). Fields have largest angle exactly δ. A ratio above 1 would refute an allowance.

| Allowance | 1/36 | 1/33 |
|---|---:|---:|
| `\|h_ℓ\| ≤ d_ℓΔ` | 0.990 | 0.990 |
| strips `E_ℓ` | 0.536 | 0.531 |
| corner bound | 0.789 | 0.721 |
| curl `c_i` | 0.930 | 0.930 |
| pair term, neighbours | 0.745 | 0.745 |
| pair term, opposite links | 1.000 | 1.000 |
| one square across two faces, `δ + 2δ²` | 0.962 | 0.959 |
| strips from the block centre | 0.545 | 0.541 |
| `σ_v` | 0.995 | 0.995 |
| `1 − \|N_v\|` | 0.998 | 0.998 |
| rotation `ε_e` | 0.600 | 0.599 |
| rotation `z_e` | 0.974 | 0.972 |
| mean condition, vector part | 0.891 | 0.891 |
| `\|Z₀\|` | 0.999 | 0.999 |
| multiplier, all second-order errors | 0.067 | 0.060 |

`adv.py` pushes one allowance at a time at one link, site or corner. It reached 106 of 255 targets (the two-face square has its own test 7). Its largest ratios are below the table: 0.715 (curl), 0.632 (pair), 0.640 (frame), 0.553 (`z_e`), 0.301 (corner), 0.253 (`ε_e`). So the values above come from the constant and the window-pushed fields, not from it. This part is weaker than the 222 targets of the reader at 1/40.

At 1/34 (4 starts) the same test gives ratios within 0.02 of the 1/33 column, except the corner bound, 0.743.
The numbers come from two runs at 1/36. In the first run my own line for the curl lacked a factor ½ and reported 43. That was my error, not the note's. After the correction it is 0.930. The sign of my first check of the derivative identity in test 8 was wrong too, and is corrected.

**Test 5. Whole window** (`t_allow.py`).
`X(U, μ)` is the exact left side of the window inequality for all 1377 variations, with `|μ| = μ̄` turned to the worst direction. Fields were pushed towards the lowest eigenvector of `X − G` or of `X`.

| | 1/36 (48 starts) | 1/34 (4 starts) | 1/33 (6 starts) |
|---|---:|---:|---:|
| smallest eigenvalue of `X − G` | **+0.0527** | +0.0613 | +0.0610 |
| smallest eigenvalue of `X` | **+0.0687** | +0.0724 | +0.0755 |

The search goes to the same value from almost every start. A negative value of `X − G` would have refuted an allowance.

**Test 6. Gluing on the torus of coarse side four** (`glue.py`), all three tables, random orientation of every window.
Square shares add to 1, link shares to 0, lent forms to 0, `m/8` to `m`. 54 two-face squares per block, in no window. Of the 27 crossing links of a face 1, 6, 12, 8 lie in 0, 1, 2, 3 such squares. The programs count the same. Sum over the 1024 windows of a random field equals the torus sum to 12 digits.

**Test 7. Two-face charge** (`twoface.py`). Lowest eigenvalue of `D²S_p − rF_p²` in units of δ: −1.01562 at 1/36 (`r = 1/8`), −1.01486 at 1/34, −1.01531 at 1/33 (`r = 13/1000`). Charge: −1.0556, −1.0588, −1.0606. The matrices were checked against group elements.

**Test 8. Item C** (`t_mult.py`, `d3m.py`).
Exact: `E D² = 1057/54` for both halves; 27 links; 54 squares with one, 54 with two; `Σ(d_B + d_B') = 99`; `Σd_Ad_C = 48`. D3M moments 4438/81 and 862/81, `Σ2k = 72`.

| Step, largest ratio to its bound at 1/33 | ratio |
|---|---:|
| `E\|p−1\|²`, `E\|s−1\|²` against `e` | 0.593, 0.595 |
| `1 − \|ᾱ\|`, `1 − b` against `e/2` | 0.384, 0.386 |
| `\|ε₁\|`, `\|ε₂\|` against `e` | 0.286, 0.261 |
| `\|C − a₀\|` against `q` | 0.052 |
| `E\|αYβ − a₀Y\|²` against `4e` | 0.206 |
| `1 − ⟨CY, A⟩` against `Λ` | 0.202 |
| `\|ρ − λ\|` against δ | 1.000 |
| `\|ρ + λ\|` against its bound | 0.784 |
| inner squares together against `99δΔ + 24δΔ²` | 0.532 |

The derivative identity of step 3 holds to 10⁻¹¹. The old bound was tested too (`t_d3m.py`, 291 fields at 1/36): smallest `Y·AY` 0.9949 against 0.9226, inner squares 0.041 against `72δ²` = 0.056. New bound over old: 0.9579 at 1/33, 0.9469 at 1/30, as stated.

**Replays** (`replay/`).

| Program | Result | Time |
|---|---|---:|
| `window134.py` | equal to the EXPECTED file | 228 s |
| `recon134.py` | equal | 601 s |
| `window133.py` | equal | 245 s |
| `recon133.py` | equal | 493 s |
| `window33s.py` | equal to `W33.txt` | 288 s |
| `recon33s.py` | equal to `C33.txt` | 372 s |

`two_faces()` and `return_constant()` of the test of Review 134 pass, and all pinned digests agree. 
Controls of the test of Review 134, run with its own functions (`mut.py`): `window134.py` with `-O` gives the same bytes. 12 of 13 damaged programs and both damaged tables are rejected with the expected message. **One is accepted** (finding 1). Controls of the test of Review 133 (`mut133.py`): 13 of 13 and 2 of 2 rejected.

**May the table at 1/33 be used?** Yes, once the bound is accepted. Against the 1/34 programs the 1/33 programs differ only in the angle, in `μ̄`, in the surplus asked by the second program (1/1000) and in texts. κ = 113/100, the frame estimates and `E_ℓ` hold up to 1/30.

## 5. Not checked

* **D3M** as a note, beyond the short argument for `μ̄` and its two second moments. **VOL14-C** was taken as described. **Review 128**, Sections 3 to 6, only read.
* **No constrained stationary background was computed.** My fields and multipliers are arbitrary with angles ≤ δ and `|μ| ≤ μ̄`. That is more than the proof needs. The theorem itself was not tested on a torus.
* The adversary for the allowances did not reach all 255 targets (see test 4). The one for the whole window uses the first-order part of the form as its search direction.
* The numbers in section 6 of note 133 (margins of the search at other angles, possible savings) were not reproduced.
* I did not run the two test files as single commands. I ran their parts with their own functions.
* My numerical work is floating point. It is a search for counterexamples, not evidence for the theorems.
