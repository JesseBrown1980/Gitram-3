# Second reading of Draft 6 ("every nearly flat field lies inside the safe set")

Reader: an AI of the same kind as the author. 1 January 2027. All my numbers are floating point unless "exact" is written. Everything of mine is in `/home/claude/readers0101/G/work/`; nothing else was changed.

## 1. Verdicts

| Statement | Verdict |
|---|---|
| Lemma 1 (a), (b) | **correct as stated**; the constants 3/2 and 3+k are the best possible |
| Lemma 2 | **correct as stated** (the true constant is about 1.0013); every later use stays below 15/100 |
| Theorem E, row `N = 1300` | **correct as stated** |
| Theorem E, row `N = 7400` | the bound 0.00119 is **correct**; the words "as Theorem C of Draft 5 needs" are **not proved by the text**, and correct after the repair in finding 1 |
| Theorem E, sentence about `K` | **correct as stated**, but almost three times stricter than needed (finding 2) |
| Corollary | **correct as stated**; "image of `Ω`" means modulo gauge transformations equal to 1 at the centres |
| Remark on locality | correct in substance, hypotheses incomplete (finding 8) |
| Section 5 | two sentences are **false or misleading** (findings 3, 4); no number of the theorem is touched |
| Section 6 (plan) | honestly marked as a plan; **step 2–3 fails as written**, with a counterexample (finding 5); one obstacle in step 4 is not mentioned (finding 6) |

I found no false estimate in the proof of Lemma 1, Lemma 2 or Theorem E. I tried to break the theorem with real SU(2) fields and did not succeed.

## 2. Findings, by importance

**1. Row `N = 7400`: a bound on the links is not membership in a set of Theorem C.** (Section 1, table; "so: all links at most 1/820, as Theorem C of Draft 5 needs".)
Theorem C is about a *product* set `K` in the coordinates `(z_int, x_f)`, with all links at most 1/820 *on `K`*. The set `{|z_ℓ| ≤ 1/820}` is not a product. With the estimate the programs use, `|x| ≤ |z| + 2|c_{f,B}|`, one gets `|c_{f,B}| ≤ 0.00096` and `|x| ≤ 0.0031`. A product set that allows this has links far above 1/820. So the row does not put `z` into any set of Theorem C.
*Repair.* **On the slice, `c_{f,B}` vanishes to first order.** The mean row `m_ℓ` of the paths, restricted to the 216 internal links of one block, is exactly a gradient: `m_ℓ = φ_x − φ_y` on all 216 links, `φ` a function on the 81 sites (checked in fractions, `grad.py`; for example `φ` = 0 at the centre, −1/9 at (−1,0,0,0), −4/27 at (1,0,0,0), −19/108 at (1,1,1,1)). If the flat divergence of `b` vanishes, then `Σ m_ℓb_ℓ = Σ φ·div b = 0`. Over a curved `U` an insertion at a link of a path differs from `b_ℓ` by at most `(Σ_P|u|)|b_ℓ|`. Hence

    |c_{f,B}| ≤ 1.0004 · E_P[(Σ_P|u|)(Σ_{P∩B}|b|)]  =  9.8·10⁻⁷  at U 1/20000, N = 7400.

So `|x| ≤ 0.00119 + 0.000002`, and the product set `{|z_int| ≤ 1/3000, |c_{f,B}| ≤ 10⁻⁵, |x| ≤ 0.001195}` contains `z` and has all links below 1/820. On curved SU(2) fields I measured `|c_{f,B}|` of 2·10⁻¹⁰, 1·10⁻⁸ and 1·10⁻⁷ where the largest links were 2·10⁻⁴, 1·10⁻³ and 7·10⁻³.

**2. The sentence about `K` can be much stronger.** By finding 1 the condition `|c_{f,B}| ≤ 1/3200` is free and `|x| ≤ 1/1700` is only `|z| ≤ 1/1700`. My iteration gives `|x| ≤ 0.000579` (allowed 0.000588) for **both angles 1/22000**, instead of 1/60000; 1/21500 fails. This also simplifies Lemma 1(b): on the slice the mean over the paths *is* the mean over the 27 crossing links.

**3. "Same results to all printed digits" (section 5) is false, and "at most 0.029" (section 4, step 2) does not belong to the text.** The first bounds printed are 0.028563 / 0.006405 / 0.001151 in `cover143.py` and 0.020946 / 0.004655 / 0.000835 in `own143.py`. Cause: in `cover143.py` the loop for `ρ` starts at `2·4.7512(δ_U+δ_W)`, finds this acceptable in the first round and stops. So that program uses `ρ ≈ 9.50(δ_U+δ_W)`, not "slightly above `4.76(δ_U+δ_W)`". The smallest `ρ` that works at `N = 1300` is `4.92(δ_U+δ_W)`, and the first bound is then 0.0210. The final numbers do not depend on it.
*Repair.* Write 0.021, "`ρ ≤ 5(δ_U+δ_W)`", fix the start of the loop, and say which digits agree.

**4. "True fields come within ten per cent" (section 2) and the test in section 5 undersell and misdescribe the situation.** The extremal field along one colour, made into an SU(2) field, reaches **exactly** 3, 4, 5, 6 (and 3/2), also with matched averages and over a background that is not flat (table in section 4 below). The ten per cent come only from the random disturbance that `sharp.py` adds. Also `sharp.py` says "with the right average" but never matches the average `V_f/|V_f|`; only the linear mean is zero.
*Repair.* "The constants are attained"; correct the header of `sharp.py` or match the averages.

**5. Plan, steps 2 and 3: "every block of `Y` costs a fixed amount of action" and "the action falls by at least a fixed amount for each block of `Y`" fail for the region as defined.** Put the same action `s` into each of the eight neighbours of one block `B₀` and nothing elsewhere. The energies weighted by `e^{−distance}` are `8s/e = 2.943s` at `B₀`, `1.947s` at each neighbour, and less everywhere else. For a threshold between these two numbers `Y = {B₀}`: the field has **no action at all in `Y`**, all of it is outside, where the repair must not touch it. So the action cannot fall.
*Repair.* Replace the field in `Y` and a collar, or use two thresholds, or a weight with `Σ_{x≠0} weight < 1`. One then has to control what the collar costs. The author should name this.

**6. Plan, step 4: "the bad fields have at most the volume of the group, 1" is not true for the conditional measure without an argument.** The averages are fixed. What enters is the density of `V_f/|V_f|` under Haar measure, and for wild fields it is not bounded by 1. Given all other links, `V_f = v + (1/27)·A U₀ B` with the axis link `U₀`. If `|v| > 1/27`, the density of the direction is unbounded at the edge of the cone of directions. The integrated density may well be bounded by a constant per face, and a constant per face is harmless, but this needs a proof, including fields with small `|V_f|`. Not mentioned in the draft.
Also: 15000 per block counts 324 links (`1.5·324·ln 9¹⁴ = 14950`). After removing 80 generators and 4 averages it is 240 links and about 11100. The error is on the safe side.
Consistent with the draft: the weights add up to 21.9 over the lattice, so a block of `Y` is worth about `1.3·10⁻⁸`, which needs `β ≈ 9^{12.6}` and a background well below `7·10⁻⁶`. Theorem E itself is stated for 1/20000 = `5·10⁻⁵`.

**7. The title and the heading claim more than Theorem E.** "Every nearly flat field" holds only for fields whose averages are those of a background with angles at most 1/20000, whose existence is assumed. A field with squares up to 1/1300 need not have such averages. Each coarse curl is, to first order, a mean of sums of nine fine curls, so a slowly varying one-colour field with curvature 1/1300 has averages for which *every* `U` has a square of about 1/1300 or more. The theorem says nothing about that field.
*Repair.* Title: "every nearly flat field with the block averages of a much flatter background …". Say this in the corollary too.

**8. Things used but not said.** None changes a number.
* Theorem E does not use that `U` is stationary; only its angles enter. Worth stating.
* One generator per block serves all eight faces, because only internal links fix it. At a crossing link the generator of the second block enters as `Ad(C_f)η_y`, and all of block 2 (`b` too) is turned by the one rotation `C_f`.
* Lemma 1 is for one component; for vectors apply it along `b_ℓ/|b_ℓ|`.
* Uniqueness of the lift: name the cap. With `X_a = 1/145` and `|z| ≤ 0.00570`, `B(|z|) = 0.00683 < 0.00690`. At the full radius 1/173 the cap 1/145 would *not* suffice (0.00694); there Review 140 uses 0.00695.
* Locality: state the hypotheses. For a block its own squares; for a face both blocks, the squares between them and equal averages of that face; for `Φ_p` at a corner all four blocks and four faces; `U` flat there as well.
* If `V_f(W) = 0` the average is defined by the fallback of VOL14-C. Such a field has a square above 1/30, so the corollary still holds.

**9. The programs: correct, but the check by two programs covers only the certificates.** The certificates are really independent (conjugate gradients / elimination) and protected by exact remainders. The nonlinear part is the same list of formulas twice. I made 34 damaged copies. Six were refused; all six spoil a certificate or its solver. 28 were accepted. One of these is harmless (another start for `ρ`); the other 27 make an estimate too small or remove a test (areas 8 → 0, 11/10 → 1/10, `4y` at corners dropped, frames set to 0, `Σ|g|` halved, …). Of these 27, 23 change a printed digit, so comparing with the stored output would notice them; there is no replay test in the folder that does so. Four change nothing printed: cubic term dropped (both programs), length test removed (second program), cap 15 instead of 15/100 (first).
*Repair.* A replay test as in Reviews 137 to 141; one case that the length test must refuse.
Missing guards in both: `1/(1−18δ²)` in the generator uses `δ_W` only, so it needs `δ_U ≤ δ_W`; the factor 1.0004 needs `δ_U ≤ 1/360`. True in all rows used. In `own143.py` the test `tiny < 2⁻⁴⁰` alone would not justify the margin `10⁻⁹`; the actual value is `2⁻⁸⁴`, so nothing is wrong.

**10. Optional improvements.** (a) `log(e^{u/2}e^be^{u/2}) − u − b` is of *third* order; the text charges second order (largest quotient seen 0.004). (b) The sharp first-order constants of the frame bound for crossing links are 6.00, 6.64, 7.09, 7.31 for `k = 0…3`, not 8, 10, 12.5, 15.5. Together they only move `N = 1300` to about 1260.

## 3. Part 1, point by point

I read the whole draft first, so nothing below is blind to the author's text. All of it was done **before** I opened the programs.

* **a.** The Hodge identity is exact on the open block. The divergences add up to 0, so 80 sites suffice. Sums of differences: `e^{−t}` from an end, `2e^{−3t}` from the middle; each direction gives 1/2; 3/2 for links of every position. LP: 1.5 for all four kinds.
* **b.** Right. `e_ℓ − mean` is orthogonal to the one field without curl and without internal divergence (constant on the crossing links); this is the role of the mean. The signed permutations of the transverse axes give four kinds. LP over all 27 crossing links: 3, 4, 5, 6.
* **c.** Derived; `s ≤ 1.0013` and 1.09 are right, and so is the induction for `n` factors. The longest path in the iteration is 0.048, by my bookkeeping.
* **d.** Every path simulated, letter by letter: 0, 2, 9/2, 15/2 and 8, exact; paths stay in the two blocks. 8 counts retraced links twice; the minimal area is 20/3. Comparing both means with one unit vector is legitimate: the angle is at most `arcsin` of the distance.
* **e.** Right. `h = 1` at the centres keeps every `V_f`; the same `C_f` turns both fields.
* **f.** `Q_xU e^aQ_y* = e^{u/2}e^be^{u/2}` with `b = Ad(e^{u/2}Q_y)a`, which is `T_Ua` of Review 131 exactly. A fixed point gives `B*b = 0` because `KB = 1`. Continuous, ball into ball: yes.
* **g.** All second-order terms derived again and tested one by one. Each round is an implication; yes.
* **h.** Right, see finding 8 for the cap. The bounds 0, `2|y|`, `4|y|` are right.
* **i.** See findings 7 and 8. The size of the torus plays no role in the proof.
* **j.** Right; `|c_{f,B}| ≤ 0.000171`, `|x| ≤ 0.000547`.
* **k.** See findings 1, 3, 4, 5, 6, 7.

## 4. Numbers

| Quantity | author | mine |
|---|---|---|
| internal links; crossing links | 3/2; 3, 4, 5, 6 | 1.5000; 3.0000, 4.0000, 5.0000, 6.0000 |
| sums over `K` | 4.7512; 5.3655 | 4.751190; 5.365476 |
| `N = 1300`, by kind of link / with the author's bookkeeping | 0.00570 (0.005698) | 0.005605 / 0.005698 |
| `N = 7400` | 0.00119 (0.001190) | 0.001183 / 0.001189 |
| squares; lift at `N = 1300` | 0.001398; 0.0000927 | 0.001386 / 0.001397; 0.0000915 / 0.0000927 |
| first bound at `N = 1300` | 0.029 | 0.0209 |
| `K` at 1/60000 | 0.000172; 0.000548 | 0.000171; 0.000547 |
| `1 − cos(1/1300)`; `βS` at `9¹⁰`; factor at `9⁷` | > 2.9·10⁻⁷; > 1000; 1/4 | 2.959·10⁻⁷; 1031.6; 0.243 |
| limits, both programs | 1200 and 7100 refused | the same; 1290 and 7250 accepted, 1280 refused. At `N = 1300` a background of 1/16000 is refused |

Both stored outputs were reproduced byte for byte from a copy.

**The theorem on real fields.** Torus of coarse side 2 (all 64 faces at once), averages matched to 10⁻¹⁵, random gauges, `W` pulled into the slice by solving the nonlinear conditions (divergence below 10⁻¹⁶). `S = δ_U + δ_W`.

| Field | largest link of `z` over `S` | my version of the bound (0.005586 at `N = 1300`) over `S` |
|---|---|---|
| extremal fields for `k = 0, 1, 2, 3`, flat `U`, 1/1300 | 3.0000, 4.0000, 5.0000, 6.0000 | 6.57 (largest kind) |
| `k = 3`, `U` = minus the extremal field, 1/20000 and 1/1300 | 6.0000 | 6.82 |
| the same, both angles 1/2600 or 1/800 | 6.0000 | larger |
| `k = 3`, random curved `U` at 1/20000; with 10% noise | 5.35; 3.22 | 6.82 |
| `k = 3`, `U` of two colours | 5.87 | 6.82 |
| other colours mixed in, 48 fields | at most 6.0000 | – |

It cannot go above 6 to first order, and mixing colours loses more than it gains. Largest quotients of the single inequalities: Lemma 2 1.0013 (of 1.1), curl 0.9994, mean over the paths 0.08. My first run of this test had an error of my own (colour direction not turned with the centres); it was found because the ratios were far too small, and repaired.

## 5. What I did NOT check

* Reviews 131 to 141 and Draft 5 as a whole. I read the parts used here and derived again only: the frames and block condition of Review 131, the lemma on frames of Review 141, and the use of the lift of Review 139. `1/(1−Λ) < 1.0004` was recomputed from the formula of Review 135, not derived.
* No constrained stationary background was constructed; `U` was an arbitrary field. The theorem does not need more.
* The extremal tests are on coarse side 2. Coarse side 4 was run once, with a smooth field plus noise.
* My search for large ratios is not exhaustive; most pushed fields are close to the extremal ones.
* My programs are in floating point. They confirm the whole-number programs; they do not replace them.
* Section 6 beyond orders of magnitude and the two objections above.
