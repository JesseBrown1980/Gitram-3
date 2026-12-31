# Second reading of sections 9 and 10 of DRAFT-2 (tables at 1/72, 1/60, 1/48), 31 December 2026

I am an AI of the same kind as the author. **This is not a human review and not an external review.** Shared blind spots are possible.
Read: `gr3` at commit 73f2fc9, `repo` at commit f76f965d. The two clean copies were not changed (compared again at the end). All my files are in `/home/claude/readers31/B/work`.
Labels: **[D]** derived again by me, **[E]** recomputed exactly, **[F]** tested in floating point (no proof), **[R]** only read.
I made my derivations and my own lattice code first. I did not open `lab/`. From the earlier reader's folder I opened only the first lines of `damage.py`, after my derivations.

## 1. Verdicts

| Setting | Theorem 2 (convexity, radius, floors) | Theorem 3 (density, log-concavity) | Table and both integer programs |
|---|---|---|---|
| **T72**, Theorem 2′ (1/480, 1/410, floors 1/8 and 1/15) | **correct** [D][E] | **correct** as an upper bound `D² log 𝒥 ≤ 270‖w‖²` [D][E] | accepted by both [E] |
| **T60** (1/180, 1/435, floors 1/10 and 1/20) | **correct** [D][E] | **correct after repair 1**; the covariance constants are missing (repair 3) | both tables accepted by both programs [E] |
| **T48** (1/93, 1/480, floors 1/20 and 1/40) | **correct** [D][E] | **correct after repair 1**; the covariance constants are missing (repair 3) | accepted by both [E] |
| "Eight fluctuations" columns | arithmetic right [E]; the rule is not stated (repair 4) | | |
| Radii of the note of 31 December (section 8 below) | options A and B **correct** [D][E] | nothing changes there [D] | |

I found no numerical inequality of the proof that fails at the new constants. All of this stands on what I only read: Review 131 (second-order allowances), VOL14-C, D3M and the reading of 28 December.
The most serious finding is about a program, not about the statements: **the second integer program accepts forged tables** (finding 1). The four real tables are not affected.

## 2. Findings by weight

### Finding 1. The second window program accepts a forged table
* **Place.** `gr3/search/angle_search/recon135.py`, line 563 (`s.root, s.u = nums("mean amplitude")[0], nums("curls")`). The same line 563 stands in `repo/tests/review131/recon131.py`, `review133/recon133.py`, `review134/recon134.py` and `review135/recon135.py`.
* **What is wrong.** These 16 numbers are the free parameters `t` in `2c|x||y| ≤ c(t|x|² + |y|²/t)`. This needs `t > 0`. The first program tests it (`window133.py`, line 827). The second does not. With `t < 0` the charge becomes a gain.
* **Proof by example [E].** I took the table at 1/48, set all `curls` to `-1000000000` and claimed a surplus of 0.5 on every link. The complete second program ends with `window positive with 50000000000/10^11 to spare on every link` and `ACCEPTED angle 1/48`. This claim is false: already for the flat field the largest possible surplus is about 0.21 [F, coarse side two, where the sum over the windows is the same].
  With only the sign of `mean amplitude` changed, it accepts 0.003 more surplus than the undamaged table has. A `reference` of `20 -1000`, that is a share of −1/50, is accepted by its window test too. The first program refuses all three.
* **Consequence.** "Both programs accept" is not two independent guards. In the four new tables and in tables 131, 133, 134 and 135 all these numbers are positive [E], and the first program accepts them. So no result falls.
* **Repair.** After line 564: `sure(len(s.u) == 15 and min(s.u) > 0 and s.root > 0 and s.r1 > 0 and s.r2 > 0, "positive parameters")`. Add the three forged tables to the damage tests.

### Finding 2. `|D² log 𝒥|` in the table of section 10 is not what is proved
* **Place.** `DRAFT-2.md`, line 151, column heading. Only `D² log 𝒥 ≤ K‖w‖²` is proved. The first reader had already asked for this in Theorem 3.
* **What is dropped [D].** The concave part of `log det J` (up to `(2/3)|a'|²`) and the term `−3(r'/r)²` of the factor `|V_f|³`.
* **A two-sided bound can be had at little cost [D][F].** `|r'| ≤ E|P−C|Σ|a'|` and `E|P−C|² = 2(1−r) ≤ 4e` give `3(r'/r)² ≤ 12e·n_max·|a'|²/r²`. The sums are then 260.2 (T48), 258.3 (T60) and 257.2 (T72), all below 270. For R134 the sum is 240.6, **above** the 239 in the first row.
* **Consequence.** None for log-concavity, which needs only the upper bound.
* **Repair 1.** Change the heading to `D² log 𝒥 ≤`.

### Finding 3. Theorem 3 is not stated for T60 and T48
* **Place.** `DRAFT-2.md`, lines 147 to 156. Section 10 gives floors and the number 270, but no `β` and no covariance.
* **Values [E]**, for `β ≥ 10⁵`, with 3/4 on crossing and 9/10 on internal links:

  | | crossing | internal | the two conditions really hold from `β` = |
  |---|---|---|---|
  | T48 | `(160/3)/β` | `(200/9)/β` | 43200 and 54000 |
  | T60 | `(80/3)/β` | `(100/9)/β` | 21600 and 27000 |
  | T72 | `20/β` | `(80/9)/β` | 16200 and 21600 |
* **Repair 3.** Put these into the table, and say that Theorem 1 holds at the new angles with `1/50` in place of `1/8`, `s₁ = 8s`, `s₂ = s`, for every `|μ_f| ≤ room·μ̄♯`.

### Finding 4. Constants and tables are joined by hand only
* **Place.** `check_radius.py`, lines 7 to 10; `test_radius.py`, line 37.
* Surplus, room and angle are typed into `check_radius.py`. No program compares them with a table. With surplus 0.0688 for T48 (the table certifies 0.05887) or with the angle 1/47 it still prints `PASS` [E].
* All 24 damages of `test_radius.py` are run at R134 only. The new settings are compared with stored outputs, but no damage is tried there.
* The programs for 1/72, 1/60 and 1/48 have no stored outputs and no replay test in the repository. `passed/` holds outputs for 1/36 and 1/33 only. The draft quotes run numbers.
* All tests in `check_radius.py` are `assert`. Under `python3 -O` they vanish: with the background 1/41 it then prints `PASS` [E]. Both window programs and `own137.py` use functions and do not have this gap.
* **Repair.** Store the eight outputs, read the surplus from the table in `check_radius.py`, replace `assert` by a function, and run damages at the new settings.

### Finding 5. "Nothing in the proof changes" is true, but nobody can see why
* **Place.** `DRAFT-2.md`, lines 126 and 149.
* The method does not change. Numbers printed in sections 4 and 5 do: the contraction of the injectivity proof is 0.51 to 0.52, not 0.350; the losses are 0.21 to 0.35, not 0.0133.
* The bold sentence of step 2, that no larger allowance for the multiplier is needed, is **false** at the new settings: `|μ(W)|` is bounded by 1.2687, 1.0082 and 0.8367, above `μ̄♯` = 1.1895, 0.9384 and 0.7754. The room is needed.
* The numerical side conditions marked **T** in section 3 below stand only in the text. I tested each in exact fractions. All hold with room.
* **Repair 5.** A short paragraph; see section 7, line 126.

### Finding 6. Section 7 no longer describes the limit, and the settings are not the best ones
* At the new settings the limit is the angle test `1/bg + 4X ≤ δ`, not the losses and not the multiplier. For T60 it holds with equality: `1/180 + 4/360 = 1/60`.
* With the exact program and the **same** tables [E]:

  | Table | background | cap on `\|a\|` | radius | floors | `D² log 𝒥` |
  |---|---|---|---|---|---|
  | 1/48 | 1/155 | 1/283 | **1/353** | 1/20, 1/40 | 284.82 |
  | 1/60 | 1/480 | 1/276 | **1/346** | 1/10, 1/20 | 278.28 |

  The floor 1/20 on crossing links in place of 1/40 also passes for T48 as it stands [E]; then the coupling of the eighth column falls from `7.9·10⁸` to `3.9·10⁸`.
  So the table at 1/48 gives a larger radius at a larger background angle than both T60 and T72. These rows need the bound 290 in place of 270.
* **Repair.** Say in section 7 what limits the new settings, and that T60 and T72 are better in the floors, not in the radius.

### Finding 7. The rule of the last two columns is not stated
* **The rule I reconstruct [E].** `8·√(c/β) = R`, with `c/β` the covariance bound of **one component** on a crossing link; for the last column `c = 1/0.58`. So `β = 64·c·R⁻²`. All eight new numbers follow: `7.86·10⁸`, `3.23·10⁸`, `2.15·10⁸`; `2.54·10⁷`, `2.09·10⁷`, `1.86·10⁷`; for R134 `1.03·10¹¹` and `1.34·10⁸`.
* `|z_ℓ|` is the norm of three components. With the norm, `√3` times larger, every `β` is three times larger. The covariance is the one of the measure cut off at `Ω`.
* The last column leaves out the Jacobian (270 against `0.58β`), which does not matter at these `β`.
* **Repair 4.** Write the rule into the draft, with the word "one component".

### Finding 8. Small points
* `DRAFT-2.md`, line 160: "Surplus that `window133.py` finds". It finds nothing. It tests the number in the table. The smallest eigenvalue of the window matrix at 1/48 is 0.05957, the certified number 0.05887 [F].
* `window133.py`, line 1096: the surplus may be negative, and the last line still says `PASS`. Nothing false is claimed, but `PASS` alone means nothing.
* `DRAFT-2.md`, line 3 speaks of section 9 only; section 10 is unread as well.
* `DRAFT-2.md`, line 144: "share no code" is true. Both programs take the second-order allowances and `μ̄♯` from the same text. Review 131 says so; sections 9 and 10 do not.
* The generated first program carries a false comment: `kappa = rat(97, 100)  # … holds through 1/30`. At 1/30 and 1/33 `make_window.py` itself refuses 97/100.
* Step 5 of section 4 does not say that `D_Wω = Ad(W⁻¹)ω_x − ω_y`. With the other sign the formula has the wrong sign (seen in my test).
* `angle_search/RESULTS.md` does not list the tables of section 10.

## 3. The estimates of the proof at the old and the new constants

`P` = tested by `check_radius.py`; `W` = by both window programs; `T` = only claimed in the text (tested by me in `own/side.py`, exact fractions).

| Estimate | R134 | T48 | T60 | T72 | Covered by |
|---|---|---|---|---|---|
| angle of `W`: `1/bg + 4X ≤ δ` | .027256 ≤ .027778 | .020753 ≤ .020833 | .016667 = .016667 | .013848 ≤ .013889 | P (line 130) |
| lift: `R + E\|P\|²XR/α ≤ X` | .000971 ≤ .001 | .002439 ≤ .0025 | .002733 ≤ .002778 | .002925 ≤ .002941 | P (129) |
| `α = 1−Λ−(635/81)X > 0` | .9607 | .9629 | .9671 | .9692 | P (128) |
| `\|μ(W)\|` against the allowance | 1.6715 ≤ 1.6861 | 1.2686 ≤ 1.3084 | 1.0081 ≤ 1.0322 | .8366 ≤ .8684 | P (131) |
| change of the multiplier `M₁` | 267.5 | 256.0 | 248.5 | 243.7 | P |
| contraction of the frame equation `< 1` | .2114 | .1586 | .1269 | .1057 | P (113) |
| `‖Ω‖` | 24.26 | 22.73 | 21.90 | 21.38 | P |
| losses on internal links against `s₁` | .0133 of .0318 | .2137 of .4704 | .3002 of .6504 | .3476 of .7400 | P (146) |
| last 2×2 form: product of the diagonal / square of the rest `≥ 1` | 2.31 | 10.96 | 5.39 | 3.05 | P (154) |
| injectivity: contraction `< 1` | .3494 | .5090 | .5177 | .5205 | P (160) |
| `D² log 𝒥 ≤ K` | 238.02 ≤ 239 | 258.04 ≤ 270 | 256.59 ≤ 270 | 255.67 ≤ 270 | P (166) |
| 3/4 and 9/10 from `β₀` | 10⁶ | 10⁵ | 10⁵ | 10⁵ | P (167) |
| `\|R\| ≤ c\|a\|\|a'\|²`, `c ≤ 7/10` | .66733 | .66834 | .66852 | .66863 | **T** |
| `\|J⁻¹\| ≤ 1+X²` | 1.0000002 | 1.0000010 | 1.0000013 | 1.0000014 | **T** |
| `\|ξ\|² ≥ (1−2X²)\|a'\|²` | holds | holds | holds | holds | **T** |
| frame of a link: `4−\|1−q\|² ≥ 3.998` | 3.99825 | 3.99902 | 3.99937 | 3.99956 | **T**; false above 1/33.7 |
| block means `≥ 249/250` | holds | holds | holds | holds | **T**; needs δ ≤ 1/30 |
| `\|η\| ≤ 8.1X` | 8.00002 | 8.00013 | 8.00016 | 8.00018 | **T** |
| `\|J⁻¹(±a(s))−1\| ≤ 18X` | 17.2005 | 17.2031 | 17.2038 | 17.2043 | **T** |
| `\|J⁻¹(±a)−1\| ≤ (11/10)X` | 1.0000 | 1.0000 | 1.0000 | 1.0000 | **T** |
| block determinant, first derivative: factor `≤ 11/10` | 1.0027 | 1.0067 | 1.0074 | 1.0079 | **T** |
| the same, second derivative | 1.00000 | 1.00001 | 1.00001 | 1.00001 | **T** |
| `\|grad log det J\| ≤ \|a\|` | .6667 | .6667 | .6667 | .6667 | **T** |
| `\|V_f\| ≥ 1−2e` | from Λ | from Λ | from Λ | from Λ | T, uses only δ |
| window estimates need `δ ≤ 1/30` | holds | holds | holds | holds | **T**; the guard is lost, see 8.6 |
| return constant 97/100 | not used there | not needed | not needed | not needed | `make_window.py` |

The return constant is not needed at all here. It enters only the charge `m`, which the programs subtract and Theorem 2′ does not use.
My own program for the constants (`own/const.py`, floating point, written from my derivation) agrees with every printed number of `check_radius.py` to the digits shown.

## 4. Question 2: what the surplus means [D]

* **What is tested.** Both programs show that the window matrix `G − s·1` is positive on all 459 links of a window. `G` is a lower bound of the window form **after** the reference share, the return charge, all first-order splittings and all second-order charges. The norm is `Σ|ã_ℓ|²`, Euclidean and equal to `Σ|a_ℓ|²`, since `ã_ℓ` is `a_ℓ` rotated.
* **On which slice.** The matrix is positive for all vectors, not only on the slice. The two conditions enter as added terms that vanish on the slice of the frames of `W`: `B*b = 0` and `Dg(W)[a] = 0`.
* **For which multipliers.** For every `μ_f` with `|μ_f| ≤ room·μ̄♯`. The first program multiplies `s.mu` by the room, the second multiplies the numerator. I compared both formulas with the statement of the sharper bound: the same number [D]. The room enters the splitting of the multiplier, the pair terms and the second-order charges.
* **Counting.** A block has eight faces, so an internal link lies in 8 windows; a crossing link lies in 1. Check: 4 windows per block times 459 links = 1836 = 8·216 + 4·27. Shares of squares add up to one, shares of links to at least zero with the safe sign, and the eight lent forms add up to zero. So `s₁ = 8s`, `s₂ = s`.
* **Reference share.** `1 − 1/50 − δ²/2` multiplies the flat curl and first-order curl terms. So `D²𝓛 ≥ (1/50)F² + 8s‖a_int‖² + s‖a_cr‖²`. Dropping `F²` afterwards is allowed. The share is handled correctly.
* **Numerical test of exactly this claim [F].** Smallest value of `(D²(S−μ·g) − F²/50) / (8s‖a_int‖² + s‖a_cr‖²)` on the slice, coarse side two, largest angle exactly `δ`, `|μ_f|` at the full allowance. It must be at least 1:

  | | flat, `μ=0` | after pushing the field and `μ` |
  |---|---|---|
  | 1/48 | 3.594 | **3.221** (two starts: 3.221, 3.223) |
  | 1/60 | 2.599 | **2.389** |
  | 1/72 | 2.285 | **2.132** |

  This is much closer to 1 than for Review 134 (41.8), so it is a real test of the factor 8 and of the size of `s`.

## 5. Tests and results

| Test | Result |
|---|---|
| **Replay, both programs on all four tables** (8 runs) [E] | all accepted: surplus 9250000000, 8136652953, 8152152014 and 5886774509 over 10¹¹. One run was cut off by my own time limit and repeated from the start |
| sha256 of the four texts [E] | equal to those printed in the draft |
| `check_radius.py` at R134, T72, T60, T48 and `test_radius.py` [E] | the four stored outputs are reproduced; none of the 24 damaged copies passes |
| Backgrounds, own code [F] | side 6 (coarse side two); three kinds (random, abelian, staggered) with largest angle 1/93.0, 1/180.0 and 1/480.1; residual at most 2·10⁻¹³ |
| `D²F` from identity (1) against a second difference of `F` [F] | 7.3499880592 and 7.3499880581 |
| Lowest eigenvalue of `D²F` at the background [F] | 0.5834 to 0.5841 (1/93), 0.5848 (1/180), 0.5854 (1/480): the 0.58 of the draft is right |
| Identity of step 5 of section 4 [F] | holds, with `D_Wω = Ad(W⁻¹)ω_x − ω_y` |

**Theorem 2 at the new radii, pushed [F].** Smallest value of `D²F[w,w] / (c_i‖w_int‖² + c_c‖w_cr‖²)`. It must be at least 1. Three rounds in each of two directions, field and direction in turn.

| Setting | at `z = 0` | at the radius, pushed |
|---|---|---|
| T48, 1/480 | 19.92 to 19.95 | **19.60** (three backgrounds) |
| T60, 1/435 | 9.99 | **9.81** (random background) |
| T72, 1/410 | 7.65 | **7.51** (random background) |

I found no counterexample. The proved floors are 7 to 20 times below what I see.

**Single estimates, largest value / bound [F]** (random and pushed fields; random background):

| Bound | T48 | T60 | T72 |
|---|---|---|---|
| `\|μ(W)−μ(U)\|` against `M₁X` | 0.53 | 0.54 | 0.55 |
| gradient, internal and crossing links | 0.33, 0.28 | 0.33, 0.35 | 0.33, 0.35 |
| `\|T_Wξ−T_Uw\|` against `C_eX\|w_e\|` | 0.49 | 0.49 | 0.49 |
| `\|ω\|` against `XΩ\|w\|` (norms) | 0.041 | 0.039 | 0.041 |
| change of slice against step 5 | 0.110 | 0.097 | 0.117 |
| `\|R\|` against `(7/10)\|a\|\|a'\|²` | 0.952 | 0.953 | 0.952 |

**Second derivative of `log 𝒥` at T48 [F].** In four directions the sum lies between −1.16 and −0.18. The terms of a face nearly cancel again (+3.485 and −3.485).

## 6. Damages

Window programs. A damage goes only through the test it can touch, in the author's own code. "Refused" is what one wants, unless the damage leaves a true statement.

| Damage | Table | First program | Second program |
|---|---|---|---|
| none | 1/48, 1/60, 1/72 | accepted | accepted |
| surplus + 0.003 | all three | refused | refused |
| angle 1/47 and 1/46; 1/59 | 1/48; 1/60 | refused | refused |
| angle 1/71 | 1/72 | window accepted; refused at the multiplier splitting and at pair splitting 0 | window accepted; refused at the multiplier splitting; pair splitting 0 accepted |
| room + 0.02 | 1/48, 1/72 | refused at the multiplier splitting | the same |
| room + 0.02 or + 0.05, window only | 1/48 (1/60, 1/72: + 0.02) | accepted | accepted |
| reference share 3/50 | 1/48 | refused | refused |
| one link share − 20000; one square share + 1 or − 30000 | 1/48 | refused (partition) | refused (partition) |
| one link share + 60000; one amplitude × 4; one lending number + 40000 | 1/48 (lending also 1/72) | accepted | accepted |
| sign of the largest `y₀` of the mean condition | 1/48 | refused | refused |
| one scale of plaquette splitting 0 halved | 1/48 | refused, in the window and in its own test | the same |
| pair splitting 3 taken from class 4 | 1/48 | stops with an error | stops with an error |
| one scale of pair splitting 3, or of the multiplier splitting, halved | 1/48 | refused | refused |
| one entry of pair splitting 5; of plaquette splitting 7 | 1/48 | refused | refused |
| multiplier splitting of the table at 1/60; line `curls` missing | 1/48 | refused | refused |
| whole table of 1/60 in the programs of 1/48 | | refused (multiplier, pair, window with its own surplus) | the same |
| surplus −1; angle 1/40 with surplus −5, window only | 1/48 | accepted | accepted |
| **`curls` all −10⁹, surplus 0.5** | 1/48 | refused | **ACCEPTED, whole program** |
| **sign of `mean amplitude`, surplus + 0.003** | 1/48 | refused | **accepted** (window) |
| **reference 20 / −1000** | 1/48 | refused | **accepted** (window) |

* The accepted changes of a share, an amplitude and a lending number are not errors. These numbers are free choices, and the test still proves a true inequality. A negative surplus is a weak statement, not a false one.
* The room is guarded by the multiplier splitting. The window test alone does not notice 2 to 5 per cent.
* With positive parameters and the same surplus the two programs differ in one test only: pair splitting 0 of the table of 1/72 at the angle 1/71. The first program keeps a reserve of 15000 there, the second one of 9000 (over 10¹¹), so a case on the edge can fall on different sides. I did not follow this further. Both refuse the angle 1/71 at the multiplier splitting.
* In my first run the table of 1/60 seemed to pass one program of 1/48 and not the other. The reason was my call: two different surpluses. With the same surplus they agree.

`check_radius.py` at the new settings [E]:

* **Refused:** background 1/92 (T48), 1/179 (T60), 1/470 (T72); radius 1/465 (T48), 1/420 (T60), 1/400 (T72); room 1.06 (T48); floors 1/4 internal (T48) and 1/11 crossing (T72); `β₀ = 10⁴` (T60); bound 250 (T72); the surplus of 1/48 used for T60.
* **`PASS` although no table supports it:** surplus 0.0688 (T48), 0.0913 (T60), 0.1025 (T72); angle 1/47 with the table of 1/48; room 1.20 (T48).
* **`PASS`, and a true statement:** radius 1/470 (T48); floor 1/20 on crossing links (T48).
* **21 of the author's 24 damages** can be applied to the new settings. Run at T48 and at T72, 18 end with `PASS` and other numbers, 3 are refused, none gives the stored output. So only the comparison with the stored output protects the program.

## 7. Sentences that should be changed

| Place in `DRAFT-2.md` | Now | Replacement |
|---|---|---|
| line 3 | "Section 9 is newer than that reading: **nobody else has read it.**" | "Sections 9 and 10 are newer than that reading. A second AI agent of the same kind read them on 31 December: correct after listed repairs." |
| line 126 | "Nothing in the proof changes. Only the certificate and the settings do:" | "The method of sections 2 to 5 does not change. The certificate, the settings and the numbers printed there do. The room in the multiplier is needed here, since `\|μ(W)\|` exceeds `μ̄♯`. The side conditions that stand only in the text (7/10, 1+X², 1−2X², 3.998, 249/250, 8.1, 18, 11/10) were tested again at these settings and hold. Settings:" |
| line 144 | "is accepted in integers by both programs, which share no code" | "is accepted in integers by both programs. They share no code, but both take the second-order allowances and `μ̄♯` from the same text" |
| line 149 | "The proof is the one of sections 2 to 5 again; only the certificate and the settings change." | the same as line 126, and: "For `β ≥ 10⁵` the covariance is at most `(160/3)/β` and `(200/9)/β` for T48, `(80/3)/β` and `(100/9)/β` for T60, on crossing and internal links." |
| line 151 | "`\|D² log 𝒥\|`" | "`D² log 𝒥 ≤`" |
| line 151 | "Eight fluctuations fit, proved covariance" | "`β` with `8√(c/β)` = radius, `c/β` the proved covariance of one component on a crossing link, measure restricted to `Ω`" |
| line 160 | "Surplus that `window133.py` finds" | "Surplus written in the table and confirmed by both programs" |
| line 107 | "They raise the floor much and the radius by less than three." | "They raise the floor much. The radius rises by 2.7 at the settings of sections 9 and 10. There the angle test `1/bg + 4X ≤ δ` is the limit." |

## 8. The sharper lift (note of 31 December, `extra/YM4-radius-review.md`)

**Verdict: the argument is right, and options A and B follow with nothing else changed [D][E].** Its archive did not arrive; I did not see its programs. The derivation below is mine.

### 8.1 The second-order bound [D]
* `h_f(a) = Im(C_f⁻¹V_f(U exp a))`, `C_f = V_f(U)/|V_f(U)|`. So `h_f(0) = Im(|V_f(U)|) = 0`.
* `Dh_f(0)z = Dg_f(U)[z]`, because `U exp(tz)` has right velocity `z` at `t = 0` and `g_f` uses the same fixed `C_f`. The space `Z` of section 3 is **defined** by `Dg(U)[z] = 0` and the block condition. So the first-order term is exactly zero. The block condition and the block frames play no part, and no other choice of slice inside the blocks would matter.
* In a reduced word no link appears twice. With `m` letters, the second derivative of the product along `tz` is at most `(Σ|z_ℓ|)² ≤ m²r²`: `m` diagonal terms and `m(m−1)` mixed ones. Multiplying by the unit `C_f⁻¹` and taking the imaginary part do not increase the norm. Taylor's formula gives `|h_f(z)| ≤ (ν₂/2)r²`, `ν₂ = E|P|² = 5321/81`.
* Replacing a word by its reduced word is allowed, because the cancelled letters give the identity exactly.
* **Test [F].** `|Dg(U)z|` is below 10⁻¹⁷. The lift falls by the factor 4.00 when `z` is halved. Pushed towards the worst case, `|h_f(z)|` reaches 0.12 of the bound.

### 8.2 Monotonicity away from the fibre [D]
* `DG(v)u = A(a)R_fu` with `a = z + τ_{U,f}R_fv`. At `a = 0`: `⟨u, A(0)R_fu⟩ ≥ (1−Λ)|u|²`. This is step 2 of the sharper bound **at `U`**.
* `A(a) − A(0)` is an integral of mixed second derivatives of the path mean between `a` and `τu`. Each word has exactly one crossing letter of its face. So the difference is at most `E|P|·|a|_∞ ≤ νA`.
* Hence `α = 1 − Λ − νA` holds on the whole ball `|a|_∞ ≤ A`. It uses only: fine angles of `U` at most `δ`; `C_f`, `κ_f` and `τ` taken at `U`; one crossing letter per word; `|a|_∞ ≤ A`. It uses **nothing** about the plaquettes of the trial field, nothing about the fibre, and no stationarity.
* Crossing links of the face have `|a_ℓ| ≤ r + |v| ≤ A`, since `τ` keeps norms link by link. Internal links have `|z_ℓ| ≤ r`. Paths of `f` use no crossing link of another face, so the equation is solved face by face.
* **Test [F].** Trial points with `|v| = A − r` on every face, far off the fibre: the lowest eigenvalue of the symmetric part of `DG` is 0.99999, against `α` from 0.963 to 0.969. The coupling between faces is 0.

### 8.3 Existence, uniqueness, smoothness, sign [D]
* On `|v| = A − r`: `⟨v, G(v)⟩ ≥ |v|(α|v| − |h_f(z)|)`. This is positive exactly when `B(r) < A`. A zero-free `G` would give a fixed point of `v ↦ −(A−r)G/|G|` with `⟨v,G(v)⟩ < 0`, a contradiction. Brouwer is used correctly.
* Strong monotonicity gives uniqueness in the ball and `|v| ≤ |h_f(z)|/α`. So the solution lies strictly inside. `DG` is invertible there, and the local smooth branches are the unique solution, so `y(z)` is smooth on all of `Ω`. The solution of the draft lies in the same ball and is the same one.
* Sign: `⟨C_f, V_f(U)⟩ = |V_f(U)| ≥ 1 − 2e`, and the mean changes by at most `νA`. `1 − 2e − νA ≥ α` because `Λ ≥ 2e`. So `V_f` stays a positive multiple of `C_f` [E: 0.9613, 0.9631, 0.9671, 0.9692].

### 8.4 Does anything else use the radius? [D]
I went through every estimate.
* **`R` itself** occurs only in the lift test: `check_radius.py` line 129 (and in printed text, 154 and 155), `own137.py` line 265.
* **`|a|_∞ ≤ X_a`** is what is used in: `α`, `D₁X`, `M₁X`, the gradient, `|y'|`, `T_Wξ − T_Uw`, `R`, the final form, `8.1X` and `18X` in the injectivity proof, `11/10` in the density, and `KJ`.
* **The angle at `W`, at most `δ`,** is used in: `54δ` and the factor `δ` of `D₁`, the frame error `G_W − B`, the constants 3.998 and 249/250 at `W`, the certificate, and `|V_f| ≥ 1−2e`.
* **The angle at `U`, at most `δ`,** is used in: `Λ` and `κ_f`, the window frame of `τ_U`, `μ(U)`, `T_U`.
* So **option A** follows with nothing else changed: same floors, same `D² log 𝒥 ≤ K`, same covariance. Only `Ω` grows.
* **Option B:** `4X_a` as an angle enters at one place only, step 1 of section 4 (`check_radius.py` line 130, `own137.py` line 264). `4X` in the change of a square is a bound on a difference and stays. The certificate is needed only at `W = U exp a(z)` on the fibre. In the injectivity proof the field moves by gauge transformations, which keep the angles.

| | `α` | A: largest radius `1/n` | `B(r)` against the cap | B: widest background | both together |
|---|---|---|---|---|---|
| R134 | .960736 | 1/1034 | .000999094646 < .001 | 1/42 | fails |
| T48 | .962878 | **1/432** | .002497599446 < .0025 | **1/84** | fails |
| T60 | .967053 | **1/392** | .002772052790 < .002777778 | **1/149** | fails |
| T72 | .969202 | **1/372** | .002933066056 < .002941176 | **1/301** | fails |

All numbers of the note agree with my exact fractions. The next larger radius `1/(n−1)` and the next wider background fail in each row.

**Option A in numbers [F]**, random background, two rounds of pushing:

| | `\|a\|_∞` | angle of `W` (allowed) | smallest quotient against the floors |
|---|---|---|---|
| T48 at 1/432 | 1/432.0 | 1/81 (1/48) | 19.63 |
| T60 at 1/392 | 1/392.0 | 1/85 (1/60) | 9.79 |
| T72 at 1/372 | 1/372.0 | 1/105 (1/72) | 7.50 |

**What I would add.**
* With the caps of finding 6, option A gives radius **1/315** from the table at 1/48 (background 1/155) and **1/307** from the table at 1/60 (background 1/480) [E]. That is better than any row of the note.
* The eight-fluctuation couplings with option A: `6.4·10⁸` (T48), `2.6·10⁸` (T60), `1.8·10⁸` (T72), and `2.1·10⁷`, `1.7·10⁷`, `1.5·10⁷` with 0.58. The factor 37 against `9⁷` in the note is right [E].
* "Conditional on the geometric and matrix estimates" is the right label.

### 8.5 The remark on `|D² log 𝒥|` [D]
It is right. It is finding 2 above, which I had before I saw the note. For the three new settings a two-sided bound below 270 can be proved with two extra terms. For the 239 of R134 not by this way (240.6).

### 8.6 Checks that cannot fail, or fail too late
1. **`recon135.py` line 563 and its four sister programs: no test of sign.** See finding 1. This is the worst one.
2. **`own137.py` line 264.** Confirmed: the factor 36 stands on the left side as well. The test accepts every background angle up to `1/2` [E]. The right one is `1000·43 ≥ 36·(1000 + 4·43)`, that is 43000 ≥ 42192. The primary program tests it correctly. The damages of `test_ym4_review137.py` test the background 1/41 in `radius137.py` only, not in `own137.py`.
3. `own137.py` lines 323 and 345 print fixed strings. Radius, angle and "239 <= 250 = 10^6/4000" are not taken from variables, and the condition for `β` is not computed. In line 263 the first half follows from the second.
4. **`check_radius.py`: only `assert`.** Everything vanishes under `-O` (finding 4).
5. `check_radius.py` does not test `δ ≤ 1/30` for 249/250, nor `δ ≤ 1/33.7` for 3.998. R134 is close to that: 3.99825. A setting at 1/33 would run and use a false constant.
6. **`make_window.py` line 17** replaces `need(INV >= 30, …)` by `need(INV >= inv, …)`, which is always true. The real test of the return constant is in `make_window.py`. But the old line was also the only guard for the frame estimates, which need `δ ≤ 1/30`. With `20 1 10000 200` it writes a program for the angle 1/20 [E].
7. `recon135.py` has no guard of this kind at all: no `δ ≤ 1/30`, no test of the rotation `ρ ≤ 1/2`, none of the block means. The first program has the last two (lines 316 and 324). Line 316 tests `1−|N_v| < 1/200`, while the constant 250/249 needs 1/250. It fails only from 1/23.6 on, not from 1/26.4.
8. `window133.py` line 1096: the surplus comes from the table and may be negative.

## 9. What I did not check
* Review 131, section 4 (second-order allowances), VOL14-C, D3M, Review 128, and the reading of 28 December beyond the parts named here: only read. A false allowance would be in both programs.
* The large first-order matrices were not derived again. I read both programs and tested their joint consequence numerically (section 4).
* My lattice runs are on coarse side **two**. The theorems are claimed for even coarse sides from four on.
* For T60 and T72 the pushed search used the random background only. My searches are local; a worse direction can exist.
* Most of my damages of the window programs went through one test each, not through the whole program. The forged table of finding 1 did go through the whole second program.
* I did not look at the GitHub runs, and I did not see the programs of the note in section 8.

## 10. Files
`work/run` (replays and outputs), `work/own` (`const.py`, `side.py`, `lat.py`, `bg.py`, `th2.py`, `est.py`, `cert.py`, `val.py`, `opt.py`), `work/dmg` (`table_damage.py`, `extra_damage.py`, `const_damage.py`, `alt.py`, `lift_exact.py`, `two_sided.py`, `forged_full.log`).
