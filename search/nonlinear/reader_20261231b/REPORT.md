# Second reading of DRAFT-3 (a convex set cut out by links and squares, beta = 9^7), 31 December 2026

I am an AI of the same kind as the author. **This is not a human review and not an external review.** Shared blind spots are possible.
Labels: **[D]** derived again by me, **[E]** recomputed exactly (whole numbers), **[F]** tested in floating point (no proof), **[R]** only read.
I derived sections 2 to 7 before I opened `kappa.py`, `check_set.py` or the lattice tools. The two folders `gr3` and `repo` were not changed. My programs are in `work/own`, replays in `work/run`.

## 1. Verdicts

| Part | Verdict |
|---|---|
| **Theorem (a)** convex, only stationary point, injective, `K < 380` | **correct** [D][E], if the hypothesis "coarse side even, at least four" is added (finding 2) |
| **Theorem (b)** the constants `c_l`, `c_p` | **correct** [D][E]. Every printed number reproduced |
| **Theorem (c)** log-concave, standard deviations, tail | **correct** [D] as a statement about the measure cut off at `Omega`, for one component |
| Section 2 (field at a point of `Omega`, multiplier, gradient) | correct [D]. The estimates for one square are sharp [F] |
| Section 3 (window certificate, free `F_p^2`) | correct [D], against the text of Review 131 and both window programs; tested with the real matrices [F] |
| Section 4 (estimate (3), form (4)) | correct [D][E] |
| Section 5, 6 (one link, one square) | correct [D][E]. Section 6 is wasteful for corners (finding 5) |
| Section 7 (density, injectivity) | correct [D][E] |
| Section 8 (numbers) | correct [E]; the replay is not fully described (finding 1) |
| `kappa.py`, `check_set.py` | compute what the draft says; all roundings go the safe way [E][R]. They do not know which table they use (finding 1) |
| New table, section 11 (later addition) | conclusion holds [E][F], see section 9 |

**I found no false estimate and no counterexample.** No correction below changes a constant of the theorem, so the margin of half a per cent is not used up.
All of this stands on what I did not derive again: the second-order allowances of Review 131, VOL14-C, D3M, Review 128.

## 2. Findings, by weight

### Finding 1. A wrong input is accepted: nothing ties the window constants to the table [E]
* **Place.** `kappa.py` lines 77 to 84, `check_set.py` lines 402 to 414; the same in `own_kappa.py` and `own_set.py`. Section 8 of the draft.
* **What is wrong.** The file of `kappa.py` holds only the budgets. It does not hold the digest of the table, the angle, the room of the multiplier, or whether the splittings were tested. Angle and room are typed by hand into `check_set.py`.
* **A false PASS.** With the constants of the new table (room 960) and the typed room 1120, the settings `480 171 171 900 75 4782969` print `PASS`. The bound of `|mu(W)|` there is 0.747417. The table covers only 0.744341. With the typed room 960 the same settings are refused.
* Also accepted: all constants times 0.9; the line `budgets|700 300` with the constants of 600; the typed room 1.5.
* `kappa.py` does not test the splittings. It says so. But no test in the folder checks that they were tested, and no test replays `kappa.py`.
* The window program for the table is `window139.py` with `rat(11, 10)` replaced by `rat(28, 25)`. The draft does not say this. (The later README does.)
* **Consequence at 9^7: none for the stored files.** I ran the full first window program at 1/72 with room 28/25: PASS, surplus 9250000000. `kappa.py` then gives the stored file byte for byte.
* **Repair.** Write the sha256 of the table, the angle, the room and the budgets into the file; let `check_set.py` read them and not take them as arguments. Print the sha256 of the constants file (mine: `55f2e5c6...2398`).

### Finding 2. Hypotheses and limits that the statement does not name [D]
* **Coarse side even and at least four.** Reviews 131 and 137 need it. The draft only says "notation as there". It belongs in section 1.
* **`U` is assumed.** That a constrained stationary background with angles at most 1/480 exists for the coarse fields that matter is not shown. Coarse fields for which it does not exist are not treated. "What this is not" does not mention the coarse side.
* **One component.** `|z_l| <= R` and `|Phi_p| <= r` bound the norm of three components. The theorem bounds one component. For the norm the root mean square is up to `sqrt(3)` times larger. Eight then becomes 4.6.
* **All links together.** Nothing is said about the probability that some link or square is large. That needs the mean, and a union over the volume.
* The mean, the mass outside the set and the second step are mentioned already. That is right, and the mean is the most important one: without it the tail bound says nothing about the distance to the boundary of `Omega`.
* **Consequence.** The theorem stays. The title and section 0 claim too much; see section 7.

### Finding 3. The checks of the program do not guard it [E]
* `damage_set.py` compares with the stored output. I tried 18 damages that the author did not try. **7 give the same output.** They are: each of the four main `need` tests replaced by `True` (angles, multiplier, 2x2 form, final test); the eleven conditions not tested; a wrong constant in the condition "turn"; `longest = X` in the condition "frame along the path".
* 10 of the other 11 end with `PASS` and other numbers. One is refused.
* **Repair.** Add a few settings that must be refused, one for each guard, to the replay. Print the left and right sides of the eleven conditions.

### Finding 4. Small wrong or loose sentences [F]
* Section 0 (ii), "ten times better": for the matrix `G` the inverse of the lowest eigenvalue is 10.50, the largest entry of the inverse on a crossing link is 1.72. That is a factor 6.1. With the budgets kept back it is 2.48, a factor 4.2.
* Section 4, "a factor of about 60 instead of 10.2": the norm of the map to `|omega_x|+|omega_y|` is 67.3; `q` is 10.143.
* Section 6, "`|xi^_l|_T <= sqrt(k_l)` by (1)": it needs (4) with the `Q` of that link.
* Section 8 prints 0.005609, the stored output 0.005608. The draft used the rounded `c`.

### Finding 5. Not an error: the corner constant can be much smaller [D][F]
* Section 6 adds the four lifts `Y4 = 0.414` to `F_p`. Section 5 does better for links: one Cauchy-Schwarz with (4). The same works here, since `T >= F_p^2 + f_i|w_int|^2 + f_c|w_cr|^2`:
  `|Phi_p(w)| <= sqrt(1 + |row|^2) sqrt(T) + (8X + 4/B)(sqrt(c_cr) + Y') sqrt(T)`, where `row` holds the four lifts and `omega_c`, weighted with `1/f`.
* **The corner constant falls from 2.350 to 1.435.** The largest square constant is then the face, 1.868 (1.721 with finding 6).
* With the **old** table and `R = 1/170`, `r = 1/200`, budgets 500 and 250, floors 600 and 50, my formulas give 0.9635 of the allowed value for links and 0.955 for squares. So 3.6 and 4.5 per cent of room without a new table. This is floating point; it needs the exact program.

### Finding 6. Not an error: other reserves [D][F]
* The frames of `W` see only squares inside blocks and at faces. So their angle is `theta_f = 0.00785`, not `delta = 0.01389`. This gives `c` at a face 1.573 in place of 1.721 (my sum), and little for links.
* For squares inside a block the program bounds `|xi^_l|` with one window. With the eight windows the constant is 0.995, not 1.849.
* Internal links have `|a| <= R`, not `X`. At most three of the six squares at a crossing link are corners.

## 3. The estimates one by one

| Estimate | My derivation | Largest value / bound found [F] |
|---|---|---|
| angle of a square: `\|Phi_p(a)\| + 2X^2` | right: two carried terms, `4tX^2`, integrated | 0.99998 (sharp) |
| `\|Phi_p\|` is exactly the variation of the loop read from `x` | right, no error term | equal to 1e-15 |
| lift part, no / two / four crossing links: `0`, `5 D_B Y`, `4Y` | right. The two side links have equal deviation, so `min` plays no role, and the choice of the corner costs nothing | whole angle 0.76 (face), 0.56 (corner) |
| another corner: `4X/B` | right. It must be shown for the difference `Im W_c - Im U_c` (conjugation by at most two links), as the draft does. Along the path the angle is larger than `1/B` | 0.99997 (sharp) |
| whole change of a square, any corner | right | 0.991 (one square), 0.971 (lattice), corner 0.53 |
| `1/B` in `Lambda`, `D_B`, `mu(U)`, `alpha` | legitimate: `kappa_f`, `tau`, `C_f`, reference values belong to `U`. The angle `delta` (or `theta_f`) is needed for `G_W - B`, the window frame of `W`, the certificate and `\|omega_c\|` | |
| lift `Y` | right (Review 139 lemma, cap `X`) | 0.097 |
| `\|mu(W)\|`, `\|mu(W)-mu(U)\|` | right: 54 corners, 54 pairs, `J - 1` gives `X/B` and two of the four `X` | 0.42 and 0.48 |
| gradient `gamma_l` | right. An internal link is in no corner square | 0.43 internal, 0.51 crossing |
| corner squares: `D^2S_p >= F_p^2 - (th+2th^2) sum\|a\|^2` | the charge is in `G` once for each corner square at a link, in both programs; `F_p^2` is used nowhere | lowest eigenvalue is 0.9865 of the charge at 1/72 |
| (1), (2) and the lending terms | right: (1) is a matrix inequality for every vector. The lending terms cancel in the sum over windows before (1) is applied | see section 5 |
| (3), projection | right: `B w = -P(e + (G_W-B)w)`. `q = 9.030 + 1.113 = 10.143` | 0.10 |
| entrywise `\|T_W xi - T_U w\|`, `\|omega\|`, `\|G_W-B\|` | right | 0.47, 0.13, 0.41 |
| form (4) | right: loss of first order on internal links by (3), crossing links with `sqrt 2`, `w_cr` from `a'_cr` | |
| section 6 step 1, `2/B` for each link | right | 1.00000 (sharp) |
| step 3, factors 3, 1, 1, 3 | right. 3 for the links next to the corner. A link run backwards gives `J(-a)`, so the factor stays 1 at its end | 0.99998 (sharp) |
| step 4, `2 delta \|omega_c\|` | right | 0.99997 (sharp) |
| frame losses `(d_i + 2d_j)`, `d_j` | right [D] | |
| four faces of a corner; eight windows | right: each of the four blocks sees two faces | |
| section 7: constant speed | right: the speed is `\|Ad(e^{-a})eta_x - eta_y\|`, independent of `s`. The path stays below `9.1X = 0.065`, so the logarithm is defined and ends at `a~` | |
| mean `X + v/4 <= 5.05X` | right, from both ends | |
| part (c) | right: on `Z` the number `<grad f, H^-1 grad f>` is the supremum over `w` in `Z` that (b) bounds. The tilt by `e^{sf}` does not change `H` | |
| `Omega` convex, 0 inside, lift smooth on `Omega` | right | |

## 4. Own recomputation

`work/own/const.py`, `cc.py`, `cc2.py`, `dens.py`, floating point, written from my derivation.

| | draft | mine |
|---|---|---|
| `X`; angles | 0.007086; 0.007847, 0.012648 | 0.0070860; 0.0078461, 0.0126479 |
| multiplier, its change, allowance | 0.739469, 0.630303, 0.868398 | 0.739468, 0.630302, 0.868398 |
| gradient inside, crossing | 0.671631, 0.087476 | 0.671630, 0.087475 |
| losses inside a block | 0.160990, 0.068998 | 0.160985, 0.068998 |
| 2x2 form | 0.116780, 0.020979, 0.047767 | 0.116786, 0.020980, 0.047766 (`form2.py`) |
| contraction; `K` | 0.387804; 373.90 | 0.387803; 373.89 |
| `c_l` internal, crossing | 0.241700, 2.562135 | 0.241699, 2.562134 |
| `c_p` corner | 2.350111 | 2.3456 (step 1 link by link); 1.435 (finding 5) |
| `c_p` face, inside | 1.867575, 1.848670 | 1.867574, 1.848670 with the rules of the draft; 1.7205, 0.9953 with eight windows |

* **Window constants.** I built `G` from both window programs. The entries differ by less than 4e-10. I inverted `G - D` and compared all 945 constants: file / own between 1.000000002 and 1.0000012 [F].
* `check_set.py` gives the stored output byte for byte [E].

## 5. Numerical attack (floating point, not evidence)

Side 6, that is coarse side **two**, where the theorem is not claimed. Backgrounds with largest angle 1/480.05.

**Section 3 with the real window matrices.** Lowest eigenvalue on the slice of `D^2(S-mu.g) - sum of all windows - sum of F_p^2 over corners`; it must be at least 0:

| flat field | background | random field, angle 1/72, full `\|mu\| = 0.868` | after 1, 2, 3 pushes of field and `mu` |
|---|---|---|---|
| 0.145 | 0.145 | 0.142 | 0.135, 0.133, **0.131** |

So the whole `F_p^2` of the corners is free, and the sum over the eight windows is right.

**The constants of the theorem.** Point `z` pushed twice with the third derivative, up to the boundary of `Omega`:

| Functional | `z = 0` | pushed | proved | ratio |
|---|---|---|---|---|
| crossing link, middle and corner of the face | 0.1804, 0.2767 | 0.1804, 0.2767 | 2.5621 | 0.11 |
| internal link, two kinds | 0.0842, 0.0945 | 0.0842, 0.0945 | 0.2417 | 0.39 |
| corner square, two kinds | 0.4673, 0.4804 | 0.4674, 0.4805 | 2.3501 | 0.20 |
| face square, two kinds | 0.4906, 0.4944 | 0.4906, 0.4944 | 1.8676 | 0.26 |
| inside square | 0.4989 | 0.4990 | 1.8487 | 0.27 |

A second (abelian) background gives the same numbers. The table of section 10 of the draft is confirmed. Pushing changes only the fourth digit.
`D^2F` from the identity against a five-point difference of `F`: 81588.41797 both.

## 6. Damages (`work/own/dmg.py`)

| Damage | Outcome |
|---|---|
| guard of the angles, of the multiplier, of the 2x2 form, final test removed | not noticed (4) |
| eleven conditions not tested; wrong constant in "turn"; `longest = X` | not noticed (3) |
| one frame mean forgotten in `C_l`; change of `mu` left out of the gradient; gauge loss or `R` term on crossing links left out; lift ignored in the 2x2 form | PASS, other numbers |
| best view for worst view; smallest `\|omega_c\|`; corner squares or crossing links left out of the maximum; one `Y` for four at corners | PASS, other numbers |
| lift with `E\|P\|` for `E\|P\|^2` | refused |
| **input:** constants times 0.9; wrong budget line; room 1.5 typed | PASS, other numbers or the same final line |
| **input:** constants of the table with room 0.96, typed room 1.12, `1/171, 1/171` | **false PASS** (finding 1) |
| **input:** typed angle 1/60; 1/100 | refused |

## 7. Sentences to change

| Place | Now | Replacement |
|---|---|---|
| title | "a convex set that holds eight standard deviations at the target coupling" | "a convex set on which the cut-off measure has standard deviations of at most one eighth of the size of the set, at the coupling 9^7" |
| section 0, end | "the window table at 1/72 that already exists reaches 9^7" | "with the window table at 1/72 that already exists, the yardstick of eight standard deviations of one component is met at 9^7, for the measure cut off at `Omega`" |
| section 0 (ii) | "which is ten times better" | "which is about six times better (1.72 against 10.5), and four times with the budgets of section 3 (2.48)" |
| section 1, before `U` | | add "The coarse torus has even side, at least four." |
| section 1, `U` | "a constrained stationary background with fine angles at most 1/B" | add "Its existence is assumed. Coarse fields without such a background are not treated." |
| "What this is not" | | add "The bounds are for one component; `R` and `r` bound the norm of three. Nothing is said about all links at once. Without a bound of the mean the tail bound does not show that the typical fields lie inside `Omega`." |
| section 4 | "a factor of about 60 instead of 10.2" | "a factor of about 67 instead of 10.2" |
| section 6 | "`\|xi^_l\|_T <= sqrt(k_l)` by (1)" | "by (4) with the `Q` of that link; one window is enough" |
| section 8, command | `kappa.py ...` | "`kappa.py WINDOW TABLE 72 600 300`, `WINDOW` = `window139.py` with `rat(28, 25)` for `rat(11, 10)`; that program has to accept the table first. sha256 of the constants: ..." |
| section 9, item 7 | "all are noticed, by comparison with the stored output" | add "A removed guard is not noticed this way, and the program does not know which table the constants come from." |
| section 10, end | "These points were not pushed towards the worst case." | add "The second reader pushed them; the numbers change in the fourth digit only." |

## 8. What I did not check

* The second-order allowances of Review 131, `kappa = 113/100`, `E_l`, the counts of the strips. I read them; I did not derive them again. VOL14-C, D3M and Review 128 only as far as cited.
* The splitting tests of the **second** window program at 1/72 with room 28/25. I used its matrix, not its tests.
* The upper bound `K` was derived and recomputed, but the density was not tested numerically. An earlier reader did that at smaller `X`. `K` hardly matters: `K/beta = 8e-5`.
* Coarse side four or more was not simulated. A larger torus could allow worse fields.
* No mean, no covariance and no integral was computed. My searches are local; they are not evidence for the theorem.
* The two test points of the draft (1/397, 1/311) and the GitHub run numbers.

## 9. Addition: the table with room 96/100 (settings 1/173, 1/174, floors 1000 and 80)

**The conclusion at 9^7 holds, also after every correction above** (none of them changes a constant).

* The first window program with `rat(24, 25)` accepts the table in full: surplus 9948058179/10^11, reference share 1/500 [E]. sha256 `dbec1c05...7ee2` [E]. The second window program with room 96/100 accepts it in full as well [E].
* I built `G` again and inverted it: all 945 constants agree with `kappa_s72r960` to the last digit, and with `own_kappa_s72r960` to 0.011 per cent [F].

| | draft | my formulas |
|---|---|---|
| `X`; largest angles | 0.006942; 0.007940, 0.012571 | 0.0069412; 0.0079390, 0.0125701 |
| **`\|mu(W)\|` against the allowance** | 0.734068 of 0.744341 | 0.734068 of 0.744341 |
| `c_l` internal, crossing | 0.224142, 2.365330 | 0.224142, 2.365330 |
| `c_p` corner, face, inside | 2.267823, 1.805179, 1.679666 | 2.2636, 1.6631, 0.9619; corner 1.401 by finding 5 |
| links needed, allowed | 0.005626 of 0.005780 | 0.005626 of 0.005780 |
| squares needed, allowed | 0.005509 of 0.005747 | 0.005504 of 0.005747 |
| contraction; `K` | 0.381976; 368.97 | 0.381975; 368.96 |

* The room is 2.7 per cent for links and 4.1 per cent for squares, as claimed.
* **The allowance 96/100 is enough, with 1.4 per cent of room.** It is now a close limit, so the guard of the multiplier matters. The false PASS of finding 1 uses exactly this. The draft should print `0.7341 of 0.7443` in section 11.
* `own_kappa.py` and `own_set.py` read line by line: **no slip found.** The identity with the residual, the scale of `|r|^2/e`, `H - e >= 0`, the norm test `LL^T`, the tail of the series for `omega`, the neighbours of a link in `ring`, the eight views and all roundings are right. They have the same gap as the first pair: the file does not name its table, angle or room.
* All four programs reproduce the stored outputs for this table byte for byte [E].
* The statement about the second pair in the README is fair: same author, same formulas, so it finds slips only.
* Not checked: the sentences about tables at 1/60, 1/66 and 1/80.

## 11. Reading of the repaired version (note, programs and test of Review 140)

Still an AI reading, by the same agent. Not a human review, not an external review.
Read: the note (sha256 `ef193b19...`), `window140.py` `5ddc9e6d`, `recon140.py` `12f755cd`, `set140.py` `a5937620`, `own140.py` `db3b13a9`. The test changed twice while I read; I name the version by its time.

### Verdict

**The theorem is correct at the new settings, and every number of section 8 is right** [D][E][F]. The four programs compute what is proved. Two sentences of section 6 must be changed before the note is published: as written, the joint estimate at a corner does not follow from the definition used there. The programs do it the right way, so no number changes.

### Findings by weight

1. **Section 6, joint estimate at the corner: the text proves less than it claims [D].** `|.|_T` is defined as the smallest constant with `|.| <= constant * sqrt(T)`. From `F_p <= sqrt T` and `E <= s sqrt T` with that `s` one gets only `1 + s`, not `sqrt(1 + s^2)`: both could be large for the same `w`. The step needs a stronger `s`: the bound of the row by **the two floors of (4) alone**, without `Q`. The programs use exactly that (`Y4`, `SITE`; `y_four`, `gen`), so 1.448 stands.
   *Replacement:* "For a row put `N(row)^2 = |row_int|^2/f_i + |row_cr|^2/f_c`. Then `sum row_k|w_k| <= N(row) (f_i|w_int|^2 + f_c|w_cr|^2)^(1/2)`, and by (4) with `Q = F_p^2`: `F_p + sum row_k|w_k| <= sqrt(1+s^2) sqrt T` for every `s >= N(row)`. We take `s = Y'_4 + 2 delta max_c N(row of omega_c)`, `Y'_4 = N(` the four lifts together `)`."
2. **Section 6, the corner `c` is not known in advance [D].** `c` depends on `w`. The text says "each read from the corner that is best" and writes `|omega_c|_T` without a maximum. The programs take the largest value over all sites, and two links for the change of corner. That is right.
   *Replacement:* "For a square that is not a corner we choose the best corner. For a corner square `c` is given by `w`; so every term is bounded for all four corners, `|omega_c|` by its largest value over all sites."
3. **The test had cases that failed; it is changing [E].** Version of 16:27: the two injectivity cases (`9 * X`) are not refused, because the contraction is 0.826 (it passes 1 only at factor 13). The test stopped with an error. Version of 16:30 (`30 * X`): the guard part runs to the end. Version of 17:02 (`5c4d1cfb`): its table damages run to the end; I replaced the two long replays by the stored receipts. **The complete test in its final form has not been run by me.** Run it once in full after the last change.
4. **"Every guard now has a case that it must refuse" is not true [E].** With the guard of the lift, of the frame equation or of the block operator replaced by `True`, the output is the same and no case fails. The `budgets` and `remainder` tests of the window programs have no case either. *Replacement:* "the guards of the angles, the multiplier, the floors, the injectivity, one of the eleven conditions and the final test have a case that they must refuse".
5. **Section 8, the sentence about `4.5*10^6` is true but misleads [E].** The settings of the theorem, with background 1/360, already pass at `4.38*10^6` (refused at `4.36*10^6`; squares are the limit). With 1/480 they pass at `4.33*10^6` (links are the limit). *Replacement:* "The same settings pass down to `beta = 4.38*10^6`."
6. **Section 8, "The programs also test eleven numerical conditions" [E].** Only `set140.py` does. `own140.py` has no such test.
7. **Section 9 is about the first draft [R].** The lattice numbers belong to backgrounds 1/480, `R = 1/170`, `r = 1/177` and the first table. Nothing was measured at 1/360 or in the new set. Say so in the first line of the section.
8. **Still a little too much in names.** The title says that "every link and every square has a standard deviation". It is every **component**, for the **cut-off** measure. The first lines of `set140.py`, `own140.py` and of the test ("holds eight standard deviations of each of them") say the same. *Title:* "A convex set on which, for the cut-off measure at the coupling 9^7, every component of every link and square has a standard deviation of at most one eighth of its bound".
9. **Small.** The mark `@REREAD@` is still in line 4. "Recomputed every number" there: write "every printed constant". `tests/review139/__pycache__/` is untracked in the worktree and should not be committed.

### (a) The other statements

* `theta_f` for the window frames: **right** [D]. The words of a window frame start at the two bases and stay in the window. They sweep only squares inside the two blocks and at their common face. The bound `|h_l| <= d_l (101/100) theta` holds with the largest angle of these squares, at any angle below 1/30. In both programs `theta_f` enters only the frame losses of section 6. The certificate, the frame error in the slice and in (3), and `2 delta |omega_c|` keep `delta`.
* Using all squares of `Omega` at the angle `1/B = 1/360`: every formula of section 2 takes `B` as a variable; nothing used 480.
* Sections 0 to 5 and 7: right. "What this is not" now names everything that I asked for.
* Section 10 describes my findings fairly, except item 4 above. The stored copy of my report differs from mine only in its first comment.

### (b) Own formulas at the new settings (`work/own/r140.py`)

| | note / stored output | mine |
|---|---|---|
| 945 window constants | | first program / mine 1.0000000 to 1.0000002; second / first 0.99990 to 0.99999 |
| angles | 0.007769, 0.012397 | 0.0077685, 0.0123961 |
| multiplier, allowed; its change | 0.725032, 0.744341; 0.578951 | 0.725032, 0.744341; 0.578950 |
| gradient inside, crossing | 0.617710, 0.080123 | 0.617710, 0.080123 |
| losses | 0.141776, 0.061958 | 0.141772, 0.061957 |
| `c_l` internal, crossing | 0.223694, 2.257987 | 0.223693, 2.257986 |
| `c_p` corner, face, inside | 1.447903, 1.624676, 1.262617 | 1.447902, 1.624676, 1.262616 |
| links | 0.005497 of 0.005780 | 0.005497 of 0.005780 |
| squares | 0.004663 of 0.004878 | 0.004663 of 0.004878 |
| section 0: 1.64 against 9.96 | | 1.638, 9.955 |

The room is 4.9 and 4.4 per cent, as stated. The multiplier has 2.6 per cent.

### (c) The programs and my old damages (`work/run/r140`)

* Changes read line by line: the new parts of the window programs are the old `kappa.py` and `own_kappa.py` with the same scales, reserves and residuals. `recon140.py` takes the surplus out again before it inverts. `set140.py` and `own140.py` differ from what I read only in the settings, the header, the corner formula and `theta_f`. **No slip found.**
* **My false PASS is caught.** With the constants for 480, 171, 171 and the header that the window program prints, `set140.py` refuses at the multiplier. The output of `--window-only` has no header line and is refused.
* **My seven unnoticed damages are caught**: the four removed guards and the untested conditions by the refusal cases, the two changed constants by the printed conditions. The other eleven change the output or are refused.
* Six new damages: three are caught, three are not (finding 4).

### Not checked

The long replays of the two window programs with the budgets 550 and 250. I ran both programs in full on this table before (section 9), and my own inverse gives the same constants. No lattice test at the new settings.
