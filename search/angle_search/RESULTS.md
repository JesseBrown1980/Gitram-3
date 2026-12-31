# What the search between 1/40 and 1/30 found (29 December 2026)

Floating point, exploration only. "Margin" = smallest eigenvalue of the window matrix with every proved charge of Review 131, corrected face charge `δ + 2δ²`.

| Angle | Floor | Margin |
|---|---|---|
| 1/36 | 1/20 | 0.0162 |
| 1/35 | 1/100 | 0.0168 |
| 1/35 | 1/30 | 0.0133 |
| 1/34 | 1/50 | 0.0083 |
| 1/34 | 1/100 | 0.0099 |
| 1/33 | 1/100 | 0.0021 |
| 1/32 | 1/200 | run did not settle; earlier run at floor 1/100: below zero |

The margin falls by about 0.007 for each step of the denominator. **At 1/30 about 0.02 is missing.**

## Where the loss is, at 1/34

Form 0.213. First order: squares 0.068, multiplier 0.056, pair term 0.027, squares across two faces 0.029. Second order: 0.059 together (mean row 0.022, rest of the pair term 0.020, Wilson pair 0.008, curl 0.006, block rows 0.004, lending 0.002).

## Ideas tried or estimated

1. **Closing rule.** The first-order fields of the six faces of a cube add up to zero up to second order (exactly: the six differences of path words telescope, and each is a face difference times one third link). Using this for all 228
   cubes of the window lowers the square term from 0.0677 to 0.0635, at a cost of 0.0010. Saving 0.003. Small, because the worst field is nearly constant: six constant planes already cost 0.0545.
2. **Four blocks.** Squares across two faces joined with the multiplier: leading-order loss 0.69 → 0.60 (upper values) and 0.57 → 0.50 (lower values), in units where the flat form is 1. In the units above about 0.02. The rotations
   between the frames of the four faces are not included and will take a part of it back.
3. **Sharper multiplier bound (sketch, not proved).** Test the stationarity condition with a variation that is constant in the window frame, turned by the mean suffix. The lower bound of the constraint is then `1 − ½(√E D_p² + √E D_s²)²Δ²`
   with `E D_p² = E D_s² = 19.574`, that is about `1 − 40δ²` in place of `1 − 100.3δ²`; the 54 squares inside the face cost about `99δΔ` in place of `72δ²`. At 1/34 the bound of the multiplier falls by 4 per cent, at 1/30 by 5.5 per cent.
   Worth about 0.004 to 0.006. The terms of third order have to be bounded before this can be used.
4. **Second-order terms.** 0.059 at 1/34. They are bounded by absolute values, link by link.

None of these alone reaches 1/30. Together they might, with little to spare.

## Update, 29 December, 19:20

**1/34 with floor 1/100 passes in integers.** The table was built with a better solver for the pair pieces (`sdp.py`) and with weights from a linear program (`stageC.py`). Both integer programs, the first and the one without shared code, accept it with 1/400 to spare on every link.
Not registered, no second reader yet. It uses only the estimates of Review 131. Two earlier tables, for 1/34 and 1/35, failed the same integer test: the old solver of the pair pieces lost about 0.003 more than the search had counted.

The search with the sharper multiplier bound (`SHARPER-MULTIPLIER.md`, read by nobody else yet):

| Angle | Floor | Margin, old bound | Margin, sharper bound |
|---|---|---|---|
| 1/34 | 1/30 | not run | 0.0090 |
| 1/33 | 1/50 | not run | 0.0038 |
| 1/33 | 1/100 | 0.0021 | 0.0054 |
| 1/32 | 1/100 | below zero | -0.0144, did not settle |

A finished table needs about 0.003 of the margin. So 1/33 may pass with the new bound, and is being tried (`gr3-angle-table33.yml`). 1/32 needs a new idea.

## Update, 29 December, 21:55: two more tables pass in integers

| Angle | Floor | Margin of the table | First program | Second program (no shared code) | Multiplier bound used |
|---|---|---|---|---|---|
| **1/36** | **1/10** | 0.0057 | PASS | ACCEPTED, 1/400 to spare | the one of Review 131 |
| **1/33** | **1/100** | 0.0030 | PASS | ACCEPTED, 1/1000 to spare | the sharper one, **read by nobody else yet** |
| 1/34 | 1/100 | 0.0074 (new table) | PASS | ran on the earlier table only | the one of Review 131 |
| 1/35 | 1/10 | -0.00003, did not settle | refused at the window | not run | the sharper one |

At 1/36 the return constant is 97/100 in place of 113/100. It comes from the condition in the reading of 28 December, section 2, tested again in exact fractions by `make_window.py`.
That step and both tables have no second reader. Nothing here is registered. YM4-27S asks for 1/30 and stays OPEN.

Tables, programs and outputs are in `passed/`. Still running: other shares at 1/36, and floor 1/20 at 1/34.

## Update, 30 December, 06:20: the runs of the night

| Angle | Floor | Share | Multiplier bound | Margin of the table | First program |
|---|---|---|---|---|---|
| 1/36 | 1/10 | 0.118 | sharper | 0.0085 | PASS |
| 1/36 | 1/10 | 0.113 | Review 131 | 0.0069 | PASS |
| 1/36 | 1/10 | 0.118 | Review 131 | 0.0065 | PASS |
| 1/33 | 1/100 | 0.013 | sharper, second weighting | 0.0005 | refused at the window |
| 1/34 | 1/20 | 0.06 | Review 131 | -0.108 | refused at the window |

The table with share 1/8 (margin 0.0057), checked by both programs, is the candidate that is being read. The three others at 1/36 were checked by the first program only.

## Update, 30 December, 10:00: registered for review

1/36 with floor 1/10 (now with the return constant 113/100), 1/34 and 1/33 were read by a second AI agent, repaired and put into the main repository as pull request 359. The owner took 1/36 with floor 1/10 as the working milestone. Work on the nonlinear remainder starts in `../nonlinear/`.

## Room in the multiplier bound at 1/36 (30 December 2026)

One integer program for each line; no second program, no reader, nothing registered. `Room`: factor on the sharper multiplier bound. `Share`: the floor on the slice of Review 131, with no return to the Coulomb slice.

| Room | Share | Integer check |
|---|---|---|
| 1.05 | 1/10 | passes |
| 1.10 | 1/10 | passes |
| 1.15 | 1/10 | margin of the search 0.0003, too small for a table |
| 1.20 | 1/10 | the search found nothing |
| 1.20 | 1/20 | passes (the first table had too small a rounding allowance for the multiplier) |
| 1.25 | 1/50 | passes |

In the first run the table writer divided by zero at share 1/10 in a diagnostic after the table was written; repaired. Runs 52754902884 and 52814173242. [DRAFT-2](../nonlinear/DRAFT-2.md) shows that none of this room is needed for a radius of 1/1100; it is needed for a larger one.

## Surplus on every window link, target 1/10000 (30 December 2026)

| Angle | Share | Room | Surplus passed | Programs |
|---|---|---|---|---|
| 1/36 | 1/50 | 1.00 | 0.0186 | first |
| 1/48 | 1/50 | 1.00 | 0.0623 | first |
| 1/72 | 1/50 | 1.00 | 0.0965 | first |
| 1/72 | 1/50 | 1.12 | **0.0925** | **both** |
| 1/48 | 1/50 | 1.08, 1.12, by scaling the table | fails | first |

Runs 52814173242, 52840459532 and 52842280109. Used in section 9 of [DRAFT-2](../nonlinear/DRAFT-2.md).

## Tables with a smaller allowance for the multiplier (31 December 2026)

Run 52995430913: allowance `(96/100)μ̄♯`, reference share 1/500; both window programs accept each table in integers. Used in [DRAFT-3](../nonlinear/DRAFT-3.md), section 11.

| Table in `passed/` | Surplus on every window link | sha256 of the text |
|---|---|---|
| `table_s60_room0960.txt.gz` | 8554567643/10¹¹ | `ab5cf2fef5dfefaa54bf146c47ffd00a74717de695cfa39d0b042871e336293c` |
| `table_s66_room0960.txt.gz` | 9334064480/10¹¹ | `64421272e1877f62d8096c974be54606180e966a68630c28d50040764db903a4` |
| `table_s72_room0960.txt.gz` | 9948058179/10¹¹ | `dbec1c0559150d14c87da90a2c00cebe5cc7f87c015160cb04f482ca1e7d7ee2` |
| `table_s80_room0960.txt.gz` | 10625816659/10¹¹ | `bbe5f7f111e51cc6d44f85890e189e81cf38274edaf90c6239cacfed4d94a3f9` |

An earlier run with room 1.20 to 1.30 was stopped: that room is not needed.
