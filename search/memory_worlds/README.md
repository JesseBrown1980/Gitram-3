# Memory of a partly hidden frame-by-frame world

29 December 2026. **Exploratory. Exact Python integers, no floating point. Small rings of points, not Yang–Mills and not a proof node.**

**Question (Jesse Brown, 29 December):** what if particles carry a memory with them, and we see only one third of what is there: "us", with "anti" and "anti-anti" hidden?

**World.** A ring of L points, one ring per frame. The next frame depends only on the present one. Hide part of it. What is seen then depends on older frames too: the hidden part acts as a memory. `memory_worlds.py` measures that memory exactly.

- D(m): the largest change that an older seen frame can still make to the next one, when the last m seen frames are the same.
- Ratio D(m+1)/D(m): the share of the memory that is left after one more frame.
- World fade: the same share for a signal in the whole world, |λ₁|/λ₀.

**Why it matters here.** A shrinking (blocking) step hides fine detail. A proof over many steps needs what is hidden to be forgotten quickly, also where the world itself fades slowly.

## Known before this run (local, 6 points and less)

- Two kinds, one point in three seen: ratios 0.234, 0.419, 0.532 against world fades 0.300, 0.652, 0.871 at weights 3:2, 2:1, 12:5.
- Three kinds, L = 3, anti and anti-anti alike (5:2:2): ratio 0.145 against 0.655.
- Three kinds, L = 3, one turn and two turns different (4:2:1): ratios 0.705 rising to 0.771 against 0.695. **Here the memory outlives the world's own signal.**

## Written down before the run

1. Two kinds, below or at the critical weight 1+√2 = 2.414…: the ratio stays below the world fade at L = 9 and 12 and moves little with L.
2. Above it (3:1, 4:1): the ratio rises clearly. For decimated Ising models at strong coupling it is known that some seen patterns never let go of the past (van Enter, Fernández, Sokal 1993).
3. Three kinds, alike: ratio well below the world fade at L = 4, 5.
4. Three kinds, different: the ratio stays above the world fade at L = 4.

A prediction that fails stays in this file.

## Results (run 52542536770, 20 of 20 jobs, 29 December)

All lines: [RESULTS-20261229.txt](RESULTS-20261229.txt). Last ratio against the world fade:

| World | L = 6 | L = 9 | L = 12 |
|---|---|---|---|
| Two kinds, 2:1 | 0.419 / 0.652 | 0.413 / 0.663 | 0.418 / 0.666 |
| Two kinds, 12:5 | 0.532 / 0.871 | 0.518 / 0.910 | 0.539 / 0.931 |
| Two kinds, 3:1 | 0.658 / 0.979 | 0.649 / 0.995 | not run |
| Two kinds, 4:1 | 0.800 / 0.998 | 0.780 / 0.9998 | **0.951** / 0.9999 |

| World, "us" or "not us" seen | L = 4 | L = 5 |
|---|---|---|
| Three kinds alike, 2:1:1 | 0.185 / 0.440 | 0.233 / 0.441 |
| Three kinds alike, 11:4:4 | 0.242 / 0.807 | 0.319 / 0.847 |
| Three kinds alike, 4:1:1 | 0.364 / 0.975 | 0.489 / 0.990 |
| One turn and two turns different, 3:2:1 | **0.616** / 0.447 | not run |
| One turn and two turns different, 4:2:1 | **0.746** / 0.740 | **0.775** / 0.763 |

The L = 12 and L = 5 runs have fewer frames (depth 3), so their last ratio is an earlier one.

1. **Held.** At and below the critical weight the ratio is below the world fade and does not grow with L.
2. **Held.** Above it the ratio rises. At 4:1 it is 0.95 at L = 12: there the memory grows with the size, which is the known trap. Rings of 9 points hide it, because an alternating pattern does not fit on three seen points.
3. **Held** at both sizes. The ratio is larger at L = 5 than at L = 4; two sizes do not show where that stops.
4. **Held only in part.** For 3:2:1 the ratio is above the world fade from the start. For 4:2:1 it is below at first and passes it at the last step.

**What this does not show.** Rings of at most 12 points say nothing about large sizes. There are no gauge fields here. Nothing in the proof uses these numbers.

## Added the same day

- [`lookahead.py`](lookahead.py), [`LOOKAHEAD-20261229.txt`](LOOKAHEAD-20261229.txt): how well an agent that sees 1, 3 or all points can guess 1, 3, 9 and 27 frames ahead.
- [`errors.py`](errors.py), [small and large errors](ERRORS-SMALL-AND-LARGE-20261229.md): how long and how far an error of 1 to 6 points can be seen.
- [`LEDGER.txt`](../LEDGER.txt): every result line of these tests in one chain. Each line carries the hash of the line before it, so nothing can be changed or left out later without breaking the chain. New runs are appended with [`ledger.py`](../ledger.py).
