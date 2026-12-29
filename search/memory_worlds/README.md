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
