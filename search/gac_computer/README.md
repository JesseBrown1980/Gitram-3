# A world run by the GAC ladder on a real computer

One program, integers only, nothing outside the Python library (3.9 or newer). It ties together, in running form: the GAC ladder, the tuples of BEHCS-256
(who, which function, target, kind of proof, PID, came from, version), rooms made on the disk beforehand, frame by frame time with a frozen slice, light
as the only thing that makes it move, watchers that watch watchers, shadows that are never thrown away, three banks (two halves and their sum), and a hash
chain with one global hash.

    python gac.py go                 make the world and run it to the end (about 20 seconds)
    python check.py world            the outside reader
    python see.py world world.png    look at it
    python attacks.py                attack it

`world-in-light.html` shows the block of 27 x 27 x 9 questions in 3D: turn it, move the light, tap a cube. Its second world has faults put in on purpose
(`demo_faults.py`).

On Windows a double click on `START.bat` does the first three.

## What it computes

A real question from our Yang–Mills work: how strong is each label of a face at each coupling (`a_n = I_{n+1}(b)/I_1(b)`; these are the face weights of the
0.93 proof). 243 couplings, 9 labels, 3 lengths (30, 45, 60 digits) give 6,561 questions = 3^8. Three agents per question make 19,683 = 3^9. **The address
of a question is a colour:** red = coupling in hundredths, green = label, blue = digits. `#5D093C` is coupling 0.93, label 9, 60 digits.

## The ladder

| Level | Seats | What it does here |
|---|---|---|
| L0 | 1, you | The only one who can approve. Needs your passphrase; the signature is made of hashes and fits one exact world hash |
| L1 | 1 | Moves one frame for one unit of light. Cannot sign |
| L2 GAC | 6 | Six gates: full tuple · PID never used before · three different functions, unchanged · the answer belongs to the question · verdict follows from the answers · chain whole. A failed gate stops the world before the frame exists |
| L3 | 1 chief, 9 council | Three different methods, all three must agree. Two against one is **not** enough; it only names the odd one |
| L4 | 24 | Watch the watchers: in every frame three supervisors are done again by an other method and must match in every digit. Which three is not known before the last frame is sealed |
| L5 | 63 | Ask the same question again to 9 more digits, with the methods in turn |
| agents | 81 per frame | Real processes. They see only the tuples in their room, and measure the version of the function that they really load |

A question that is not agreed is asked once more by new agents with new PIDs. Small slips heal that way, and the first answers stay in the frame as shadows. What
still disagrees is held for you.

## What the attacks showed (`attacks.py`, all carried out, none is a label)

Caught: a supervisor that does no work and only adds zeros; a renamed copy of a method; a method changed while the world runs; a method that lies at some places (and it is named); a method that breaks; a changed
digit in an old frame (and it is rebuilt); a PID given twice; an agreed number changed with all hashes made to fit again; a forged signature; an old signature on
a newer world. Five kills in the middle, one or three processors: the same global hash. No light: not one byte moves. Any one bank may be lost.

**The attacks found three holes in earlier versions**, all closed: a copy with one useless line added passed the first gate (it now compares the pieces of the
programs); a slip of a *supervisor* was not asked again; and neither was a slip of the seat above it.

**Not caught from inside:** if all three methods share one wrong idea, or all watchers are lazy together, the ladder agrees. Only the outside reader sees it, because it uses a law
between neighbouring labels and none of the methods. Two methods that are wrong *in the same way* make the honest one look odd; that is why a majority is never
accepted. If the question itself is wrong, only you can see it.

## Limits

- The copy test finds copies, not a person who rewrites the same idea from the start.
- Someone with full access who changes the numbers, all hashes and the banks is stopped only by the outside law, by a hash kept elsewhere, or by your signature.
- The signature was written here and nobody outside has reviewed it. Do not use it for money.
- One computer, small integers, no neural network. This is not the running Asolaria fabric, and no file of it was changed. It shows that the design works as a
  system at this size.

## Where the ideas come from

`Asolaria-gac-working` (ladder, quorum of 3, one retry then the human), `asolaria-behcs-256` (tuple slots), `asolaria-stone-to-moss` (a reference outside the
watchers: 0 of 972 wrong answers accepted, against 243 of 972 with watchers that share a source; two of three banks; the function, not the agent, as the unit;
27 cells per round), `asolaria-rotating-lighthouse-2026-10-09` (the 3 × 3 × 3 cube and lossless pictures), N-Nest (watchers), and the light harness (every byte the same on every computer).

## Measured on 29 December 2026

Full world: 243 frames, 19,683 agents, 26,973 PIDs, 6,561 of 6,561 agreed, outside reader PASS. The 18 face weights that the 0.93 proof uses at couplings
0.92 and 0.93 (labels 1 to 9) are equal to this world's numbers in every one of their 54 bits. The expected hashes in `EXPECTED.txt` were written down before the
runs on other computers (workflow `gr3-gac-computer.yml`, run 52567233774). Linux and Windows, each with Python 3.10 and 3.13, and macOS 15 with Python 3.10 gave
the same world hash, the same picture byte for byte, and passed all 22 tests of `attacks.py`. macOS with Python 3.13 was still waiting for a machine when this was written.
